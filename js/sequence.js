// FASTA window of a block: the sequence of one genome, or of every genome in the block.
//
// The sequences are not stored here nor on any server of ours: they are pieces of public assemblies.
// The manifest has the accession of each genome's chromosomes (graph.accessions, from `assemblies` in
// viewer_config.yaml) and the piece is requested from NCBI, or from ENA if NCBI fails (same accessions; ENA
// gets slower the further into the chromosome). Every genome of a block has the same hapID, i.e. the same
// sequence, so a whole block needs a single request.
//
// The hapID is the MD5 of the sequence, so what arrives is checked and never shown if it does not match.
// Haplotypes made of several joined regions (0.1%) are the exception: PHG hashes them in another way.
//
// Memory: nothing is fetched while browsing. A preview (up to preview_max_kb) is fetched when its window opens
// and a larger sequence only when Download is pressed; closing the window cancels the request. Only the last
// CACHE_SIZE previews are kept.
import { state } from './data.js';
import { md5 } from './md5.js';

const $ = id => document.getElementById(id);
const fmt = n => n.toLocaleString('en-US');
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const size = n => n < 1000 ? `${n} bp` : n < 1e6 ? `${+(n / 1000).toFixed(1)} kb` : `${+(n / 1e6).toFixed(1)} Mb`;

const LINE = 60;                  // bases per FASTA line
const CACHE_SIZE = 20;
const NCBI_GAP_MS = 350;          // NCBI allows 3 requests per second
const SOURCES = [
    // timeout: without receiving anything
    { name: 'NCBI', timeout: 10000, url: (acc, s, e) => `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=fasta&retmode=text&seq_start=${s}&seq_stop=${e}&tool=barleygraph_phg_viewer` },
    { name: 'ENA', timeout: 20000, url: (acc, s, e) => `https://www.ebi.ac.uk/ena/browser/api/fasta/${acc}?range=${s}-${e}` },
];

const cache = new Map();          // "accession:start-end" -> {seq, name, url}, oldest first
let pending = null;               // AbortController of the request in flight
let openId = 0;                   // which FASTA window is showing
let lastNcbi = 0;

// Accession of a genome's sequence, or null if its assembly is not public (then there is no FASTA button).
// Unplaced contigs carry theirs in the name: ENA|CATKTO010000002|CATKTO010000002.1
export function accessionOf(genome, chr) {
    const byChrom = (state.graph.accessions || {})[genome];
    if (!byChrom) return null;
    const contig = chr.match(/^ENA\|[^|]+\|([^|]+)$/);
    return contig ? contig[1] : byChrom[chr] || byChrom[chr.split('_')[0]] || null;
}

const abortError = () => new DOMException('cancelled', 'AbortError');
const sleep = (ms, signal) => new Promise((ok, no) => {
    const t = setTimeout(ok, ms);
    signal.addEventListener('abort', () => { clearTimeout(t); no(abortError()); }, { once: true });
});

// Body of a response as bytes; fails if nothing arrives during `timeout` ms
async function download(url, timeout, signal, onProgress) {
    const ctrl = new AbortController();
    const cancel = () => ctrl.abort();
    let timer, stalled = false;
    const alive = () => { clearTimeout(timer); timer = setTimeout(() => { stalled = true; ctrl.abort(); }, timeout); };
    if (signal.aborted) throw abortError();
    signal.addEventListener('abort', cancel, { once: true });
    try {
        alive();
        const res = await fetch(url, { signal: ctrl.signal });
        if (!res.ok) throw Object.assign(new Error(`HTTP ${res.status}`), { status: res.status });
        const chunks = [], reader = res.body.getReader();
        let n = 0;
        for (;;) {
            const { done, value } = await reader.read();
            if (done) break;
            alive();
            chunks.push(value); n += value.length;
            if (onProgress) onProgress(n);
        }
        const out = new Uint8Array(n);
        let o = 0;
        for (const c of chunks) { out.set(c, o); o += c.length; }
        return out;
    } catch (err) {
        if (signal.aborted) throw abortError();
        throw stalled ? new Error(`no answer in ${timeout / 1000} s`) : err;
    } finally {
        clearTimeout(timer);
        signal.removeEventListener('abort', cancel);
    }
}

// Bases of a one-record FASTA, upper case, without header nor line breaks
function parseFasta(bytes, expected) {
    if (bytes[0] !== 62) throw new Error('the answer is not a FASTA');      // ">"
    let i = bytes.indexOf(10) + 1, n = 0;
    const seq = new Uint8Array(expected);
    for (; i < bytes.length; i++) {
        const b = bytes[i];
        if (b <= 32) continue;
        if (n < expected) seq[n] = b & 0xdf;
        n++;
    }
    if (n !== expected) throw new Error(`${fmt(n)} bp received instead of ${fmt(expected)}`);
    return seq;
}

const COMPLEMENT = new Uint8Array(256).map((_, i) => i);
[...'ACGTRYKMBVDH'].forEach((c, i) => { COMPLEMENT[c.charCodeAt(0)] = 'TGCAYRMKVBHD'.charCodeAt(i); });
function reverseComplement(seq) {
    const out = new Uint8Array(seq.length);
    for (let i = 0, j = seq.length - 1; j >= 0; i++, j--) out[i] = COMPLEMENT[seq[j]];
    return out;
}

// Forward strand of accession:start-end from the first source that answers: {seq, name: 'NCBI'|'ENA', url}
async function fetchRegion(acc, start, end, signal, onStatus) {
    const key = `${acc}:${start}-${end}`;
    if (cache.has(key)) {
        const hit = cache.get(key);
        cache.delete(key); cache.set(key, hit);          // most recently used last
        return hit;
    }
    const n = end - start + 1, errors = [];
    for (const src of SOURCES) {
        const url = src.url(acc, start, end);
        const progress = got => { if (n > 200000) onStatus(`Loading the sequence from ${src.name}… ${Math.min(99, Math.floor(100 * got / (n * 1.015)))}%`); };
        for (let attempt = 0; attempt < 3; attempt++) {
            onStatus(`Loading the sequence from ${src.name}…${errors.length ? ' (NCBI did not answer; this one is slower)' : ''}`);
            try {
                if (src.name === 'NCBI') {
                    const wait = lastNcbi + NCBI_GAP_MS - Date.now();
                    lastNcbi = Math.max(Date.now(), lastNcbi + NCBI_GAP_MS);
                    if (wait > 0) await sleep(wait, signal);
                }
                const got = { seq: parseFasta(await download(url, src.timeout, signal, progress), n), name: src.name, url };
                if (n <= previewMax()) {
                    cache.set(key, got);
                    while (cache.size > CACHE_SIZE) cache.delete(cache.keys().next().value);
                }
                return got;
            } catch (err) {
                if (err.name === 'AbortError') throw err;
                if (err.status === 429 && attempt < 2) { await sleep(1100, signal); continue; }   // too many requests
                errors.push(`${src.name}: ${err.status === 429 ? 'too many requests' : err.message}`);
                break;
            }
        }
    }
    throw new Error(errors.join('; '));
}

// Haplotype of a record in the orientation of the graph (the reference's), checked against its hapID, and where
// it came from: {seq, name, url}
async function haplotype(r, hash, signal, onStatus) {
    const { seq: fwd, name, url } = await fetchRegion(r.acc, r.start, r.end, signal, onStatus);
    if (r.regions) {
        const parts = r.regions.map(([b, e]) => b <= e ? fwd.subarray(b - r.start, e - r.start + 1)
            : reverseComplement(fwd.subarray(e - r.start, b - r.start + 1)));
        const out = new Uint8Array(parts.reduce((s, p) => s + p.length, 0));
        let o = 0;
        for (const p of parts) { out.set(p, o); o += p.length; }
        return { seq: out, name, url };
    }
    const seq = r.strand === '-' ? reverseComplement(fwd) : fwd;
    if (hash && md5(seq) !== hash) throw Object.assign(new Error('mismatch'), { mismatch: true });
    return { seq, name, url };
}

function wrap(seq) {
    const lines = Math.ceil(seq.length / LINE), out = new Uint8Array(seq.length + lines);
    for (let l = 0, o = 0; l < lines; l++) {
        const part = seq.subarray(l * LINE, (l + 1) * LINE);
        out.set(part, o); o += part.length;
        out[o++] = 10;
    }
    return out;
}

const lengthOf = r => r.regions ? r.regions.reduce((s, [b, e]) => s + Math.abs(e - b) + 1, 0) : r.end - r.start + 1;
const setting = (k, dflt) => (state.manifest.settings || {})[k] || dflt;
const previewMax = () => setting('preview_max_kb', 10) * 1000;
const downloadMax = () => setting('download_max_mb', 100) * 1e6;

function cancelPending() {
    if (pending) { pending.abort(); pending = null; }
}

// records: [{genome, chr, start, end, strand, regions|null}] of one block, in each genome's own 1-based
// coordinates; those without an accession are left out
export async function openFasta(records, { title, block, hash }) {
    cancelPending();
    const myId = ++openId, current = () => myId === openId && !$('seqModal').hidden;
    const graph = state.graph.id;
    const recs = records.map(r => ({ ...r, acc: accessionOf(r.genome, r.chr) })).filter(r => r.acc);
    const total = recs.reduce((s, r) => s + lengthOf(r), 0);
    const source = recs.find(r => !r.regions) || recs[0];             // one genome is enough: same hapID, same sequence
    const canPreview = total <= previewMax(), canDownload = total <= downloadMax();

    $('seqTitle').textContent = title;
    const list = recs.map(r => `${esc(r.genome)}  ${esc(r.chr)}:${fmt(r.start)}-${fmt(r.end)}(${esc(r.strand)})  ${fmt(lengthOf(r))} bp` +
        `  <a href="https://www.ebi.ac.uk/ena/browser/view/${esc(r.acc)}" target="_blank" rel="noopener">${esc(r.acc)}</a>`);
    $('seqInfo').innerHTML = `${recs.length} sequence${recs.length > 1 ? 's' : ''}, ${fmt(total)} bp in total` +
        ` · block ${esc(block)}${hash ? ` · hapID <code>${esc(hash)}</code>` : ''}` +
        `<div class="seq-list">${list.join('<br>')}</div>`;

    const body = $('seqBody'), copy = $('seqCopy'), dl = $('seqDownload');
    const box = (cls, html) => { body.innerHTML = `<div class="${cls}">${html}</div>`; };
    const status = msg => { if (current()) box('seq-loading', `<span class="spinner"></span>${esc(msg)}`); };
    copy.onclick = dl.onclick = null;
    copy.disabled = true; copy.textContent = 'Copy';
    dl.disabled = !canDownload;
    copy.title = canPreview ? 'Loading…' : 'Too large to preview: use Download';
    dl.title = canDownload ? '' : 'Too large: download the genomes one by one';

    let note = '';                // origin and check of the sequence loaded (HTML)
    // -> FASTA as Blob parts (the genomes of a block share the bytes of the sequence)
    const load = async () => {
        cancelPending();
        const ctrl = pending = new AbortController();
        try {
            const got = await haplotype(source, hash, ctrl.signal, status), seq = wrap(got.seq);
            note = noteOf(got);
            return recs.flatMap(r => [`>${r.genome} ${r.chr}:${r.start}-${r.end}(${r.strand}) hapID=${hash} accession=${r.acc} graph=${graph}${r.regions ? ` pieces=${r.regions.length}` : ''}\n`, seq]);
        } finally {
            if (pending === ctrl) pending = null;
        }
    };
    const failed = err => {
        if (err.name === 'AbortError' || !current()) return;
        box('warn', err.mismatch ? 'The sequence received does not match the hapID of this block, so it is not shown.'
            : `Could not load the sequence (${esc(err.message)}). Try again in a moment.`);
        copy.title = 'No sequence loaded';
    };
    // The link is the request itself, so it gives the assembly's + strand
    const noteOf = ({ name, url }) => `Sequence${recs.length > 1 ? ` of ${esc(source.genome)}` : ''} from ` +
        `<a href="${esc(url)}" target="_blank" rel="noopener" title="The request used to get this sequence">${name}</a>` +
        (source.regions ? ' (the link gives the whole region on the + strand). PHG stores this haplotype in pieces, so its sequence cannot be checked against its hapID.'
            : `${source.strand === '-' ? ' (the link gives the + strand; here it is reverse complemented)' : ''}. Checked: the MD5 of the sequence is the hapID.`);
    const save = parts => {
        const a = document.createElement('a');
        a.href = URL.createObjectURL(new Blob(parts, { type: 'text/x-fasta' }));
        const where = recs.length > 1 ? `${graph}_block_${block}` : `${recs[0].genome}_${recs[0].chr}_${recs[0].start}-${recs[0].end}`;
        a.download = `${where.replace(/,/g, '').replace(/[^\w.-]+/g, '_')}.fasta`;
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    };

    const sizeNote = `<div class="warn">${size(total)} in total: too large to preview (limit ${size(previewMax())}). ` +
        `${canDownload ? 'Use Download.' : `Also above the download limit (${size(downloadMax())}): download the genomes one by one.`}</div>`;
    body.innerHTML = canPreview ? '' : sizeNote;
    $('seqModal').hidden = false;

    if (!canPreview) {
        if (canDownload) dl.onclick = async () => {
            dl.disabled = true;
            try {
                const parts = await load();
                if (!current()) return;
                save(parts);
                body.innerHTML = `${sizeNote}<div class="note">Downloaded. ${note}</div>`;
            } catch (err) { failed(err); }
            finally { if (myId === openId) dl.disabled = false; }
        };
        return;
    }
    dl.disabled = true; dl.title = 'Loading…';
    const preview = async () => {
        try {
            const parts = await load();
            if (!current()) return;
            const dec = new TextDecoder(), text = parts.map(p => typeof p === 'string' ? p : dec.decode(p)).join('');
            const area = document.createElement('textarea');
            area.className = 'seq'; area.readOnly = true; area.value = text;
            const small = document.createElement('div');
            small.className = 'note'; small.innerHTML = note;
            body.replaceChildren(area, small);
            copy.disabled = dl.disabled = false; copy.title = dl.title = '';
            copy.onclick = () => navigator.clipboard.writeText(text).then(() => {
                copy.textContent = 'Copied'; setTimeout(() => { copy.textContent = 'Copy'; }, 1500);
            });
            dl.onclick = () => save(parts);
        } catch (err) {
            failed(err);
            if (err.name !== 'AbortError' && current()) { const b = document.createElement('button'); b.className = 'copy-btn'; b.textContent = 'Try again'; b.onclick = preview; body.append(b); }
        }
    };
    await preview();
}

function closeFasta() { $('seqModal').hidden = true; cancelPending(); }
$('seqModal').addEventListener('click', e => { if (e.target === $('seqModal')) closeFasta(); });
$('seqModal').querySelector('[data-close]').addEventListener('click', cancelPending);
// Escape closes only this window, not the block panel behind it
document.addEventListener('keydown', e => {
    if (e.key === 'Escape' && !$('seqModal').hidden) { e.stopImmediatePropagation(); closeFasta(); }
});
