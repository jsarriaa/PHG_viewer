// FASTA window of a block: the sequence of one genome, or of every genome in the block.
// Sequences come from a sequence service on the barleygraph server (manifest "sequence_service", see
// docs/barleygraph_integration_ideas.md). Until it exists the window lists the regions with a
// work-in-progress notice, and Copy and Download stay disabled.
//
// Memory: nothing is fetched while browsing. A sequence is fetched only when its FASTA window is opened
// and it is small enough to preview (preview_max_kb); closing the window or opening another one cancels
// the request. Download is a plain link to the service, so the browser saves it straight to disk without
// keeping it in the page. The last few previews are kept (at most PREVIEW_CACHE x preview_max_kb).
import { state } from './data.js';

const $ = id => document.getElementById(id);
const fmt = n => n.toLocaleString('en-US');
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

const PREVIEW_CACHE = 20;         // previews kept, i.e. at most ~200 kB with preview_max_kb = 10
const TIMEOUT_MS = 10000;
const cache = new Map();          // url -> FASTA text, oldest first
let pending = null;               // AbortController of the request in flight
let openId = 0;                   // which FASTA window is showing

function serviceUrl(records, download = false) {
    const p = new URLSearchParams({ graph: state.graph.barleygraph || state.graph.id });
    records.forEach(r => p.append('region', `${r.chr}@${r.genome}:${r.start}-${r.end}`));
    if (download) p.set('download', '1');
    return `${state.manifest.sequence_service}?${p}`;
}

function cancelPending() {
    if (pending) { pending.abort(); pending = null; }
}

async function fetchFasta(url) {
    if (cache.has(url)) {
        const text = cache.get(url);
        cache.delete(url); cache.set(url, text);          // most recently used last
        return text;
    }
    cancelPending();
    const ctrl = pending = new AbortController();
    const timer = setTimeout(() => ctrl.abort('timeout'), TIMEOUT_MS);
    try {
        const res = await fetch(url, { signal: ctrl.signal });
        if (!res.ok) throw new Error(`barleygraph answered ${res.status} ${res.statusText}`);
        const text = await res.text();
        cache.set(url, text);
        while (cache.size > PREVIEW_CACHE) cache.delete(cache.keys().next().value);
        return text;
    } finally {
        clearTimeout(timer);
        if (pending === ctrl) pending = null;
    }
}

// records: [{genome, chr, start, end, strand}] in the genome's own 1-based coordinates
export async function openFasta(records, { title, block, hash }) {
    cancelPending();
    const myId = ++openId;
    const total = records.reduce((s, r) => s + (r.end - r.start + 1), 0);
    const maxKb = (state.manifest.settings || {}).preview_max_kb || 10;    // larger: no preview, download only
    const service = state.manifest.sequence_service;
    $('seqTitle').textContent = title;
    const list = records.map(r => `${esc(r.genome)}  ${esc(r.chr)}:${fmt(r.start)}-${fmt(r.end)}(${esc(r.strand)})  ${fmt(r.end - r.start + 1)} bp`);
    $('seqInfo').innerHTML = `${records.length} sequence${records.length > 1 ? 's' : ''}, ${fmt(total)} bp in total` +
        ` · block ${esc(block)}${hash ? ` · hapID <code>${esc(hash)}</code>` : ''}` +
        `<div class="seq-list">${list.join('<br>')}</div>`;
    const tooBig = total > maxKb * 1000;
    const parts = [];
    if (tooBig)
        parts.push(`<div class="warn">The sequence is larger than ${fmt(maxKb)} kb (${fmt(total)} bp): the preview is not available. Use Download.</div>`);
    if (!service)
        parts.push(`<div class="wip"><strong>Work in progress.</strong> The sequences will come from barleygraph, where this viewer is being integrated. Copy and Download will work once that is ready.</div>`);
    else if (!tooBig)
        parts.push(`<div class="seq-loading"><span class="spinner"></span>Loading the sequence from barleygraph…</div>`);
    $('seqBody').innerHTML = parts.join('');

    const copy = $('seqCopy'), dl = $('seqDownload');
    copy.onclick = dl.onclick = null;
    if (!service) {
        copy.disabled = dl.disabled = true;
        copy.title = dl.title = 'Available once the barleygraph integration is ready';
        $('seqModal').hidden = false;
        return;
    }
    // Download: a link to the service, saved by the browser (works for any size, up to the service cap)
    dl.disabled = false; dl.title = '';
    dl.onclick = () => { const a = document.createElement('a'); a.href = serviceUrl(records, true); a.rel = 'noopener'; a.click(); };
    copy.disabled = true;
    copy.title = tooBig ? 'Too large to preview: use Download' : 'Loading…';
    $('seqModal').hidden = false;
    if (tooBig) return;

    const url = serviceUrl(records);
    try {
        const text = await fetchFasta(url);
        if ($('seqModal').hidden || myId !== openId) return;                         // closed or replaced meanwhile
        const box = document.createElement('textarea');
        box.className = 'seq'; box.readOnly = true; box.value = text;
        $('seqBody').replaceChildren(box);
        copy.disabled = false; copy.title = '';
        copy.onclick = () => navigator.clipboard.writeText(text).then(() => {
            copy.textContent = 'Copied'; setTimeout(() => { copy.textContent = 'Copy'; }, 1500);
        });
    } catch (err) {
        if (myId !== openId || (err.name === 'AbortError' && $('seqModal').hidden)) return;   // closed or replaced
        const why = err.name === 'AbortError' ? `no answer in ${TIMEOUT_MS / 1000} s` : err.message;
        $('seqBody').innerHTML = `<div class="warn">Could not load the sequence (${esc(why)}). Download may still work.</div>`;
        copy.title = 'No sequence loaded';
    }
}

function closeFasta() { $('seqModal').hidden = true; cancelPending(); }
$('seqModal').addEventListener('click', e => { if (e.target === $('seqModal')) closeFasta(); });
$('seqModal').querySelector('[data-close]').addEventListener('click', cancelPending);
// Escape closes only this window, not the block panel behind it
document.addEventListener('keydown', e => {
    if (e.key === 'Escape' && !$('seqModal').hidden) { e.stopImmediatePropagation(); closeFasta(); }
});
