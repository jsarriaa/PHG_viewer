// FASTA window of a block: the sequence of one genome, or of every genome in the block.
// Sequences come from a sequence service on the barleygraph server (manifest "sequence_service", see
// docs/barleygraph_integration_ideas.md). Until it exists the window lists the regions with a
// work-in-progress notice, and Copy and Download stay disabled.
import { state } from './data.js';


const $ = id => document.getElementById(id);
const fmt = n => n.toLocaleString('en-US');
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

// records: [{genome, chr, start, end, strand}] in the genome's own 1-based coordinates
export function openFasta(records, { title, block, hash }) {
    const total = records.reduce((s, r) => s + (r.end - r.start + 1), 0);
    const maxKb = (state.manifest.settings || {}).preview_max_kb || 10;    // larger: no preview, download only
    $('seqTitle').textContent = title;
    const list = records.map(r => `${esc(r.genome)}  ${esc(r.chr)}:${fmt(r.start)}-${fmt(r.end)}(${esc(r.strand)})  ${fmt(r.end - r.start + 1)} bp`);
    $('seqInfo').innerHTML = `${records.length} sequence${records.length > 1 ? 's' : ''}, ${fmt(total)} bp in total` +
        ` · block ${esc(block)}${hash ? ` · hapID <code>${esc(hash)}</code>` : ''}` +
        `<div class="seq-list">${list.join('<br>')}</div>`;
    const parts = [];
    if (total > maxKb * 1000)
        parts.push(`<div class="warn">The sequence is larger than ${fmt(maxKb)} kb (${fmt(total)} bp): the preview is not available. Use Download.</div>`);
    if (!state.manifest.sequence_service)
        parts.push(`<div class="wip"><strong>Work in progress.</strong> The sequences will come from barleygraph, where this viewer is being integrated. Copy and Download will work once that is ready.</div>`);
    $('seqBody').innerHTML = parts.join('');
    const off = 'Available once the barleygraph integration is ready';
    $('seqCopy').disabled = $('seqDownload').disabled = true;
    $('seqCopy').title = $('seqDownload').title = off;
    $('seqModal').hidden = false;
}

$('seqModal').addEventListener('click', e => { if (e.target === $('seqModal')) $('seqModal').hidden = true; });
document.addEventListener('keydown', e => { if (e.key === 'Escape') $('seqModal').hidden = true; });
