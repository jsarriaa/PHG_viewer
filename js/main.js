// Entry point: menus from data/manifest.json, URL state, genome picker, gene search, navigation and panels.
import { openFasta, accessionOf } from './sequence.js';
import { state, loadManifest, graphById, chromByName, genomeIndex, genomesOfGraph, openChromosome, loadGenes, columnIndexForPosition, segmentDetails,
         sampleName } from './data.js';
import { view, initView, clearView, render, layoutColumns, setRealLength, updateHighlights, drawHits, goToColumns, visibleColumnRange,
         colorScale, escapeHtml, lengthText } from './render.js';
import { searchGenes, sourceInfo } from './genes.js';
import { parseAlignments, resolveHit, hitsToParam } from './a2g.js';

const $ = id => document.getElementById(id);
const statusDiv = $('status');
const formatBp = d3.format(",");

// ---------------------------------------------------------------- theme

function applyTheme(theme) {
    document.documentElement.setAttribute('data-theme', theme);
    $('themeToggle').innerText = theme === 'dark' ? '☀️ Light Mode' : '🌙 Dark Mode';
}
$('themeToggle').addEventListener('click', () => {
    const theme = document.documentElement.getAttribute('data-theme') === 'light' ? 'dark' : 'light';
    applyTheme(theme);
    try { localStorage.setItem('theme', theme); } catch (e) {}
});
try {
    const saved = localStorage.getItem('theme');
    if (saved) applyTheme(saved);
    else if (window.matchMedia('(prefers-color-scheme: dark)').matches) applyTheme('dark');
} catch (e) {}

// ---------------------------------------------------------------- real length / equal size

function applyLengths(real) {
    setRealLength(real);
    $('lengthToggle').innerText = real ? 'Equal size' : 'Real length';
    $('lengthToggle').title = real ? 'All the blocks and haplotypes with the same size' : 'Blocks and haplotypes drawn with their length';
}
$('lengthToggle').addEventListener('click', () => {
    applyLengths(!view.realLength);
    try { localStorage.setItem('lengths', view.realLength ? 'real' : 'equal'); } catch (e) {}
});
try { applyLengths(localStorage.getItem('lengths') !== 'equal'); } catch (e) { applyLengths(true); }

// ---------------------------------------------------------------- status

let errorTimeout = null;
function setStatus(msg, color = "var(--dim-text)") { statusDiv.style.color = color; statusDiv.innerText = msg; }
window.addEventListener("viewer:status", e => setStatus(e.detail, "#e67e22"));
function showError(msg) {
    setStatus(msg, "#c62828");
    clearTimeout(errorTimeout);
    errorTimeout = setTimeout(() => {
        if (state.index) setStatus(`${state.graph.id} ${state.chrom.name} loaded.`, "var(--primary-color)");
        else setStatus($('graphSelect').value ? "Choose a chromosome." : "Select a graph to begin.");
    }, 5000);
}

// ---------------------------------------------------------------- URL state

function currentRegion() {
    if (!state.index) return null;
    const [first, last] = visibleColumnRange();
    return { start: state.index.starts[first], end: state.index.ends[last] };
}

// URL of the current view, in the same form barleygraph links use:
//   ?<graph>/<chr>/<start>-<end>&hits=<hit>;<hit>&marker=<label>&highlight=<genomes>&gene=<name>
// Nothing is written twice: genomes of the hits are highlighted anyway, so only other genomes go in
// highlight, and a label shared by every hit goes once in marker.
const keepReadable = v => encodeURIComponent(v).replace(/%2F/gi, '/').replace(/%2C/gi, ',').replace(/%3A/gi, ':')
    .replace(/%40/g, '@').replace(/%3B/gi, ';');
function updateURL({ gene = null, start = null, end = null, replace = false } = {}) {
    const url = new URL(window.location);
    const parts = [];
    if (state.graph && state.chrom && start) parts.push(`${state.graph.id}/${state.chrom.name}/${start}${end ? '-' + end : ''}`);
    else if (state.graph) parts.push(`graph=${keepReadable(state.graph.id)}`);
    if (view.hits.length) {
        const labels = [...new Set(view.hits.map(h => h.label))];
        const marker = labels.length === 1 && labels[0] && labels[0] !== 'region' && !view.hits.some(h => h.genome === labels[0]) ? labels[0] : null;
        const hits = marker ? view.hits.map(h => ({ ...h, label: h.genome || 'region' })) : view.hits;
        parts.push(`hits=${keepReadable(hitsToParam(hits))}`);
        if (marker) parts.push(`marker=${keepReadable(marker)}`);
    }
    const fromHits = new Set(genomesOfGraph(view.hits.map(h => h.genome).filter(Boolean)));
    const extra = view.selected.filter(s => !fromHits.has(s));
    if (extra.length) parts.push(`highlight=${keepReadable(extra.join(','))}`);
    if (gene) parts.push(`gene=${keepReadable(gene)}`);
    url.search = parts.length ? '?' + parts.join('&') : '';
    if (replace) window.history.replaceState({}, '', url);
    else window.history.pushState({}, '', url);
}

// Shows the view described by the URL; used on first load and on browser back/forward
async function applyUrlState() {
    const p = new URLSearchParams(window.location.search);
    // any graph name: one this viewer does not have gets a message instead of opening another graph
    const regionRe = /^([^/\s]+)\/([^/\s]+)\/([\d,]+)(?:-([\d,]+))?$/;
    // region=<graph>/<chr>/<start>-<end>, or the same without "region=" (?Pan20_mmap_pro/chr4H/604175958-604219314&hits=...)
    const bare = [...p.keys()].find(k => !p.get(k) && regionRe.test(k.trim()));
    const m = (p.get('region') || (bare || '').trim()).match(regionRe);
    const gene = p.get('gene');
    let graphId = m ? m[1] : p.get('graph');
    const chrParam = p.get('chr') || p.get('chrom');          // chr: as barleygraph writes it (chr4H_LR890099.1)
    const marker = (p.get('marker') || '').trim();
    let hitsText = p.get('hits');
    if (!graphId && (gene || chrParam || hitsText)) graphId = state.manifest.graphs[0].id;
    if (!graphId) return;
    if (!graphById(graphId)) { setStatus(`Graph ${graphId} is not in this viewer yet: choose another graph.`, "#c62828"); return; }
    graphId = graphById(graphId).id;      // barleygraph codes open the matching graph

    if (!state.graph || state.graph.id !== graphId) await selectGraph(graphId, { fromUrl: true });
    view.selected = genomesOfGraph((p.get('highlight') || '').split(',').map(s => s.trim()).filter(Boolean));
    renderGenomeList(); updateLegend();

    const chromName = m ? m[2] : chrParam;
    const start = m ? parseInt(m[3].replace(/,/g, ''), 10) : parseInt(p.get('start'), 10);
    const end = m && m[4] ? parseInt(m[4].replace(/,/g, ''), 10) : (p.get('end') ? parseInt(p.get('end'), 10) : null);
    if (marker) {
        // barleygraph link: the marker's position plus its other alignments, all labelled with the marker
        const items = (hitsText || '').split(';').map(s => s.trim()).filter(s => s && !s.includes('|'));
        // the marker's own position, unless the hits already have a reference-coordinate one
        if (chromName && start && !items.some(s => !s.includes('@'))) items.unshift(`${chromName}:${start}-${end || start}`);
        hitsText = items.map(s => `${marker}|${s}`).join(';') || null;
    }
    if (hitsText) {
        $('alignInput').value = hitsText.split(';').join('\n');
        await showAlignments(hitsText, { fromUrl: true, moveTo: !(chromName && start) });
    }
    if (chromName && start) {
        $('jumpStart').value = start; $('jumpEnd').value = end || "";
        if (gene) $('geneSearch').value = gene;
        const chrom = chromByName(state.graph, chromName);
        if (!chrom) { showError(`${chromName} is not a chromosome of ${state.graph.id}`); return; }
        await selectChromosome(chrom.name, { fromUrl: true });
        await jumpToPosition(start, end, gene || marker || null, { fromUrl: true });
    } else if (gene) {
        $('geneSearch').value = gene;
        await findGene(gene, { fromUrl: true });
    }
    updateHighlights();
}
window.addEventListener('popstate', () => applyUrlState().catch(err => showError(err.message)));

// ---------------------------------------------------------------- graph and chromosome

function setChromosomeControlsEnabled(enabled) {
    ["samplePicker", "jumpStart", "jumpEnd", "jumpButton"].forEach(id => { $(id).disabled = !enabled; });
    if (!enabled) $('genome-panel').hidden = true;
}

async function selectGraph(graphId, { fromUrl = false } = {}) {
    const graph = graphById(graphId);
    $('graphSelect').value = graphId || "";
    state.requestId++;
    state.index = null; state.chrom = null; state.graph = graph;
    view.hits = []; view.active = null;
    clearView(); updateOverview();
    setChromosomeControlsEnabled(false);
    ['aboutPanel', 'blockPanel'].forEach(id => { $(id).hidden = true; });
    const chromSelect = $('chromSelect');
    chromSelect.replaceChildren(new Option(graph ? "-- Select chromosome --" : "-- Select graph first --", ""));
    if (!graph) { setStatus("Select a graph to begin."); $('aboutButton').disabled = $('alignButton').disabled = true; return; }
    graph.chromosomes.forEach(c => chromSelect.add(new Option(c.name, c.name)));
    chromSelect.disabled = false;
    $('aboutButton').disabled = $('alignButton').disabled = false;
    view.selected = genomesOfGraph(view.selected);
    colorScale.domain([]);
    renderGenomeList(); updateLegend();
    setStatus(`${graph.label}: loading gene index…`);
    $('geneSearch').disabled = $('geneSearchButton').disabled = true;
    try {
        await loadGenes(graph);
        $('geneSearch').disabled = $('geneSearchButton').disabled = false;
        setStatus(`${graph.label} selected (${graph.samples.length} genomes, ${formatBp(state.genes.list.length)} genes). Choose a chromosome.`);
    } catch (err) {
        showError(`Could not load the gene index: ${err.message}`);
    }
    if (!fromUrl) updateURL();
}

async function selectChromosome(name, { fromUrl = false } = {}) {
    if (state.chrom && state.chrom.name === name && state.index) return;
    const chrom = state.graph.chromosomes.find(c => c.name === name);
    if (!chrom) { showError(`${name} is not a chromosome of ${state.graph.id}`); return; }
    $('chromSelect').value = name;
    clearView(); view.active = null;
    setChromosomeControlsEnabled(false);
    setStatus(`Loading ${name}…`, "#d35400");
    const t0 = performance.now();
    const index = await openChromosome(state.graph, chrom);
    if (!index) return;
    layoutColumns();
    await Promise.all(view.hits.filter(h => !h.problemKind && h.graphChrom === name).map(resolveHit));
    if (view.hits.length) alignReport();
    setChromosomeControlsEnabled(true);
    $('lengthToggle').disabled = !index.has_lengths;
    renderGenomeList();
    updateOverview();
    if (!fromUrl) {
        await goToColumns(0, 0, { animate: false, keepZoom: false });
        updateURL({ start: index.starts[0], end: null, replace: true });
    }
    render(true);
    setStatus(`${state.graph.id} ${name}: ${formatBp(index.starts.length)} blocks, ${formatBp(chrom.end)} bp (${((performance.now() - t0) / 1000).toFixed(1)} s)`, "var(--primary-color)");
}

// switching between graphs of the same reference (e.g. two aligners) keeps the chromosome and region
async function switchGraph(graphId) {
    const prev = state.graph, chrom = state.chrom && state.chrom.name, region = state.index ? currentRegion() : null;
    await selectGraph(graphId);
    const g = state.graph;
    if (!g || !prev || !chrom || !region || g.reference !== prev.reference || !g.chromosomes.some(c => c.name === chrom)) return;
    await selectChromosome(chrom, { fromUrl: true });
    await jumpToPosition(region.start, region.end, null, { fromUrl: true });
    updateHighlights();
    updateURL({ start: region.start, end: region.end, replace: true });
}
$('graphSelect').addEventListener('change', e => switchGraph(e.target.value).catch(err => showError(err.message)));
$('chromSelect').addEventListener('change', e => {
    if (e.target.value) selectChromosome(e.target.value).catch(err => showError(`Could not load chromosome: ${err.message}`));
});

// ---------------------------------------------------------------- navigation

async function jumpToPosition(start, end, label = null, { fromUrl = false } = {}) {
    if (!state.index) return;
    const a = columnIndexForPosition(start), b = end ? columnIndexForPosition(end) : a;
    await goToColumns(Math.min(a, b), Math.max(a, b));
    if (!fromUrl) updateURL({ gene: label, start, end });
    setStatus(`Viewing ${label || 'region'} near ${state.chrom.name}:${formatBp(start)}`, "var(--primary-color)");
}

function jumpFromInputs() {
    const start = parseInt($('jumpStart').value, 10), end = parseInt($('jumpEnd').value, 10);
    if (!state.index) { showError("Select a graph and chromosome before jumping to a region."); return; }
    if (start && !isNaN(start)) jumpToPosition(start, isNaN(end) ? null : end);
}
$('jumpButton').addEventListener('click', jumpFromInputs);
["jumpStart", "jumpEnd"].forEach(id => $(id).addEventListener("keypress", e => { if (e.key === "Enter") { e.preventDefault(); jumpFromInputs(); } }));

// overview bar
function updateOverview() {
    const overview = $('overview');
    if (!state.index) { overview.classList.add('empty'); return; }
    overview.classList.remove('empty');
    const { starts, ends } = state.index;
    const n = starts.length, chromStart = starts[0], chromEnd = ends[n - 1];
    const span = Math.max(1, chromEnd - chromStart);
    const [first, last] = visibleColumnRange();
    const win = $('overview-window');
    win.style.left = `${(starts[first] - chromStart) / span * 100}%`;
    win.style.width = `${(ends[last] - starts[first]) / span * 100}%`;
    $('overview-label').innerText = `${state.chrom.name}:${formatBp(starts[first])}–${formatBp(ends[last])} of ${formatBp(chromEnd)} bp`;
}
function moveToOverviewPosition(event) {
    if (!state.index) return;
    const rect = $('overview-track').getBoundingClientRect();
    const fraction = Math.max(0, Math.min(1, (event.clientX - rect.left) / rect.width));
    const { starts, ends } = state.index;
    const pos = starts[0] + fraction * (ends[ends.length - 1] - starts[0]);
    const idx = columnIndexForPosition(pos);
    goToColumns(idx, idx, { animate: false, keepZoom: true });
}
const overviewTrack = $('overview-track');
overviewTrack.addEventListener('pointerdown', e => { overviewTrack.setPointerCapture(e.pointerId); moveToOverviewPosition(e); });
overviewTrack.addEventListener('pointermove', e => { if (overviewTrack.hasPointerCapture(e.pointerId)) moveToOverviewPosition(e); });

let urlTimer = null;
view.onViewChange = () => {
    updateOverview();
    clearTimeout(urlTimer);    // keep the URL on the current region, without flooding the history
    urlTimer = setTimeout(() => {
        const r = currentRegion();
        if (r) updateURL({ start: r.start, end: r.end, replace: true, gene: new URLSearchParams(window.location.search).get('gene') });
    }, 600);
};

// ---------------------------------------------------------------- gene search

let geneResults = [];
async function goToGene(gene, { fromUrl = false } = {}) {
    $('geneResults').hidden = true;
    $('geneSearch').value = gene.name;
    $('jumpStart').value = gene.start; $('jumpEnd').value = gene.end;
    if (!state.graph.chromosomes.some(c => c.name === gene.chrom)) {
        showError(`${gene.name} is on ${gene.chrom}, which is not in ${state.graph.id}`);
        return;
    }
    await selectChromosome(gene.chrom, { fromUrl: true });
    await jumpToPosition(gene.start, gene.end, gene.name, { fromUrl: true });
    updateURL({ gene: gene.name, start: gene.start, end: gene.end, replace: fromUrl });
}

async function findGene(query, { fromUrl = false } = {}) {
    if (!state.graph) { showError("Select a graph before searching for a gene."); return; }
    const hits = searchGenes(query);
    if (!hits.length) { showError(`Gene '${query}' not found in ${state.graph.id}.`); return; }
    const exact = hits.filter(g => g.name.toLowerCase() === query.trim().toLowerCase());
    if (exact.length === 1 || hits.length === 1 || fromUrl) { await goToGene(exact[0] || hits[0], { fromUrl }); return; }
    showGeneResults(hits);
}

function showGeneResults(hits) {
    geneResults = hits;
    const box = $('geneResults');
    box.replaceChildren();
    hits.forEach((g, n) => {
        const div = document.createElement('div');
        div.innerHTML = `${escapeHtml(g.name)} <span class="src">${escapeHtml(g.chrom)}:${formatBp(g.start)}${sourceInfo(g.source).label ? ` · ${escapeHtml(sourceInfo(g.source).label)}` : ''}</span>`;
        div.addEventListener('mousedown', e => { e.preventDefault(); goToGene(g); });
        if (n === 0) div.classList.add('active');
        box.append(div);
    });
    box.hidden = false;
}

$('geneSearchButton').addEventListener('click', () => findGene($('geneSearch').value));
$('geneSearch').addEventListener('keydown', e => {
    if (e.key === "Enter") { e.preventDefault(); findGene($('geneSearch').value); }
    if (e.key === "Escape") $('geneResults').hidden = true;
});
$('geneSearch').addEventListener('input', () => {
    const q = $('geneSearch').value;
    if (q.trim().length >= 3) { const hits = searchGenes(q, 15); if (hits.length) showGeneResults(hits); else $('geneResults').hidden = true; }
    else $('geneResults').hidden = true;
});
$('geneSearch').addEventListener('blur', () => setTimeout(() => { $('geneResults').hidden = true; }, 150));

// ---------------------------------------------------------------- genome picker & legend

function setSampleSelected(sample, selected) {
    view.selected = view.selected.filter(s => s !== sample);
    if (selected) view.selected.push(sample);
    syncGenomeList(); updateLegend(); updateHighlights();
    const r = currentRegion();
    updateURL({ start: r && r.start, end: r && r.end, replace: true });
}

function renderGenomeList() {
    const list = $('genomeList');
    list.replaceChildren();
    if (state.graph) {
        const filter = $('genomeFilter').value.trim().toLowerCase();
        state.graph.samples.filter(s => s.toLowerCase().includes(filter)).forEach(sample => {
            const label = document.createElement('label');
            const checkbox = document.createElement('input');
            checkbox.type = 'checkbox';
            checkbox.dataset.sample = sample;
            checkbox.addEventListener('change', () => setSampleSelected(sample, checkbox.checked));
            const swatch = document.createElement('span');
            swatch.className = 'swatch';
            label.append(checkbox, swatch, document.createTextNode(sample));
            list.append(label);
        });
    }
    syncGenomeList();
}

function syncGenomeList() {
    document.querySelectorAll('#genomeList input[type="checkbox"]').forEach(cb => {
        cb.checked = view.selected.includes(cb.dataset.sample);
        cb.nextSibling.style.background = cb.checked ? colorScale(cb.dataset.sample) : 'transparent';
    });
    const total = state.graph ? state.graph.samples.length : 0;
    $('genomeCount').innerText = `${view.selected.length} of ${total} selected`;
    $('samplePicker').innerText = view.selected.length ? `Highlight Genomes (${view.selected.length}) ▾` : "Highlight Genomes ▾";
}

function updateLegend() {
    const legend = $('legend');
    legend.replaceChildren();
    legend.hidden = view.selected.length === 0 && !state.index;
    view.selected.forEach(sample => {
        const item = document.createElement('div');
        item.className = 'legend-item';
        const swatch = document.createElement('span');
        swatch.className = 'swatch';
        swatch.style.background = colorScale(sample);
        const remove = document.createElement('span');
        remove.className = 'legend-remove';
        remove.title = `Stop highlighting ${sample}`;
        remove.innerText = '✕';
        remove.addEventListener('click', () => setSampleSelected(sample, false));
        item.append(swatch, document.createTextNode(sample), remove);
        legend.append(item);
    });
    const note = document.createElement('div');
    note.className = 'legend-note';
    note.innerHTML = 'Dashed wire = reverse strand (−)';
    legend.append(note);
}

['legend', 'aboutPanel', 'blockPanel', 'alignPanel'].forEach(id => {
    $(id).addEventListener('mousedown', e => e.stopPropagation());
    $(id).addEventListener('wheel', e => e.stopPropagation());
    $(id).addEventListener('dblclick', e => e.stopPropagation());
});
// side panels share the right side of the viewer: one at a time, and the genome list closes when one opens
const SIDE_PANELS = ['aboutPanel', 'blockPanel', 'alignPanel'];
function showOnly(id) {
    SIDE_PANELS.forEach(p => { $(p).hidden = p !== id; });
    $('genome-panel').hidden = true;
}
$('samplePicker').addEventListener('click', () => {
    const panel = $('genome-panel');
    panel.hidden = !panel.hidden;
    if (!panel.hidden) $('genomeFilter').focus();
});
$('genomeFilter').addEventListener('input', renderGenomeList);
$('genomeClear').addEventListener('click', () => { view.selected = []; syncGenomeList(); updateLegend(); updateHighlights(); });
document.addEventListener('click', e => { if (!$('genome-picker').contains(e.target)) $('genome-panel').hidden = true; });
document.addEventListener('keydown', e => {
    if (e.key === 'Escape') { $('genome-panel').hidden = true; ['aboutPanel', 'blockPanel'].forEach(id => { $(id).hidden = true; }); }
});
document.addEventListener('click', e => { if (e.target.dataset && e.target.dataset.close) $(e.target.dataset.close).hidden = true; });

// ---------------------------------------------------------------- about panel (provenance from the manifest)

$('aboutButton').addEventListener('click', () => {
    const panel = $('aboutPanel');
    if (!panel.hidden) { panel.hidden = true; return; }
    showOnly(null);
    const g = state.graph, m = state.manifest;
    const prov = Object.entries(g.provenance || {}).map(([k, v]) => `<dt>${escapeHtml(k.replace(/_/g, ' '))}</dt><dd>${escapeHtml(v)}</dd>`).join('');
    const link = (text, url) => url ? `<a href="${escapeHtml(url)}" target="_blank" rel="noopener">${escapeHtml(text || url)}</a>` : escapeHtml(text || '');
    const rp = g.reference_paper;
    const paper = rp ? `<dt>publication</dt><dd>${link(rp.text, rp.url)}</dd>` : '';
    const sourcesOut = (g.data_sources || []).length
        ? `<dt>data sources</dt><dd>${g.data_sources.map(d => link(d.label, d.url)).join('<br>')}</dd>` : '';
    const sources = g.gene_sources.filter(s => sourceInfo(s).label).map(s => {
        const info = sourceInfo(s);
        return `<li>${escapeHtml(info.label || s)}${info.origin ? `<br><span class="note">${escapeHtml(info.origin)}</span>` : ''}${(info.links || []).length ? `<br><span class="note">links to ${info.links.map(l => escapeHtml(l.label || l.url)).join(', ')}</span>` : ''}</li>`;
    }).join('');
    panel.innerHTML = `<span class="close" data-close="aboutPanel">✕</span><h3>${escapeHtml(g.label)}</h3>
        <dl><dt>species</dt><dd><i>${escapeHtml(g.species)}</i></dd><dt>reference genome</dt><dd>${escapeHtml(g.reference)}</dd>
        <dt>genomes</dt><dd>${g.samples.length}</dd><dt>chromosomes</dt><dd>${g.chromosomes.map(c => c.name).join(', ')}</dd>
        ${g.barleygraph ? `<dt>barleygraph graph</dt><dd><code>${escapeHtml(g.barleygraph)}</code></dd>` : ''}${paper}${sourcesOut}${prov}
        <dt>data built</dt><dd>${escapeHtml(g.built)} (viewer data ${escapeHtml(m.build_id)}, builder ${escapeHtml(m.builder_commit)})</dd></dl>
        <h3 style="margin-top:10px;">Gene annotation</h3><ul style="margin:0; padding-left:18px;">${sources}</ul>`;
    showOnly('aboutPanel');
});

// ---------------------------------------------------------------- block panel (all genomes of a segment, with coordinates)

view.onBlockClick = async seg => {
    const panel = $('blockPanel');
    const { starts, ends } = state.index;
    panel.innerHTML = `<span class="close" data-close="blockPanel">✕</span><h3>Block ${state.chrom.name}:${formatBp(starts[seg.col])}-${formatBp(ends[seg.col])}</h3><div class="note">Loading…</div>`;
    showOnly('blockPanel');
    let det = { hash: null, coords: null };
    try { det = await segmentDetails(seg); } catch (e) { console.warn(e); }
    const hasCoords = !!det.coords;
    const locOf = j => { const x = hasCoords ? det.coords[j] : null; return x ? `${x.chr}:${x.start}-${x.end}` : ''; };
    const strandOf = j => (seg.strands ? seg.strands[j] : '+');
    const record = j => { const x = det.coords[j]; return x && { genome: sampleName(seg.samples[j]), chr: x.chr, start: x.start, end: x.end, regions: x.regions, strand: strandOf(j) }; };
    // FASTA only for genomes whose assembly is public (accession in the manifest)
    const hasFasta = j => !!(hasCoords && det.coords[j] && accessionOf(sampleName(seg.samples[j]), det.coords[j].chr));
    const anyFasta = seg.samples.some((_, j) => hasFasta(j));
    const blockName = `${state.chrom.name}:${formatBp(starts[seg.col])}-${formatBp(ends[seg.col])}`;
    const rows = seg.samples.map((i, j) =>
        `<tr><td>${escapeHtml(sampleName(i))}</td><td>${strandOf(j)}</td>${hasCoords ? `<td>${escapeHtml(locOf(j))}</td>` : ''}${anyFasta ? `<td>${hasFasta(j) ? `<button class="copy-btn fasta-btn" data-fasta="${j}" title="Sequence of ${escapeHtml(sampleName(i))} in this block">FASTA</button>` : ''}</td>` : ''}</tr>`).join('');
    const tsv = [hasCoords ? 'genome\tstrand\tlocation' : 'genome\tstrand',
        ...seg.samples.map((i, j) => [sampleName(i), strandOf(j), ...(hasCoords ? [locOf(j)] : [])].join('\t'))].join('\n');
    panel.innerHTML = `<span class="close" data-close="blockPanel">✕</span>
        <h3>Block ${state.chrom.name}:${formatBp(starts[seg.col])}-${formatBp(ends[seg.col])}</h3>
        <div class="note">hapID <code>${escapeHtml(det.hash || '?')}</code></div>
        <div class="note">${seg.samples.length} genomes${seg.len ? ` · length ${lengthText(seg)}` : ''}</div>
        <div class="row-actions"><button class="copy-btn" id="copyBlock">Copy table (TSV)</button>
        <button class="copy-btn theme-btn" id="highlightBlock">Highlight these genomes</button>
        ${anyFasta ? '<button class="copy-btn theme-btn" id="fastaBlock" title="Sequences of all genomes in this block">FASTA</button>' : ''}</div>
        <table><tr><th>genome</th><th>strand</th>${hasCoords ? '<th>location</th>' : ''}${anyFasta ? '<th></th>' : ''}</tr>${rows}</table>`;
    if (anyFasta) {
        const open = (recs, title) => openFasta(recs.filter(Boolean), { title, block: blockName, hash: det.hash });
        $('fastaBlock').addEventListener('click', () => open(seg.samples.map((_, j) => record(j)), `FASTA · ${seg.samples.length} genomes · block ${blockName}`));
        panel.querySelectorAll('[data-fasta]').forEach(btn => btn.addEventListener('click', () => {
            const r = record(+btn.dataset.fasta);
            open([r], `FASTA · ${r.genome} · block ${blockName}`);
        }));
    }
    $('copyBlock').addEventListener('click', () => navigator.clipboard.writeText(tsv).then(() => { $('copyBlock').innerText = 'Copied'; }));
    $('highlightBlock').addEventListener('click', () => {
        seg.samples.map(sampleName).forEach(s => { if (!view.selected.includes(s)) view.selected.push(s); });
        syncGenomeList(); updateLegend(); updateHighlights();
    });
};

// ---------------------------------------------------------------- alignments (align2graph / barleymap)

// Report of the hits in the alignment panel (refreshed when a chromosome loads and places its hits)
function alignReport() {
    const hits = view.hits, report = [...(view.hitErrors || [])];
    const missingGenomes = [...new Set(hits.filter(h => h.problemKind === 'genome').map(h => h.genome))];
    if (missingGenomes.length) report.push(`Genomes not in ${escapeHtml(state.graph.id)}: ${missingGenomes.map(escapeHtml).join(', ')}`);
    const noCoords = hits.filter(h => h.problemKind === 'coords');
    hits.forEach(h => {
        if (h.problemKind) return;
        const where = h.genome ? `${h.chrom}@${h.genome}:${formatBp(h.start)}-${formatBp(h.end)}` : `${h.chrom}:${formatBp(h.start)}-${formatBp(h.end)}`;
        const name = h.label && h.label !== h.genome ? `${escapeHtml(h.label)} ` : '';
        const here = h.genome ? sampleName(genomeIndex(h.genome)) : null;
        const alias = here && here.toLowerCase() !== h.genome.toLowerCase() ? ` (${escapeHtml(here)} in this graph)` : '';
        if (h.cols) report.push(`✔ ${name}${escapeHtml(where)}${alias}: ${h.cols[1] - h.cols[0] + 1} block(s)`);
        else if (h.problem) report.push(`✘ ${name}${escapeHtml(where)}: ${escapeHtml(h.problem)}`);
        else report.push(`· ${name}${escapeHtml(where)}: on ${escapeHtml(h.graphChrom)} (open it to place)`);
    });
    if (noCoords.length) report.push(`✘ ${noCoords.length} hit${noCoords.length > 1 ? 's' : ''} could not be placed on ${escapeHtml(state.graph.id)}.`);
    $('alignReport').innerHTML = report.join('<br>');
}

async function showAlignments(text, { fromUrl = false, moveTo = true } = {}) {
    const { hits, highlight, errors } = parseAlignments(text);
    view.hitErrors = errors.length ? [`Not understood: ${errors.map(escapeHtml).join('; ')}`] : [];
    if (!hits.length) { $('alignReport').innerHTML = view.hitErrors.join('<br>') || 'Nothing to show.'; return; }
    view.hits = hits;
    genomesOfGraph(highlight).filter(s => !view.selected.includes(s)).forEach(s => view.selected.push(s));
    hits.filter(h => h.genome && genomeIndex(h.genome) < 0)
        .forEach(h => { h.problem = `genome ${h.genome} is not in ${state.graph.id}`; h.problemKind = 'genome'; });
    const chromOk = hits.filter(h => !h.problemKind && state.graph.chromosomes.some(c => c.name === h.graphChrom));
    if (moveTo && chromOk.length) await selectChromosome(chromOk[0].graphChrom, { fromUrl: true });
    if (state.index) await Promise.all(hits.filter(h => !h.problemKind && h.graphChrom === state.chrom.name).map(resolveHit));
    alignReport();
    syncGenomeList(); updateLegend();
    const first = hits.find(h => h.cols && state.chrom && h.graphChrom === state.chrom.name);
    if (moveTo && first) await goToColumns(first.cols[0], first.cols[1]);
    if (state.index) render(true);
    if (!fromUrl) { const r = currentRegion(); updateURL({ start: r && r.start, end: r && r.end }); }
}

$('alignButton').addEventListener('click', () => { const open = $('alignPanel').hidden; showOnly(open ? 'alignPanel' : null); });
$('alignShow').addEventListener('click', () => showAlignments($('alignInput').value).catch(err => showError(err.message)));
$('alignClear').addEventListener('click', () => {
    view.hits = []; $('alignReport').innerHTML = ''; drawHits();
    const r = currentRegion(); updateURL({ start: r && r.start, end: r && r.end, replace: true });
});
$('alignLink').addEventListener('click', () => navigator.clipboard.writeText(window.location.href).then(() => { $('alignLink').innerText = 'Link copied'; setTimeout(() => { $('alignLink').innerText = 'Copy link'; }, 1500); }));

// ---------------------------------------------------------------- start

initView($('viewer'));
loadManifest().then(manifest => {
    const sel = $('graphSelect');
    sel.replaceChildren(new Option("-- Select --", ""));
    manifest.graphs.forEach(g => sel.add(new Option(g.label, g.id)));
    $('version-tag').innerText = `v3.0 · ${String(manifest.built).slice(0, 10)}`;
    setStatus("Select a graph to begin.");
    return applyUrlState();
}).catch(err => showError(`Could not start: ${err.message}`));
