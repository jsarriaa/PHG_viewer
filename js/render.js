// Drawing: pipes (segments), transitions, gene labels, genome highlights (with their gaps) and alignment hits.
// Layout (segment y) is precomputed by build_viewer_data.py; here only the visible blocks are drawn.
import { state, loadTilesForRange, tileOf, tileLoaded, transitionsInto, sampleName, sampleStrand,
         segmentDetails, columnContaining } from './data.js';
import { TRANSITION, setColumns, colLeft, colRight, colCenter, railStart, railEnd, columnAt } from './geometry.js';
import { genesInRange, geneLinks, openGeneLink, sourceColor, sourceInfo } from './genes.js';

const strandOffset = 4;
// "Real length" drawing: the blocks are wider for longer ranges (geometry.js). Inside a block the haplotypes are to
// scale with the reference, whose length is marked at 85% of the width; if there are longer haplotypes the mark moves
// left so that the longest fits, down to the middle: those of more than twice the reference are cut
const maxRatio = 2, refMarkMax = 0.85;
const refMark = c => railStart(c) + (railEnd(c) - railStart(c)) * Math.min(refMarkMax, 1 / Math.min(maxRatio, state.longest[c] || 1));
const labelFrom = 0.2;            // the length is written on haplotypes this much shorter or longer than the reference
const labelMinZoom = 0.45;
export const minZoom = 0.02;

export const view = {
    svg: null, g: null, zoom: null, width: 0, height: 0,
    transform: d3.zoomIdentity, selected: [], hits: [],
    realLength: true,             // haplotypes drawn with their length (false: all of the same size)
    onBlockClick: null, onViewChange: null,
};
// Assigned in selection order, so the first 20 highlighted genomes all get distinct colours
export const colorScale = d3.scaleOrdinal([...d3.schemeTableau10, ...d3.schemeSet1.slice(0, 8), "#17becf", "#bcbd22"]);
const formatBp = d3.format(",");
export const formatSize = n => n < 1000 ? `${n} bp` : n < 1e6 ? `${+(n / 1000).toPrecision(3)} kb` : `${+(n / 1e6).toPrecision(3)} Mb`;
// length in the tooltip and the block panel
export const lengthText = seg => seg.len < 10000 ? `${formatBp(seg.len)} bp` : formatSize(seg.len);
const showsLengths = () => view.realLength && !!(state.index && state.index.has_lengths);
// zoomed out: lengths and cut signs would be too small to read, so they are not drawn
const isFar = () => view.transform.k < labelMinZoom;
// where the haplotype's bar ends inside its block
const barEnd = d => d.len ? d.x1 + Math.max(2, (refMark(d.col) - d.x1) * Math.min(maxRatio, d.len / d.refLen)) : d.x2;
const lineGen = d3.linkHorizontal().x(d => d.x).y(d => d.y);
const tooltip = d3.select("#tooltip");

export function escapeHtml(text) {
    return String(text).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
}
export function moveTooltip(e) { tooltip.style("left", (e.pageX + 20) + "px").style("top", (e.pageY - 20) + "px"); }
export function hideTooltip() { tooltip.style("display", "none"); }
function showTooltip(html) { tooltip.style("display", "block").html(html); }

const listSamples = (idx, max = 25) => {
    const names = idx.map(sampleName);
    return escapeHtml(names.slice(0, max).join(', ')) + (names.length > max ? ` … (+${names.length - max})` : '');
};

export function initView(viewerDiv) {
    view.width = viewerDiv.clientWidth;
    view.height = viewerDiv.clientHeight;
    view.svg = d3.select(viewerDiv).append("svg").attr("width", view.width).attr("height", view.height);
    view.g = view.svg.append("g");
    view.zoom = d3.zoom().scaleExtent([minZoom, 10]).on("zoom", e => {
        const wasFar = isFar();
        view.g.attr("transform", e.transform);
        view.transform = e.transform;
        hideTooltip();
        if (state.index) { render(showsLengths() && wasFar !== isFar()); if (view.onViewChange) view.onViewChange(); }
    });
    view.transform = d3.zoomIdentity.translate(50, view.height / 2 + 100);
    view.svg.call(view.zoom).call(view.zoom.transform, view.transform);
    window.addEventListener('resize', () => {
        view.width = viewerDiv.clientWidth;
        view.height = viewerDiv.clientHeight;
        view.svg.attr("width", view.width).attr("height", view.height);
        if (state.index) { render(true); if (view.onViewChange) view.onViewChange(); }
    });
}

export function clearView() {
    view.g.selectAll("*").remove();
    lastStart = lastEnd = -1;
}

export function visibleColumnRange() {
    const t = view.transform;
    return [columnAt(-t.x / t.k), columnAt((view.width - t.x) / t.k)];
}

// Sets the width of the blocks for the open chromosome and the current drawing mode
export function layoutColumns() {
    setColumns(state.index.starts, state.index.ends, showsLengths());
}

// Changes between real length and equal size, keeping the same place of the graph in the middle of the screen
export function setRealLength(real) {
    if (!state.index) { view.realLength = real; return; }
    view.svg.interrupt();
    const t = view.transform, x = (view.width / 2 - t.x) / t.k;
    const c = columnAt(x), f = (x - colLeft(c)) / (colRight(c) - colLeft(c));
    view.realLength = real;
    layoutColumns();
    const x2 = colLeft(c) + f * (colRight(c) - colLeft(c));
    lastStart = lastEnd = -1;
    view.svg.call(view.zoom.transform, d3.zoomIdentity.translate(view.width / 2 - x2 * t.k, t.y).scale(t.k));
}

// Translate-y that puts the top of the pipes in blocks lo..hi near the top of the screen
export function topAlignedY(lo, hi, k) {
    let topY = Infinity;
    for (let idx = lo; idx <= hi; idx++) {
        (state.segsByCol[idx] || []).forEach(s => { topY = Math.min(topY, s.y - s.base_t / 2); });
    }
    if (!isFinite(topY)) {   // tiles not loaded yet: use the tile's extent
        const tile = state.index.tiles[tileOf(lo)];
        topY = tile ? tile.ymin : 0;
    }
    return 20 - (topY - 240) * k;
}

// Moves the view to blocks lo..hi (loads their tiles first)
export async function goToColumns(lo, hi, { animate = true, keepZoom = false } = {}) {
    await loadTilesForRange(lo - 2, hi + 2);
    const k = keepZoom ? view.transform.k
        : Math.max(minZoom, Math.min(1, (view.width * 0.9) / (colRight(hi) - colLeft(lo))));
    const centerX = (colLeft(lo) + colRight(hi)) / 2;
    const target = d3.zoomIdentity.translate(view.width / 2 - centerX * k, topAlignedY(lo, hi, k)).scale(k);
    if (animate) view.svg.transition().duration(800).call(view.zoom.transform, target);
    else view.svg.interrupt().call(view.zoom.transform, target);
}

let lastStart = -1, lastEnd = -1, pendingRender = false;

export function render(force = false) {
    if (!state.index) return;
    const n = state.index.starts.length;
    const [viewStart, viewEnd] = visibleColumnRange();
    const safeLeft = lastStart === 0 || viewStart > lastStart + 5;
    const safeRight = lastEnd === n - 1 || viewEnd < lastEnd - 5;
    if (!force && lastStart !== -1 && safeLeft && safeRight) return;

    const buffer = 40;
    const lo = Math.max(0, viewStart - buffer), hi = Math.min(n - 1, viewEnd + buffer);
    lastStart = lo; lastEnd = hi;

    // tiles not loaded yet: request them, draw what is there, redraw when they arrive
    let missing = false;
    for (let tt = tileOf(lo); tt <= tileOf(hi); tt++) if (!tileLoaded(tt)) missing = true;
    if (missing && !pendingRender) {
        pendingRender = true;
        loadTilesForRange(lo, hi).then(() => { pendingRender = false; render(true); })
            .catch(err => { pendingRender = false; console.error(err); });
    }
    draw(lo, hi);
}

function draw(lo, hi) {
    const g = view.g;
    g.selectAll("*").remove();
    const segsByCol = state.segsByCol, { starts, ends } = state.index;
    const colTop = idx => { const s = segsByCol[idx]; return s && s.length ? d3.min(s, d => d.y - d.base_t / 2) : null; };
    const colBottom = idx => { const s = segsByCol[idx]; return s && s.length ? d3.max(s, d => d.y + d.base_t / 2) : null; };

    const viewSegs = [], viewTrans = [], viewBridges = [];
    for (let c = lo; c <= hi; c++) {
        if (!segsByCol[c]) continue;
        segsByCol[c].forEach(s => viewSegs.push(s));
        if (c > lo) transitionsInto(c).forEach(tr => viewTrans.push(tr));
        (state.bridgesByTarget.get(c) || []).forEach(b => viewBridges.push({ ...b, col: c }));
    }
    const segAt = (col, k) => (segsByCol[col] || [])[k];

    // loading placeholder text for tiles still on the way
    for (let c = lo; c <= hi; c += state.index.tile_size) {
        if (!segsByCol[c]) {
            const tile = state.index.tiles[tileOf(c)];
            g.append("text").attr("class", "loading-text").attr("x", colCenter(c)).attr("y", tile ? tile.ymin : 0)
                .text("Loading blocks…");
        }
    }

    // rulers
    const lastCol = starts.length - 1;
    for (let c = lo; c <= hi; c++) {
        const top0 = colTop(c);
        if (top0 === null) continue;
        if (c < lastCol) {
            const nextTop = colTop(c + 1), nextBottom = colBottom(c + 1);
            const top = nextTop === null ? top0 : Math.min(top0, nextTop);
            const bottom = nextBottom === null ? colBottom(c) : Math.max(colBottom(c), nextBottom);
            const bx = colRight(c);
            g.append("line").attr("class", "ruler-line").attr("x1", bx).attr("x2", bx).attr("y1", top - 40).attr("y2", bottom + 40);
            g.append("text").attr("class", "ruler-text").attr("x", bx).attr("y", top - 60).text(`${state.chrom.name}:${ends[c]}`);
        }
        if (c === 0) {
            const sx = colLeft(c);
            g.append("line").attr("class", "ruler-line").attr("x1", sx).attr("x2", sx).attr("y1", top0 - 40).attr("y2", colBottom(0) + 40);
            g.append("text").attr("class", "ruler-text").attr("x", sx).attr("y", top0 - 60).text(`${state.chrom.name}:${starts[0]}`);
        }
    }

    // gene labels, placed on the block where the gene starts, stacked per block; arrow = the gene's own strand
    const offsets = {};
    genesInRange(state.chrom.name, starts[lo], ends[hi]).forEach(gene => {
        const c = columnContaining(gene.start);
        if (c < lo || c > hi || !segsByCol[c]) return;
        const centerX = colCenter(c);
        const off = offsets[c] || 0;
        const y = colTop(c) - 110 - off;
        const arrow = gene.strand === '+' ? ' →' : gene.strand === '-' ? ' ←' : '';
        const links = geneLinks(gene);
        const linkNote = links.length ? `<br>Click: ${escapeHtml(links[0].label)}${links[1] ? ` · Shift+click: ${escapeHtml(links[1].label)}` : ''}` : '';
        const label = g.append("text").attr("class", "gene-text" + (links.length ? " linked" : ""))
            .style("fill", sourceColor(gene.source))
            .attr("x", centerX).attr("y", y).attr("transform", `rotate(-30, ${centerX}, ${y})`).text(gene.name + arrow)
            .on("mouseover", () => showTooltip(
                (sourceInfo(gene.source).label ? `<div style="color:${sourceColor(gene.source)}; margin-bottom:5px;"><strong>${escapeHtml(sourceInfo(gene.source).label)}</strong></div>` : '') +
                `<strong>${escapeHtml(gene.name)}</strong><br>${escapeHtml(gene.chrom)}:${formatBp(gene.start)}-${formatBp(gene.end)}<br>` +
                `<span style="color:var(--dim-text);">Strand: ${escapeHtml(gene.strand)}${linkNote}</span>`))
            .on("mousemove", moveTooltip).on("mouseout", hideTooltip);
        if (links.length) label.on("click", e => { e.stopPropagation(); openGeneLink(gene, e.shiftKey ? 1 : 0).catch(err => window.dispatchEvent(new CustomEvent('viewer:status', { detail: err.message }))); });
        offsets[c] = off + 22;
    });

    // transitions between consecutive blocks
    g.selectAll(".trans-group").data(viewTrans).enter().append("path")
        .attr("class", d => {
            const src = segAt(d.col - 1, d.src), tgt = segAt(d.col, d.tgt);
            return (src && src.placeholder) || (tgt && tgt.placeholder) ? "transition-ribbon placeholder-ribbon" : "transition-ribbon";
        })
        .attr("d", d => {
            const src = segAt(d.col - 1, d.src), tgt = segAt(d.col, d.tgt);
            if (!src || !tgt) return "";
            const cp = (tgt.x1 - src.x2) / 2;
            const sTop = src.y - src.base_t / 2, sBot = src.y + src.base_t / 2;
            const tTop = tgt.y - tgt.base_t / 2, tBot = tgt.y + tgt.base_t / 2;
            return `M ${src.x2},${sTop} C ${src.x2 + cp},${sTop} ${tgt.x1 - cp},${tTop} ${tgt.x1},${tTop} L ${tgt.x1},${tBot} C ${tgt.x1 - cp},${tBot} ${src.x2 + cp},${sBot} ${src.x2},${sBot} Z`;
        })
        .on("mouseover", function (e, d) {
            d3.select(this).style("fill", "var(--pipe-hover)");
            showTooltip(`<div style="color:var(--primary-color); margin-bottom:8px;"><strong>Transition</strong></div>
                <strong>Genomes: ${d.samples.length}</strong><br><br><span style="color:var(--dim-text);">${listSamples(d.samples, 15)}</span>`);
        })
        .on("mousemove", moveTooltip)
        .on("mouseout", function () { d3.select(this).style("fill", null); hideTooltip(); });

    // pipes
    const rails = g.selectAll(".rail-group").data(viewSegs).enter().append("g").attr("class", "rail-group")
        .style("cursor", "pointer")
        .on("mouseover", function (e, d) {
            d3.select(this).select(".base-pipe").style("fill", "var(--pipe-hover)");
            showTooltip(segmentTip(d, null));
            segmentDetails(d).then(det => {
                if (tooltip.style("display") !== "none" && hovered === d) showTooltip(segmentTip(d, det));
            }).catch(() => {});
            hovered = d;
        })
        .on("mousemove", moveTooltip)
        .on("mouseout", function () { d3.select(this).select(".base-pipe").style("fill", null); hovered = null; hideTooltip(); })
        .on("click", (e, d) => { if (view.onBlockClick) view.onBlockClick(d); });

    rails.filter(d => !d.placeholder).append("rect").attr("class", "base-pipe")
        .attr("x", d => d.x1).attr("width", d => d.x2 - d.x1)
        .attr("y", d => d.y - d.base_t / 2).attr("height", d => d.base_t);
    rails.filter(d => d.placeholder).append("rect").attr("class", "placeholder-pipe")
        .attr("x", d => d.x1).attr("width", d => d.x2 - d.x1)
        .attr("y", d => d.y - d.base_t / 2).attr("height", d => d.base_t);

    const real = showsLengths();
    if (real) rails.filter(d => !d.placeholder && d.len).append("rect").attr("class", "len-bar")
        .attr("x", d => d.x1).attr("width", d => barEnd(d) - d.x1)
        .attr("y", d => d.y - d.base_t / 2).attr("height", d => d.base_t);
    rails.filter(d => !d.placeholder).each(function (d) {
        const group = d3.select(this);
        const wire = (y, dash) => group.append("line").attr("class", real ? "inner-wire on-bar" : "inner-wire")
            .attr("x1", d.x1).attr("x2", real ? barEnd(d) : d.x2).attr("y1", y).attr("y2", y)
            .style("stroke-width", real ? 1.5 : 2.5).style("stroke-dasharray", dash)
            .style("stroke-linecap", "round").style("pointer-events", "none");
        if (d.is_mixed) { wire(d.y - strandOffset, "none"); wire(d.y + strandOffset, "4,4"); }
        else wire(d.y, d.has_neg ? "5,5" : "none");
    });

    view.active = { segs: viewSegs, trans: viewTrans, bridges: viewBridges, lo, hi };
    g.append("g").attr("id", "hits-layer");
    g.append("g").attr("id", "highlights-layer");
    if (real && !isFar()) drawLengthMarks(viewSegs.filter(d => !d.placeholder && d.len), lo, hi, colTop, colBottom);
    drawHits();
    updateHighlights();
}

// On top of everything: cut signs, lengths that differ from the reference, and the reference's length as a
// vertical mark across the block
function drawLengthMarks(segs, lo, hi, colTop, colBottom) {
    const layer = view.g.append("g");
    const over = segs.filter(d => d.len / d.refLen > maxRatio), other = segs.filter(d => Math.abs(d.len / d.refLen - 1) > labelFrom);
    const labelFits = d => d.x2 - barEnd(d) >= 45;         // after the bar, or else over its end
    // longer than the scale: cut sign
    layer.selectAll(null).data(over).enter().append("path").attr("class", "len-cut")
        .attr("d", d => {
            const h = d.base_t / 2 + 2;
            return [14, 8].map(x => `M ${d.x2 - x - 2},${d.y + h} L ${d.x2 - x + 2},${d.y - h}`).join(' ');
        });
    layer.selectAll(null).data(other).enter().append("text").attr("class", "len-text")
        .attr("x", d => labelFits(d) ? barEnd(d) + 4 : d.x2 - 20)
        .attr("text-anchor", d => labelFits(d) ? "start" : "end")
        .attr("y", d => d.y + 3.5).text(d => formatSize(d.len));
    const { starts, ends } = state.index;
    for (let c = lo; c <= hi; c++) {
        const top = colTop(c);
        if (top === null) continue;
        const x = refMark(c);
        layer.append("line").attr("class", "ref-mark").attr("x1", x).attr("x2", x).attr("y1", top - 8).attr("y2", colBottom(c) + 8);
        layer.append("text").attr("class", "ref-mark-text").attr("x", x).attr("y", top - 14).text(formatSize(ends[c] - starts[c] + 1));
    }
}

let hovered = null;

function segmentTip(d, det) {
    const head = `<div style="font-family:monospace; color:var(--primary-color); margin-bottom:8px; word-wrap:break-word;"><strong>${det ? escapeHtml(det.hash || '') : 'hapID…'}</strong></div>`;
    let tip = head + `<strong>Genomes: ${d.samples.length}</strong> · ${state.chrom.name}:${formatBp(state.index.starts[d.col])}-${formatBp(state.index.ends[d.col])}<br>${d.len ? `<strong>Length:</strong> ${lengthText(d)}<br>` : ''}<br>`;
    const pos = [], neg = [], unk = [];
    d.samples.forEach((i, j) => { const ch = d.strands ? d.strands[j] : '+'; (ch === '+' ? pos : ch === '-' ? neg : unk).push(i); });
    const coordOf = i => {
        if (!det || !det.coords) return '';
        const x = det.coords[d.samples.indexOf(i)];
        return x ? ` ${x.chr}:${formatBp(x.start)}-${formatBp(x.end)}` : '';
    };
    const block = (label, color, idx) => {
        if (!idx.length) return '';
        const shown = idx.slice(0, det && det.coords ? 12 : 25);
        const names = shown.map(i => escapeHtml(sampleName(i)) + (det && det.coords ? `<span style="color:var(--dim-text);">${escapeHtml(coordOf(i))}</span>` : '')).join(det && det.coords ? '<br>' : ', ');
        return `<span style="color:${color};">${label} = ${idx.length}</span><br><span style="font-size:12px; color:var(--dim-text);">${names}${idx.length > shown.length ? ` … (+${idx.length - shown.length})` : ''}</span><br><br>`;
    };
    tip += block('Forward strand (+)', 'var(--fwd-color)', pos) + block('Reverse strand (−)', 'var(--rev-color)', neg) + block('Strand unknown', 'var(--dim-text)', unk);
    tip += `<span style="color:var(--dim-text); font-size:11px;">Click for all genomes and coordinates</span>`;
    return tip;
}

// Where each highlighted genome runs inside a pipe: the genomes highlighted in the same pipe are spread
// evenly across its thickness (in selection order), so a single one runs through the middle. In a pipe
// with genomes on both strands, + and - genomes are spread over the upper and lower half.
function highlightLayout(segs, sel) {
    const pos = new Map();
    segs.forEach(seg => {
        const here = sel.filter(i => seg.samples.includes(i));
        if (!here.length) return;
        const top = seg.y - seg.base_t / 2;
        const lanes = seg.is_mixed
            ? [[here.filter(i => sampleStrand(seg, i) !== '-'), top, seg.base_t / 2],
               [here.filter(i => sampleStrand(seg, i) === '-'), seg.y, seg.base_t / 2]]
            : [[here, top, seg.base_t]];
        const m = new Map();
        lanes.forEach(([lane, y0, h]) => {
            const step = h / (lane.length + 1);
            const w = Math.max(0.8, Math.min(2.5, step * 0.8));
            lane.forEach((i, k) => m.set(i, { y: y0 + step * (k + 1), w }));
        });
        pos.set(seg, m);
    });
    return pos;
}

export function updateHighlights() {
    if (!view.active) return;
    const layer = d3.select("#highlights-layer");
    layer.selectAll("*").remove();
    const segAt = (col, k) => (state.segsByCol[col] || [])[k];
    const sel = view.selected.map(name => state.graph.samples.indexOf(name)).filter(i => i >= 0);
    if (!sel.length) return;
    const pos = highlightLayout(view.active.segs, sel);
    const at = (seg, i) => { const m = seg && pos.get(seg); return m ? m.get(i) : null; };
    sel.forEach(i => {
        const color = colorScale(state.graph.samples[i]);
        // with real lengths, the line is faint where the haplotype has already ended
        const mine = view.active.segs.filter(s => pos.has(s) && pos.get(s).has(i));
        const parts = showsLengths() ? [[d => d.x1, barEnd, 1], [barEnd, d => d.x2, 0.35]] : [[d => d.x1, d => d.x2, 1]];
        parts.forEach(([x1, x2, opacity]) => layer.selectAll(null).data(mine.filter(d => x2(d) > x1(d))).enter().append("line")
            .attr("x1", x1).attr("x2", x2).style("opacity", opacity)
            .attr("y1", d => at(d, i).y).attr("y2", d => at(d, i).y)
            .style("stroke", color).style("stroke-width", d => at(d, i).w).style("pointer-events", "none")
            .style("stroke-dasharray", d => sampleStrand(d, i) === '-' ? "4,4" : "none"));
        layer.selectAll(null).data(view.active.trans.filter(t => t.samples.includes(i))).enter().append("path")
            .attr("d", d => {
                const a = at(segAt(d.col - 1, d.src), i), b = at(segAt(d.col, d.tgt), i);
                if (!a || !b) return "";
                const src = segAt(d.col - 1, d.src), tgt = segAt(d.col, d.tgt);
                return lineGen({ source: { x: src.x2, y: a.y }, target: { x: tgt.x1, y: b.y } });
            })
            .style("stroke", color).style("stroke-width", d => {
                const a = at(segAt(d.col - 1, d.src), i), b = at(segAt(d.col, d.tgt), i);
                return a && b ? Math.min(a.w, b.w) : 0;
            })
            .style("fill", "none").style("pointer-events", "none");
        // genome absent in the blocks between: dotted line from where it was last present
        layer.selectAll(null).data(view.active.bridges.filter(b => b.samples.includes(i))).enter().append("path")
            .attr("d", d => {
                const tgt = segAt(d.col, d.tgt), b = at(tgt, i);
                if (!b) return "";
                const src = segAt(d.src[0], d.src[1]), a = at(src, i);
                const sx = src && a ? src.x2 : tgt.x1 - TRANSITION, sy = a ? a.y : b.y;
                return lineGen({ source: { x: sx, y: sy }, target: { x: tgt.x1, y: b.y } });
            })
            .style("stroke", color).style("stroke-width", 1.5).style("stroke-dasharray", "2,4").style("fill", "none").style("pointer-events", "none");
    });
}

export function drawHits() {
    if (!view.active) return;
    const layer = d3.select("#hits-layer");
    layer.selectAll("*").remove();
    view.hits.filter(h => h.cols && h.graphChrom === state.chrom.name).forEach(h => {
        const lo = Math.max(h.cols[0], view.active.lo), hi = Math.min(h.cols[1], view.active.hi);
        if (lo > hi) return;
        let top = Infinity, bottom = -Infinity;
        for (let c = lo; c <= hi; c++) (state.segsByCol[c] || []).forEach(s => {
            if (h.sample !== undefined && !s.samples.includes(h.sample)) return;
            top = Math.min(top, s.y - s.base_t / 2); bottom = Math.max(bottom, s.y + s.base_t / 2);
        });
        if (!isFinite(top)) return;
        const x1 = colLeft(lo) + 4, x2 = colRight(hi) - 4;
        layer.append("rect").attr("class", "hit-box").attr("x", x1).attr("y", top - 12)
            .attr("width", x2 - x1).attr("height", bottom - top + 24).attr("rx", 8);
    });
}
