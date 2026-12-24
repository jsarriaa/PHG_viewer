// Data access: manifest, chromosome index, tiles (segments + layout), hapID/coordinate tiles, gene index.
// Files are written by build_viewer_data.py (see viewer_config.yaml).

export const MIN_THICKNESS = 6, THICKNESS_PER_SAMPLE = 2.666;   // same as build_viewer_data.py

import { railStart, railEnd } from './geometry.js';

export const state = {
    manifest: null,
    graph: null,          // manifest graph entry
    chrom: null,          // manifest chromosome entry
    index: null,          // {starts, ends, tiles, has_coords, has_lengths}
    segsByCol: [],        // per block: [seg] once its tile is loaded
    longest: [],          // per block: length of its longest haplotype / length of the reference
    kOfCol: [],           // per block: Int32Array(samples) -> segment index or -1
    bridgesByTarget: new Map(),   // block -> [{src:[col,k], tgt:k, samples:[i]}]
    tiles: new Map(),     // tile number -> Promise
    hashTiles: new Map(), // tile number -> Promise of {hash, coords}
    genes: null,          // {sources, list, byChrom: Map(chrom -> {genes, starts}), byName}
    requestId: 0,
};

let buildId = "";

export async function fetchJsonGz(url, onProgress) {
    const response = await fetch(url + "?v=" + buildId);
    if (!response.ok) throw new Error(`HTTP ${response.status} loading ${url}`);
    let body = response.body;
    if (onProgress) {
        const total = parseInt(response.headers.get('Content-Length'), 10) || 0;
        let loaded = 0;
        body = body.pipeThrough(new TransformStream({
            transform(chunk, controller) { loaded += chunk.byteLength; onProgress(loaded, total); controller.enqueue(chunk); }
        }));
    }
    return new Response(body.pipeThrough(new DecompressionStream('gzip'))).json();
}

export async function loadManifest() {
    const response = await fetch("data/manifest.json?t=" + Date.now());
    if (!response.ok) throw new Error(`HTTP ${response.status} loading data/manifest.json`);
    state.manifest = await response.json();
    buildId = state.manifest.build_id;
    return state.manifest;
}

// a graph by its viewer id or by its barleygraph code (the name barleygraph prints after "Graph:")
export function graphById(id) {
    return state.manifest.graphs.find(g => g.id === id || g.barleygraph === id) || null;
}

// a chromosome of the graph by name, also as barleygraph writes it (chr4H_LR890099.1 -> chr4H)
export function chromByName(graph, name) {
    if (!graph || !name) return null;
    const find = n => graph.chromosomes.find(c => c.name === n) || graph.chromosomes.find(c => c.name.toLowerCase() === n.toLowerCase());
    return find(name) || find(name.split('_')[0]) || null;
}

export function sampleName(i) { return state.graph.samples[i]; }

// Index of a genome of the current graph (-1 if absent), also by the name it has in another graph
// (genome_synonyms in viewer_config.yaml: Du_Li_Huang is ZDM01467 in Pan76)
export function genomeIndex(name) {
    const { samples, synonyms = {} } = state.graph;
    const find = n => { const i = samples.indexOf(n); return i >= 0 ? i : samples.findIndex(s => s.toLowerCase() === n.toLowerCase()); };
    const i = find(name);
    if (i >= 0) return i;
    const other = Object.keys(synonyms).find(s => s.toLowerCase() === name.toLowerCase());
    return other ? samples.indexOf(synonyms[other]) : -1;
}

// Names -> names of the current graph, without repeats; unknown ones are left out
export function genomesOfGraph(names) {
    return [...new Set(names.map(genomeIndex).filter(i => i >= 0).map(sampleName))];
}

function chromDir() { return `data/${state.graph.id}/${state.chrom.name}`; }

// Opens a chromosome: loads its block index; tiles are loaded on demand
export async function openChromosome(graph, chrom) {
    state.graph = graph;
    state.chrom = chrom;
    state.index = null;
    state.segsByCol = [];
    state.kOfCol = [];
    state.longest = [];
    state.bridgesByTarget = new Map();
    state.tiles = new Map();
    state.hashTiles = new Map();
    const requestId = ++state.requestId;
    const index = await fetchJsonGz(`${chromDir()}/index.json.gz`);
    if (requestId !== state.requestId) return null;
    state.index = index;
    state.segsByCol = new Array(index.starts.length);
    state.kOfCol = new Array(index.starts.length);
    return index;
}

export function tileOf(col) { return Math.floor(col / state.index.tile_size); }

export function tileLoaded(t) { return state.tiles.has(t) && state.tiles.get(t).done; }

// Loads tile t (once); resolves when its blocks are in segsByCol
export function loadTile(t) {
    if (state.tiles.has(t)) return state.tiles.get(t);
    const requestId = state.requestId;
    const p = fetchJsonGz(`${chromDir()}/t${String(t).padStart(3, '0')}.json.gz`).then(tile => {
        if (requestId !== state.requestId) return;
        ingestTile(tile);
        p.done = true;
    });
    state.tiles.set(t, p);
    return p;
}

export function loadTilesForRange(lo, hi) {
    if (!state.index) return Promise.resolve();
    const n = state.index.starts.length;
    lo = Math.max(0, lo); hi = Math.min(n - 1, hi);
    const jobs = [];
    for (let t = tileOf(lo); t <= tileOf(hi); t++) jobs.push(loadTile(t));
    return Promise.all(jobs);
}

function ingestTile(tile) {
    const S = state.graph.samples.length;
    // last block (and segment) where each sample was seen, to find gaps (bridges) inside the tile
    const last = tile.entry.map(e => e ? [e[0], e[1]] : null);
    tile.segs.forEach((colSegs, j) => {
        const col = tile.c0 + j;
        const kOf = new Int32Array(S).fill(-1);
        const segs = colSegs.map((rec, k) => {
            const [y, samples] = rec;
            const strands = (rec.length > 2 && rec[2]) ? rec[2] : null;  // null: all forward
            const placeholder = rec.length > 3 && rec[3] === 1;
            samples.forEach(i => { kOf[i] = k; });
            let pos = 0, neg = 0;
            if (strands) for (const ch of strands) { if (ch === '+') pos++; else if (ch === '-') neg++; }
            else pos = samples.length;
            return {
                len: tile.lens ? tile.lens[j][k] : 0,              // haplotype length, and the block's (reference)
                refLen: state.index.ends[col] - state.index.starts[col] + 1,
                col, k, y, samples, strands, placeholder,
                base_t: MIN_THICKNESS + ((samples.length - 1) * THICKNESS_PER_SAMPLE),
                is_mixed: pos > 0 && neg > 0, has_neg: neg > 0,
                get x1() { return railStart(this.col); }, get x2() { return railEnd(this.col); },
            };
        });
        state.segsByCol[col] = segs;
        state.longest[col] = Math.max(1, ...segs.map(s => s.len / s.refLen));
        state.kOfCol[col] = kOf;
        // bridges: a sample present here, absent in the previous block, present before that
        const groups = new Map();
        for (let i = 0; i < S; i++) {
            const k = kOf[i];
            if (k < 0) continue;
            const prev = last[i];
            if (prev && prev[0] < col - 1) {
                const key = `${prev[0]}:${prev[1]}:${k}`;
                if (!groups.has(key)) groups.set(key, { src: [prev[0], prev[1]], tgt: k, samples: [] });
                groups.get(key).samples.push(i);
            }
            last[i] = [col, k];
        }
        if (groups.size) state.bridgesByTarget.set(col, [...groups.values()]);
    });
}

export function sampleStrand(seg, i) {
    if (!seg.strands) return '+';
    const j = seg.samples.indexOf(i);
    return j < 0 ? '?' : seg.strands[j];
}

// Transitions from block c-1 to block c (both loaded), grouped like the build did
export function transitionsInto(c) {
    const prev = state.kOfCol[c - 1], cur = state.kOfCol[c];
    if (!prev || !cur) return [];
    const groups = new Map();
    for (let i = 0; i < cur.length; i++) {
        if (prev[i] < 0 || cur[i] < 0) continue;
        const key = prev[i] * 100000 + cur[i];
        if (!groups.has(key)) groups.set(key, { src: prev[i], tgt: cur[i], col: c, samples: [] });
        groups.get(key).samples.push(i);
    }
    return [...groups.values()];
}

// hapIDs and per-genome coordinates of the blocks of tile t
export function loadHashTile(t) {
    if (state.hashTiles.has(t)) return state.hashTiles.get(t);
    const p = fetchJsonGz(`${chromDir()}/h${String(t).padStart(3, '0')}.json.gz`);
    state.hashTiles.set(t, p);
    return p;
}

export async function segmentDetails(seg) {
    const t = tileOf(seg.col);
    const h = await loadHashTile(t);
    const j = seg.col - h.c0;
    const hash = h.hash[j][seg.k];
    let coords = null;
    if (h.coords) {
        coords = h.coords[j][seg.k].map(x => x === 0 ? null
            : { chr: x.length > 2 ? x[2] : state.chrom.name, start: x[0], end: x[1], regions: x.length > 3 ? x[3] : null });
    }
    return { hash, coords };
}

// ---- genes ----

export async function loadGenes(graph) {
    const data = await fetchJsonGz(`data/${graph.gene_file || graph.genes}`);
    const byChrom = new Map();
    const list = data.genes.map(g => ({ name: g[0], chrom: g[1], start: g[2], end: g[3], strand: g[4], source: data.sources[g[5]] }));
    list.forEach(g => {
        if (!byChrom.has(g.chrom)) byChrom.set(g.chrom, []);
        byChrom.get(g.chrom).push(g);
    });
    byChrom.forEach((genes, chrom) => {
        genes.sort((a, b) => a.start - b.start);
        byChrom.set(chrom, { genes, starts: genes.map(g => g.start) });
    });
    state.genes = { sources: data.sources, list, byChrom, graph: graph.id };
    return state.genes;
}

// Block index of a base position (or the next block, if it falls between blocks)
export function columnIndexForPosition(pos) {
    const { starts, ends } = state.index;
    const i = d3.bisectRight(starts, pos) - 1;
    if (i < 0) return 0;
    if (pos <= ends[i]) return i;
    return Math.min(i + 1, starts.length - 1);
}

export function columnContaining(pos) {
    const { starts, ends } = state.index;
    const i = d3.bisectRight(starts, pos) - 1;
    return (i >= 0 && pos <= ends[i]) ? i : -1;
}
