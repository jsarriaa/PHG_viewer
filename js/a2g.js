// align2graph / barleymap integration: parses results into hits and places them on graph blocks.
// Accepted input (one per line, or ';'-separated):
//   align2graph TSV rows: query ref_chr ref_start ref_end ref_strand genome chr start end strand ident cover multmaps graph_ranges
//   genome coordinates as in barleymap "other alignments" / graph_ranges: chr4H@HOR_2830:602386783-602388450(-)
//   reference regions: chr2H:460536769-460539771
//   any of the last two may carry a label: "VRN2|chr4H@HOR_2830:602386783-602388450(-)"
import { state, loadTile, loadHashTile } from './data.js';

const GENOME_RE = /^(?:(.+?)\|)?([^@\s|]+)@([^:\s]+):(\d+)-(\d+)(?:\(([+\-.])\))?$/;
const REGION_RE = /^(?:(.+?)\|)?([^@:\s|]+):([\d,]+)-([\d,]+)$/;

const graphChrom = chr => chr.split('_')[0];
const num = s => parseInt(String(s).replace(/,/g, ''), 10);

// -> { hits: [{label, genome|null, chrom, start, end, strand, graphChrom}], highlight: [genome], errors: [line] }
export function parseAlignments(text) {
    const hits = [], highlight = [], errors = [];
    const items = text.split(/\n/).flatMap(line => {
        line = line.trim();
        if (!line || line.startsWith('#')) return [];
        if (line.includes('\t') || line.split(/\s+/).length >= 10) return [line];   // TSV row
        // barleygraph "other alignments" may carry its FASTA file path: not a location, skipped
        return line.split(';').map(s => s.trim()).filter(s => s && s !== '-' && !/\/|^https?:/.test(s.replace(/^[^|]*\|/, '')));
    });
    for (const item of items) {
        const cols = item.split(/\s+/);
        if (cols.length >= 10 && /^\d+$/.test(cols[2]) && /^\d+$/.test(cols[3])) {
            // align2graph row: the graph range in reference coordinates, the first genome matched
            const [query, refChr, refStart, refEnd, refStrand, genome, chr, start, end, strand] = cols;
            hits.push({ label: query, genome: null, chrom: refChr, start: num(refStart), end: num(refEnd),
                        strand: refStrand, graphChrom: graphChrom(refChr),
                        detail: `${genome} ${chr}:${start}-${end}(${strand})` });
            if (genome && !highlight.includes(genome)) highlight.push(genome);
            continue;
        }
        let m = item.match(GENOME_RE);
        if (m) {
            hits.push({ label: m[1] || `${m[3]}`, genome: m[3], chrom: m[2], start: num(m[4]), end: num(m[5]),
                        strand: m[6] || '.', graphChrom: graphChrom(m[2]) });
            if (!highlight.includes(m[3])) highlight.push(m[3]);
            continue;
        }
        m = item.match(REGION_RE);
        if (m) {
            hits.push({ label: m[1] || 'region', genome: null, chrom: m[2], start: num(m[3]), end: num(m[4]),
                        strand: '.', graphChrom: graphChrom(m[2]) });
            continue;
        }
        errors.push(item);
    }
    return { hits, highlight, errors };
}

// Compact form of hits for the URL (hits=...)
export function hitsToParam(hits) {
    return hits.map(h => {
        const loc = h.genome ? `${h.chrom}@${h.genome}:${h.start}-${h.end}(${h.strand || '.'})` : `${h.chrom}:${h.start}-${h.end}`;
        return (h.label && h.label !== h.genome && h.label !== 'region') ? `${h.label}|${loc}` : loc;
    }).join(';');
}

function sampleIndex(genome) {
    const samples = state.graph.samples;
    let i = samples.indexOf(genome);
    if (i < 0) i = samples.findIndex(s => s.toLowerCase() === genome.toLowerCase());
    return i;
}

// Finds the blocks of the current chromosome a hit falls on: sets hit.cols = [lo, hi] or hit.problem
export async function resolveHit(hit) {
    const { starts, ends } = state.index;
    const isRef = !hit.genome || hit.genome === state.graph.reference;
    if (isRef) {
        let lo = d3.bisectRight(starts, hit.start) - 1;
        if (lo < 0 || hit.start > ends[lo]) lo = Math.min(starts.length - 1, lo + 1);
        let hi = d3.bisectRight(starts, hit.end) - 1;
        if (hi < 0) { hit.problem = 'outside the chromosome'; return hit; }
        hit.cols = [Math.max(0, lo), Math.max(lo, hi)];
        return hit;
    }
    const si = sampleIndex(hit.genome);
    if (si < 0) { hit.problem = `genome ${hit.genome} is not in ${state.graph.id}`; hit.problemKind = 'genome'; return hit; }
    hit.sample = si;
    if (!state.index.has_coords) {
        hit.problem = `cannot be placed on ${state.graph.id}`;
        hit.problemKind = 'coords';
        return hit;
    }
    // tiles whose coordinate span for this genome overlaps the hit
    const cand = state.index.tiles.map((t, n) => [t, n]).filter(([t]) => {
        const g = t.gspan && t.gspan[si];
        return g && g[0] <= hit.end && g[1] >= hit.start;
    });
    let lo = Infinity, hi = -Infinity;
    for (const [, n] of cand) {
        await loadTile(n);
        const h = await loadHashTile(n);
        h.coords.forEach((colCoords, j) => {
            const col = h.c0 + j;
            const k = state.kOfCol[col] ? state.kOfCol[col][si] : -1;
            if (k < 0) return;
            const seg = state.segsByCol[col][k];
            const x = colCoords[k][seg.samples.indexOf(si)];
            if (!x || x === 0) return;
            const chr = x.length > 2 ? x[2] : state.chrom.name;
            if (graphChrom(chr) !== graphChrom(hit.chrom)) return;
            if (x[0] <= hit.end && x[1] >= hit.start) { lo = Math.min(lo, col); hi = Math.max(hi, col); }
        });
    }
    if (lo === Infinity) hit.problem = `${hit.genome} ${hit.chrom}:${hit.start}-${hit.end} not found in ${state.chrom.name} blocks`;
    else hit.cols = [lo, hi];
    return hit;
}
