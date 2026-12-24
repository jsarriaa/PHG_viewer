// Horizontal position of the blocks. A block is its pipes (rail) plus half of the transition at each side.
//   equal size    all the blocks have the same width
//   real length   wider for longer reference ranges. They go from 500 bp to several Mb, so the scale is logarithmic:
//                 each time a range is 10 times longer its rail is WIDTH_PER_10X wider
export const TRANSITION = 100;
const EQUAL_RAIL = 200;
const MIN_RAIL = 120, MIN_BP = 500, WIDTH_PER_10X = 156;      // a 2.6 Mb range: 800 px

let edges = new Float64Array(1);          // left edge of every block, plus the right edge of the last one

export function setColumns(starts, ends, real) {
    edges = new Float64Array(starts.length + 1);
    for (let c = 0; c < starts.length; c++) {
        const bp = ends[c] - starts[c] + 1;
        edges[c + 1] = edges[c] + TRANSITION + (real ? MIN_RAIL + WIDTH_PER_10X * Math.log10(Math.max(MIN_BP, bp) / MIN_BP) : EQUAL_RAIL);
    }
}

export const colLeft = c => edges[c];
export const colRight = c => edges[c + 1];
export const colCenter = c => (edges[c] + edges[c + 1]) / 2;
export const railStart = c => edges[c] + TRANSITION / 2;
export const railEnd = c => edges[c + 1] - TRANSITION / 2;

// Block at a horizontal position (the first or last one outside the chromosome)
export function columnAt(x) {
    return Math.max(0, Math.min(edges.length - 2, d3.bisectRight(edges, x) - 1));
}
