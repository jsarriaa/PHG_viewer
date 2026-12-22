// Runs the layout of the previous viewer (index.html v2.3, computeChromosomeLayout) on an old
// viewer JSON and prints "col<TAB>hash<TAB>y" for every segment. Used by tests/check_layout_parity.py.
// Usage: node tests/layout_parity.js old_chrom.json.gz > js_layout.tsv
const fs = require('fs'), zlib = require('zlib');
const data = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[2])).toString());
const group = (arr, key) => { const m = new Map(); for (const x of arr) { const k = key(x); if (!m.has(k)) m.set(k, []); m.get(k).push(x); } return m; };
const nodeMap = new Map();
const cols = group(data.segments, d => d.col);
const incomingMap = group(data.transitions, d => d.target);
const minThickness = 6, pipeGap = 15;
data.segments.forEach(d => { d.base_t = minThickness + ((d.samples.length - 1) * 2.666); nodeMap.set(d.id, d); });
let prevBackboneY = 0;
data.columns.forEach((colInfo, visualIndex) => {
  let segsInCol = cols.get(colInfo.col) || [];
  if (segsInCol.length === 0) return;
  if (visualIndex === 0) {
    segsInCol.sort((a, b) => b.samples.length - a.samples.length);
    let currentY = 0;
    segsInCol.forEach(n => { n.y = currentY + n.base_t / 2; currentY += n.base_t + pipeGap; });
    const shift = currentY / 2;
    segsInCol.forEach(n => n.y -= shift);
    prevBackboneY = segsInCol.length > 0 ? segsInCol[0].y : 0;
  } else {
    segsInCol.forEach(n => {
      const incoming = incomingMap.get(n.id) || [];
      if (incoming.length > 0) {
        let bestTrans = incoming[0];
        for (let j = 1; j < incoming.length; j++) if (incoming[j].samples.length > bestTrans.samples.length) bestTrans = incoming[j];
        const sourceNode = nodeMap.get(bestTrans.source);
        n.idealY = (sourceNode && sourceNode.y !== undefined) ? sourceNode.y : prevBackboneY;
      } else n.idealY = prevBackboneY;
    });
    segsInCol.sort((a, b) => a.idealY - b.idealY);
    let currentY = 0;
    segsInCol.forEach(n => { n.y = currentY + n.base_t / 2; currentY += n.base_t + pipeGap; });
    let heaviestNode = segsInCol[0];
    segsInCol.forEach(n => { if (n.samples.length > heaviestNode.samples.length) heaviestNode = n; });
    let targetY = prevBackboneY;
    const incoming = incomingMap.get(heaviestNode.id) || [];
    if (incoming.length > 0) {
      let bestTrans = incoming[0];
      for (let j = 1; j < incoming.length; j++) if (incoming[j].samples.length > bestTrans.samples.length) bestTrans = incoming[j];
      const sourceNode = nodeMap.get(bestTrans.source);
      if (sourceNode && sourceNode.y !== undefined) targetY = sourceNode.y;
    }
    const shift = heaviestNode.y - targetY;
    segsInCol.forEach(n => n.y -= shift);
    prevBackboneY = heaviestNode.y;
  }
});
const out = [];
data.segments.forEach(d => out.push(`${d.col}\t${d.hash.replace(/[<>]/g, '')}\t${d.y}`));
process.stdout.write(out.join('\n') + '\n');
