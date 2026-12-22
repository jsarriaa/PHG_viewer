// Gene annotation: search, external links and colours, from the annotation sources in data/manifest.json.
import { state } from './data.js';

const PALETTE = { primary: 'var(--primary-color)', secondary: 'var(--secondary-color)' };
const EXTRA = ['#8e44ad', '#2980b9', '#d35400', '#16a085'];

export function sourceInfo(source) {
    return (state.manifest.annotations || {})[source] || { label: source };
}

export function sourceColor(source) {
    const info = sourceInfo(source);
    if (info.color && PALETTE[info.color]) return PALETTE[info.color];
    if (info.color) return info.color;
    const i = (state.genes ? state.genes.sources.indexOf(source) : 0);
    return EXTRA[Math.max(0, i) % EXTRA.length];
}

function rewriteId(id, link) {
    if (!link.id_regex) return id;
    try {
        const re = new RegExp(link.id_regex);
        if (re.test(id)) return id.replace(re, (link.id_replace || '$&').replace(/\\(\d)/g, '$$$1'));
    } catch (e) { console.warn('bad id_regex', link.id_regex, e); }
    return id;
}

// External pages of a gene, from its source's link templates (id_regex/id_replace use Python syntax, \1 -> $1)
export function geneLinks(gene) {
    return (sourceInfo(gene.source).links || []).filter(l => l.url).map(l => ({ ...l, id: rewriteId(gene.name, l) }));
}

async function resolveId(link) {
    const r = link.resolve;
    const response = await fetch(r.url.replace('{id}', encodeURIComponent(link.id)));
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    const data = await response.json();
    const rec = Array.isArray(data) ? data[0] : data;
    if (!rec || !rec[r.field || 'id']) throw new Error('not found');
    let id = String(rec[r.field || 'id']);
    if (r.strip) id = id.replace(new RegExp(r.strip), '');
    return id;
}

async function verifyId(link, id) {
    const response = await fetch(link.check_url.replace('{id}', encodeURIComponent(id)));
    if (!response.ok) throw new Error(`not found (HTTP ${response.status})`);
}

// Opens link n of a gene (0 = click, 1 = shift+click). Links with a resolve step look the id up first, links
// with verify: true check it exists; if that fails the next link is tried. Rejects with a readable message
// when no link has the gene.
export async function openGeneLink(gene, n = 0) {
    const links = geneLinks(gene);
    if (!links.length) return;
    n = Math.min(n, links.length - 1);
    const win = window.open('about:blank', '_blank');   // opened now: browsers block windows opened after an await
    const tried = [];
    for (let i = n; i < links.length; i++) {
        const link = links[i];
        try {
            const id = link.resolve ? await resolveId(link) : link.id;
            if (link.verify && link.check_url) await verifyId(link, id);
            const url = link.url.replace('{id}', encodeURIComponent(id));
            if (win) win.location = url; else window.open(url, '_blank');
            return;
        } catch (e) {
            tried.push(link.label);
            console.warn(`${link.label}: ${gene.name}: ${e.message}`);
        }
    }
    if (win) win.close();
    const note = sourceInfo(gene.source).missing_note;
    throw new Error(`No external page for ${gene.name} (tried ${tried.join(', ')})${note ? `: ${note}` : ''}`);
}

// Ranked search: exact name, then prefix, then substring (case-insensitive), up to `limit` hits
export function searchGenes(query, limit = 30) {
    if (!state.genes) return [];
    const q = query.trim().toLowerCase();
    if (!q) return [];
    const exact = [], prefix = [], sub = [];
    for (const g of state.genes.list) {
        const n = g.name.toLowerCase();
        if (n === q) exact.push(g);
        else if (n.startsWith(q)) { if (prefix.length < limit) prefix.push(g); }
        else if (sub.length < limit && n.includes(q)) sub.push(g);
    }
    return [...exact, ...prefix, ...sub].slice(0, limit);
}

// Genes of a chromosome overlapping [start, end]
export function genesInRange(chrom, start, end) {
    if (!state.genes) return [];
    const entry = state.genes.byChrom.get(chrom);
    if (!entry) return [];
    // genes are sorted by start; look back a little for long genes starting before the window
    const lo = Math.max(0, d3.bisectLeft(entry.starts, start) - 50);
    const hi = d3.bisectRight(entry.starts, end);
    return entry.genes.slice(lo, hi).filter(g => g.end >= start);
}
