# Ideas for integration in barleygraph

Two ways to connect barleygraph (https://barleymap.eead.csic.es/barleymap/graph/) with the PHG viewer
(https://jsarriaa.github.io/barleygraph_phg_viwer/), and the viewer URL they rely on.

| Idea | barleygraph side | Viewer side | Status |
|------|------------------|-------------|--------|
| 1. "Graph viewer" link per marker | a link next to FASTA, built from the result row | ready (URL parameters below) | to propose |
| 2. Block sequences (FASTA) | a small read-only sequence service on the AGC archives | FASTA buttons in the block panel | viewer placeholder, work in progress |

## 1. "Graph viewer" link per marker

Next to the FASTA link of the "other alignments" column, a link for each marker row that opens the viewer on
the marker: its graph range, the marker and its other alignments marked, and those genomes highlighted.
Everything comes from the row:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?region=<graph>/<chr>/<start>-<end>&highlight=<genomes>&hits=<marker>|<chr>:<start>-<end>;<marker>|<other alignment>;...
```

- `<graph>`: the graph's id in the viewer (e.g. `Pan76`), the same graph barleygraph aligned to
- `<chr>`: the chromosome up to the first `_` (`chr4H_LR890099.1` -> `chr4H`)
- other alignments as barleygraph prints them (`chr4H@HOR_7552:605108352-605110013(-)`)

```python
from urllib.parse import urlencode, quote

def viewer_url(graph, marker, chrom, start, end, other_alignments):
    chrom = chrom.split("_")[0]
    hits = [f"{marker}|{chrom}:{start}-{end}"] + [f"{marker}|{a}" for a in other_alignments]
    genomes = sorted({a.split("@")[1].split(":")[0] for a in other_alignments})
    params = {"region": f"{graph}/{chrom}/{start}-{end}", "highlight": ",".join(genomes), "hits": ";".join(hits)}
    return "https://jsarriaa.github.io/barleygraph_phg_viwer/?" + urlencode(params, quote_via=quote, safe="/,")
```

Example, VRN2 (chr4H_LR890099.1:604188191-604202141 and its 14 other alignments):

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?region=Pan76/chr4H/604188191-604202141&highlight=Akashinriki,B1K-04-12,Chiba,Du_Li_Huang,HOR_13942,HOR_3081,HOR_3365,HOR_7552,HOR_9043,Igri,OUN333&hits=VRN2%7Cchr4H%3A604188191-604202141%3BVRN2%7Cchr4H%40Du_Li_Huang%3A605385363-605387020%28-%29%3BVRN2%7Cchr4H%40HOR_7552%3A605108352-605110013%28-%29%3BVRN2%7Cchr4H%40HOR_7552%3A605096405-605098066%28-%29%3BVRN2%7Cchr4H%40OUN333%3A601579483-601581140%28-%29%3BVRN2%7Cchr4H%40Igri%3A602527414-602529082%28-%29%3BVRN2%7Cchr4H%40HOR_3081%3A604754157-604755825%28-%29%3BVRN2%7Cchr4H%40HOR_9043%3A604163347-604165011%28-%29%3BVRN2%7Cchr4H%40HOR_13942%3A603317222-603318879%28-%29%3BVRN2%7Cchr4H%40Akashinriki%3A604733941-604735598%28-%29%3BVRN2%7Cchr4H%40Akashinriki%3A604670043-604671700%28-%29%3BVRN2%7Cchr4H%40Akashinriki%3A604723167-604724824%28-%29%3BVRN2%7Cchr4H%40HOR_3365%3A604762035-604763699%28-%29%3BVRN2%7Cchr4H%40Chiba%3A605574265-605575922%28-%29%3BVRN2%7Cchr4H%40B1K-04-12%3A606616887-606618551%28-%29
```

Hits on genomes that are not in the graph are listed as not found, so a link never breaks. A link with 14
alignments is about 1 kB.

## 2. Block sequences (FASTA)

In the viewer, clicking a block lists the genomes in it with their own coordinates. Each genome, and the
whole block, has a FASTA button that opens a window with:

- the sequence and a Copy button, when it is up to `preview_max_kb` (10 kb, in `viewer_config.yaml`);
- a notice that the preview is not available, when it is larger;
- in all cases, a Download button that saves the FASTA.

The viewer is a static site (GitHub Pages, 1 GB limit), so it cannot hold the sequences of every genome in
every block. It needs a small read-only service on the barleygraph server, which already has the AGC
archives. **Until it exists, the viewer's FASTA window shows a "work in progress" notice and its Copy and
Download buttons are disabled.**

Proposed service:

```
GET /barleymap/graph/sequence?graph=Pan76&region=chr2H@Igri:457540995-457541997&region=chr2H@Barke:...
```

- returns FASTA as plain text, one record per `region`;
- sends `Access-Control-Allow-Origin: *`, so the viewer page can call it;
- caps the total length per request (e.g. 10 Mb) and the number of regions (e.g. 100);
- runs `agc getctg -p <graph>.agc chr2H@Igri:457540994-457541996`: viewer coordinates (from the PHG
  `.h.bed`/hvcf `Regions`) are 1-based inclusive, AGC ranges are 0-based, so both ends are shifted by 1.

Measured on the 11 GB Pan76 archive: `agc getctg -p` returns a 1 kb block in 0.3 s with 230 MB of RAM
(without `-p`, 4.5 s and 10.8 GB). The MD5 of a returned sequence equals the block's PHG hapID (checked on
Igri chr2H:457540995-457541997, hapID `18aa901bc7c0298d255da989336bd5f4`), so the viewer can check every
sequence it receives.

When the service exists, its URL goes in `viewer_config.yaml` (`sequence_service`) and the viewer uses it.

## Viewer URL reference

The viewer opens a view from its URL query string, so other tools (barleygraph, align2graph reports,
papers) can link directly to a region, a gene or a set of alignment hits.

Base URL: `https://jsarriaa.github.io/barleygraph_phg_viwer/`

All parameters are optional and can be combined. Values must be URL-encoded (`encodeURIComponent`),
in particular `|`, `@`, `(`, `)`, `;` and `,` in `hits`.

| Parameter   | Form | Effect |
|-------------|------|--------|
| `region`    | `<graph>/<chrom>/<start>[-<end>]` | Opens graph `<graph>`, chromosome `<chrom>`, and centres the view on the reference interval (1-based, inclusive). |
| `graph`     | `<graph>` | Opens a graph without a region. Ignored if `region` is given. |
| `gene`      | gene name | Searches the gene in the graph's gene index and opens it. With `region`, only fills the search box. |
| `highlight` | `<genome>,<genome>,...` | Highlights the paths of these genomes. Unknown names are ignored. |
| `hits`      | `<hit>;<hit>;...` | Marks alignment hits on the graph and lists them in the "Load alignment" panel. |

Graph ids and chromosome names are those of `data/manifest.json` (`graphs[].id`, `graphs[].chromosomes[].name`),
for example `Pan76_mmap_pro` / `chr2H`, `Wheat30` / `chr1A`. A graph can also be opened by one of its
`aliases` (`Pan76` opens `Pan76_mmap_pro`), so links made for an earlier build keep working.
If `region` is absent but `gene` or `hits` is given, the
first graph of the manifest is used unless `graph` says otherwise.

Older links with `?graph=Pan76&chrom=chr2H&start=...&end=...` still work.

### Hits

Each hit is one of:

| Form | Meaning |
|------|---------|
| `chr2H:460536769-460539771` | Interval in reference coordinates. |
| `chr2H@Igri:457539996-457542998(+)` | Interval in the coordinates of genome `Igri` (barleymap "other alignments" form). The genome is also highlighted. |
| `<label>\|<either of the above>` | Same, shown with a label (e.g. the query name). |

Chromosome names may carry a suffix after `_` (`chr2H_LR890097.1`); only the part before it is used to pick
the graph chromosome.

The "Load alignment" panel also accepts align2graph TSV rows (`query ref_chr ref_start ref_end ref_strand
genome chr start end strand ...`): each row becomes a reference-coordinate hit labelled with the query, and
the matched genome is highlighted. Its "Copy link" button produces the `hits` form above.

### Examples

HvCEN (Table S3): the HvCEN graph range on chr2H, with MorexV3 and Igri highlighted, the MorexV3 fragment
in reference coordinates and the Igri fragment in Igri's own coordinates:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?region=Pan76_mmap_pro/chr2H/460537768-460538770&highlight=MorexV3,Igri&hits=MorexV3%7Cchr2H%3A460536769-460539771%3BIgri%7Cchr2H%40Igri%3A457539996-457542998(%2B)
```

A gene:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?graph=Pan76_mmap_pro&gene=HORVU.MOREX.r3.2HG0166090
```

A hit in genome coordinates:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?graph=Wheat30&hits=chr1A%4054EP1%3A23729-24539(%2B)
```

The viewer keeps the URL in step with what is shown (`region`, `highlight`, `hits`), so the address bar can
always be copied to share the current view.
