# Ideas for integration in barleygraph

Two ways to connect barleygraph (https://barleymap.eead.csic.es/barleymap/graph/) with the PHG viewer
(https://jsarriaa.github.io/barleygraph_phg_viwer/), and the viewer URL they rely on.

| Idea | barleygraph side | Viewer side | Status |
|------|------------------|-------------|--------|
| 1. "Graph viewer" link per marker | a GRAPH_VIEWER link next to FASTA, built from the result row as printed | ready (barleygraph graph names, `chr`, other alignments accepted as they are) | to propose |
| 2. Block sequences (FASTA) | a small read-only sequence service on the AGC archives | FASTA window ready (spinner, preview, download); waits for the service | work in progress |

## 1. "Graph viewer" link per marker

Next to the FASTA link of the "other alignments" column, a GRAPH_VIEWER link for each marker row that opens
the viewer on the marker: its position, the marker and its other alignments marked, and those genomes
highlighted. The link is built only from values barleygraph already has for each row, exactly as it prints
them, with no conversion:

| URL parameter | barleygraph value | Example |
|---------------|-------------------|---------|
| `graph`  | the graph of the results table ("Graph: ..." in the title, the `name` column of `graphs.conf`) | `Pan20_mmap_pro` |
| `chr`    | the row's `chr` | `chr4H_LR890099.1` |
| `start`, `end` | the row's `start` and `end` | `604188191`, `604202141` |
| `marker` | the row's `Marker` (optional, labels the hits) | `VRN2` |
| `hits`   | the row's "other alignments" string, `;`-separated (its FASTA path is ignored) | `chr4H@Igri:602527414-602529082(-);...` |

```python
from urllib.parse import quote

def viewer_url(graph_name, chrom, start, end, other_alignments="", marker=""):
    """PHG viewer link for one barleygraph result row."""
    hits = [h.strip() for h in str(other_alignments or "").split(";") if "@" in h and "/" not in h]
    params = [("graph", graph_name), ("chr", chrom), ("start", start), ("end", end)]
    if marker:
        params.append(("marker", marker))
    if hits:
        params.append(("hits", ";".join(hits)))
    return ("https://jsarriaa.github.io/barleygraph_phg_viwer/?" +
            "&".join(f"{k}={quote(str(v), safe='/,:@;()-_.')}" for k, v in params))
```

In barleymap_web this fits where the FASTA link is written (`HtmlWriterMaps.__format_other_alignments_html`,
which already splits the "other alignments" string on `;`): one more `<a href="...">GRAPH_VIEWER</a>` next to
`FASTA`, with the table's graph name and the row's `chr`, `start`, `end` and `Marker`.

Example, VRN2 on Pan20_mmap_pro (the row of the barleygraph results, 15 other alignments):

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?graph=Pan20_mmap_pro&chr=chr4H_LR890099.1&start=604188191&end=604202141&marker=VRN2&hits=chr4H@Igri:602527414-602529082(-);chr4H@Du_Li_Huang:605385363-605387020(-);chr4H@HOR_9043:604163347-604165011(-);chr4H@HOR_3365:604762035-604763699(-);chr4H@HOR_13942:603317222-603318879(-);chr4H@B1K-04-12:606616887-606618551(-);chr4H@HOR_10350:608218048-608219712(-);chr4H@HOR_7552:605108352-605110013(-);chr4H@HOR_7552:605096405-605098066(-);chr4H@OUN333:601579483-601581140(-);chr4H@Chiba:605574265-605575922(-);chr4H@Akashinriki:604733941-604735598(-);chr4H@Akashinriki:604670043-604671700(-);chr4H@Akashinriki:604723167-604724824(-);chr4H@HOR_3081:604754157-604755825(-)
```

- Graph codes: the viewer accepts the barleygraph graph names as they are (`barleygraph:` in
  `viewer_config.yaml`, shown as "barleygraph graph" in About). `make barleygraph` reads the graph list of the
  barleygraph form and reports which ones the viewer has. A graph the viewer does not have yet opens with the
  message "Graph ... is not in this viewer yet".
- Chromosome: `chr4H_LR890099.1` opens `chr4H` (the part before the first `_`).
- Hits on genomes that are not in the graph are listed as not found, so a link never breaks. The VRN2 link
  is about 1 kB.
- `make barleygraph-url G=Pan20_mmap_pro C=chr4H_LR890099.1 S=604188191 E=604202141 O="..." M=VRN2` prints
  the link for any row, for testing.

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
GET /barleymap/graph/sequence?graph=Pan76_mmap_pro&region=chr2H@Igri:457540995-457541997&region=chr2H@Barke:...
```

- returns FASTA as plain text, one record per `region`; with `&download=1` it adds
  `Content-Disposition: attachment; filename="<graph>_<region>.fasta"`, so the Download button is a plain
  link and the browser saves the file without the page holding it;
- sends `Access-Control-Allow-Origin: *`, so the viewer page can call it;
- caps the total length per request (e.g. 10 Mb) and the number of regions (e.g. 100);
- runs `agc getctg -p <graph>.agc chr2H@Igri:457540994-457541996`: viewer coordinates (from the PHG
  `.h.bed`/hvcf `Regions`) are 1-based inclusive, AGC ranges are 0-based, so both ends are shifted by 1.

Measured on the 11 GB Pan76 archive: `agc getctg -p` returns a 1 kb block in 0.3 s with 230 MB of RAM
(without `-p`, 4.5 s and 10.8 GB). The MD5 of a returned sequence equals the block's PHG hapID (checked on
Igri chr2H:457540995-457541997, hapID `18aa901bc7c0298d255da989336bd5f4`), so the viewer can check every
sequence it receives.

When the service exists, its URL goes in `viewer_config.yaml` (`sequence_service`, then `make manifest`) and
the viewer uses it. The viewer side is ready (tested against a mock service):

- the preview is fetched only when the window is opened and the sequence is within `preview_max_kb`; a
  spinner ("Loading the sequence from barleygraph…") shows meanwhile, and Copy is enabled when it arrives;
- closing the window, or opening another one, cancels the request; no answer in 10 s shows an error;
- nothing is fetched while browsing, and only the last 20 previews are kept (about 200 kB at most), so
  browser memory stays small however long one browses;
- Download links to the service with `download=1` for any size (up to the service's cap).

## Viewer URL reference

The viewer opens a view from its URL query string, so other tools (barleygraph, align2graph reports,
papers) can link directly to a region, a gene or a set of alignment hits.

Base URL: `https://jsarriaa.github.io/barleygraph_phg_viwer/`

All parameters are optional and can be combined. Values must be URL-encoded; `/ , : @ ; ( )` may stay as they are, but `+` must be written `%2B`
(a bare `+` reads as a space) and `|` as `%7C`.

| Parameter   | Form | Effect |
|-------------|------|--------|
| `region`    | `<graph>/<chrom>/<start>[-<end>]` | Opens graph `<graph>`, chromosome `<chrom>`, and centres the view on the reference interval (1-based, inclusive). |
| (bare)      | `?<graph>/<chrom>/<start>-<end>&hits=...` | Same as `region`, written without `region=`. |
| `graph`     | `<graph>` | Opens a graph. Ignored if `region` is given. |
| `chr`, `start`, `end` | barleygraph row values | With `graph`: opens the chromosome (`chr4H_LR890099.1` -> `chr4H`) at that interval. `chrom` is accepted too. |
| `marker`    | marker name | Labels the `hits` and adds the `chr:start-end` position as a hit (barleygraph links). |
| `gene`      | gene name | Searches the gene in the graph's gene index and opens it. With `region`, only fills the search box. |
| `highlight` | `<genome>,<genome>,...` | Highlights the paths of these genomes. Unknown names are ignored. |
| `hits`      | `<hit>;<hit>;...` | Marks alignment hits on the graph and lists them in the "Load alignment" panel. |

Graph ids and chromosome names are those of `data/manifest.json` (`graphs[].id`, `graphs[].chromosomes[].name`),
for example `Pan20_mmap_pro` / `chr2H`, `Wheat30` / `chr1A`. A graph can also be opened by its barleygraph
name (`graphs[].barleygraph`); for the barley graphs both are the same (`Pan20_mmap_pro`, `Pan20_gmap_geno`,
`Pan76_mmap_pro`). A bare `Pan20` or `Pan76` is not accepted: it does not say which aligner.
If `region` is absent but `gene` or `hits` is given, the first graph of the manifest is used unless `graph`
says otherwise.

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
