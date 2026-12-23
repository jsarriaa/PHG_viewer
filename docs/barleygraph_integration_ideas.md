# Ideas for integration in barleygraph

How to connect barleygraph (https://barleymap.eead.csic.es/barleymap/graph/) with the PHG viewer
(https://jsarriaa.github.io/barleygraph_phg_viwer/), and the viewer URL it relies on.

| Idea | barleygraph side | Viewer side | Status |
|------|------------------|-------------|--------|
| 1. "Graph viewer" link per marker | a GRAPH_VIEWER link next to FASTA, built from the result row as printed | ready (barleygraph graph names, `chr`, other alignments accepted as they are) | to propose |
| 2. Block sequences (FASTA) | nothing | done: sequences come from NCBI/ENA | solved without barleygraph |

## 1. "Graph viewer" link per marker

Next to the FASTA link of the "other alignments" column, a GRAPH_VIEWER link for each marker row that opens
the viewer on the marker: its position, its other alignments marked and those genomes highlighted. The link
is built only from values barleygraph already has for each row, exactly as it prints them:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?<graph_name>/<chr>/<start>-<end>&hits=<other alignment>;<other alignment>;...
```

| Part | barleygraph value | Example |
|------|-------------------|---------|
| `<graph_name>` | the graph of the results table ("Graph: ..." in the title, the `name` column of `graphs.conf`) | `Pan20_mmap_pro` |
| `<chr>/<start>-<end>` | the row's `chr`, `start` and `end` | `chr4H/604188191-604202141` (`chr4H_LR890099.1` works too) |
| `hits` | each line of the row's "other alignments" column (the add_ranges output), `;`-separated; the FASTA path is ignored | `chr4H@Igri:602527414-602529082(-);...` |
| `marker` (optional) | the row's `Marker`, to label the hits | `&marker=VRN2` |

The genomes of the hits are highlighted, so they are not repeated in the link.

```python
from urllib.parse import quote

def viewer_url(graph_name, chrom, start, end, other_alignments="", marker=""):
    """PHG viewer link for one barleygraph result row."""
    hits = [h.strip() for h in str(other_alignments or "").split(";") if "@" in h and "/" not in h]
    url = f"https://jsarriaa.github.io/barleygraph_phg_viwer/?{quote(str(graph_name))}/{quote(str(chrom))}/{start}-{end}"
    if hits:
        url += "&hits=" + quote(";".join(hits), safe=",:@;()-_.")
    if marker:
        url += "&marker=" + quote(str(marker), safe="-_.")
    return url
```

In barleymap_web this fits where the FASTA link is written (`HtmlWriterMaps.__format_other_alignments_html`,
which already splits the "other alignments" string on `;`): one more `<a href="...">GRAPH_VIEWER</a>` next to
`FASTA`, with the table's graph name and the row's `chr`, `start` and `end`.

Example, VRN2 on Pan20_mmap_pro (14 other alignments):

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?Pan20_mmap_pro/chr4H/604175958-604219314&hits=chr4H@Du_Li_Huang:605385363-605387020(-);chr4H@HOR_7552:605108352-605110013(-);chr4H@HOR_7552:605096405-605098066(-);chr4H@OUN333:601579483-601581140(-);chr4H@Igri:602527414-602529082(-);chr4H@HOR_3081:604754157-604755825(-);chr4H@HOR_9043:604163347-604165011(-);chr4H@HOR_13942:603317222-603318879(-);chr4H@Akashinriki:604733941-604735598(-);chr4H@Akashinriki:604670043-604671700(-);chr4H@Akashinriki:604723167-604724824(-);chr4H@HOR_3365:604762035-604763699(-);chr4H@Chiba:605574265-605575922(-);chr4H@B1K-04-12:606616887-606618551(-)
```

- Graph names: the viewer uses the barleygraph graph names (`barleygraph:` in `viewer_config.yaml`, shown as
  "barleygraph graph" in About). `make barleygraph` reads the graph list of the barleygraph form and reports
  which ones the viewer has. A graph the viewer does not have yet opens with the message "Graph ... is not in
  this viewer yet".
- Genomes with another name in the graph are recognised (`genome_synonyms` in `viewer_config.yaml`:
  `Du_Li_Huang` in Pan20 is `ZDM01467` in Pan76).
- Hits on genomes that are not in the graph are listed as not found, so a link never breaks. The VRN2 link
  is about 1 kB.
- `make barleygraph-url G=Pan20_mmap_pro C=chr4H S=604175958 E=604219314 O="..."` prints the link for any
  row, for testing. The viewer writes its own address bar and "Copy link" in this same form.

## 2. Block sequences (FASTA): solved without barleygraph

The first idea was a sequence service on the barleygraph server, reading the AGC archives. It is not needed:
the barley graphs were built from public assemblies, so the viewer asks NCBI (or ENA, if NCBI fails) for the
piece of chromosome of each block. Nothing has to be installed or changed in barleygraph.

- `assemblies` in `viewer_config.yaml` has the exact assembly (accession with version) of each genome.
- Every sequence is checked before it is shown: the hapID of a block is the MD5 of its sequence.
- NCBI allows 3 requests per second and IP address. A whole block is one request, because all its genomes have
  the same sequence. ENA has the same accessions but gets slower along the chromosome (0.4 s at the start,
  8.5 s at 457 Mb), so it is only the backup.
- Graphs without public assemblies (Wheat30) have no FASTA buttons.

## Viewer URL reference

The viewer opens a view from its URL query string, so other tools (barleygraph, align2graph reports,
papers) can link directly to a region, a gene or a set of alignment hits.

Base URL: `https://jsarriaa.github.io/barleygraph_phg_viwer/`

The link of a view is

```
?<graph>/<chr>/<start>-<end>&hits=<hit>;<hit>;...&marker=<label>&highlight=<genomes>&gene=<name>
```

The first part (graph, chromosome, 1-based inclusive reference interval) and every parameter are optional.
The viewer writes its own address bar and "Copy link" in this form, with nothing repeated: the genomes of the
hits are highlighted without being listed in `highlight`, and a label shared by all hits goes once in
`marker`. Values must be URL-encoded; `/ , : @ ; ( )` may stay as they are, but `+` must be written `%2B`
(a bare `+` reads as a space) and `|` as `%7C`.

| Part        | Form | Effect |
|-------------|------|--------|
| (first)     | `<graph>/<chr>/<start>[-<end>]` | Opens graph `<graph>`, chromosome `<chr>` (`chr4H_LR890099.1` opens `chr4H`), centred on the interval. |
| `hits`      | `<hit>;<hit>;...` | Marks alignment hits on the graph, highlights their genomes and lists them in the "Load alignment" panel. |
| `marker`    | label | Labels the hits (e.g. the barleygraph marker). |
| `highlight` | `<genome>,<genome>,...` | Highlights more genomes. Unknown names are ignored. |
| `gene`      | gene name | Searches the gene in the graph's gene index and opens it. With a region, only fills the search box. |
| `graph`     | `<graph>` | Opens a graph without a region (e.g. with `gene`). |

Also accepted, for links made in other ways: `region=<graph>/<chr>/<start>-<end>`, and
`graph=...&chr=...&start=...&end=...` (`chrom` for `chr`).

Graph names are those of barleygraph (`Pan20_mmap_pro`, `Pan20_gmap_geno`, `Pan76_mmap_pro`) and `Wheat30`;
chromosome names those of `data/manifest.json`. A bare `Pan20` or `Pan76` is not accepted: it does not say
which aligner. A graph the viewer does not have is reported, not replaced by another one. If no graph is
given but `gene` or `hits` is, the first graph of the menu is used.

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

HvCEN (Table S3): the HvCEN graph range on chr2H, the MorexV3 fragment in reference coordinates and the Igri
fragment in Igri's own coordinates, with MorexV3 also highlighted:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?Pan76_mmap_pro/chr2H/460537768-460538770&hits=chr2H:460536769-460539771;chr2H@Igri:457539996-457542998(%2B)&highlight=MorexV3
```

A gene:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?graph=Pan76_mmap_pro&gene=HORVU.MOREX.r3.2HG0166090
```

A hit in genome coordinates:

```
https://jsarriaa.github.io/barleygraph_phg_viwer/?graph=Wheat30&hits=chr1A@54EP1:23729-24539(%2B)
```

The viewer keeps the URL in step with what is shown (`region`, `highlight`, `hits`), so the address bar can
always be copied to share the current view.
