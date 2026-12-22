# Viewer URL specification

The viewer opens a view from its URL query string, so other tools (barleymap, align2graph reports,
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

## Hits

Each hit is one of:

| Form | Meaning |
|------|---------|
| `chr2H:460536769-460539771` | Interval in reference coordinates. |
| `chr2H@Igri:457539996-457542998(+)` | Interval in the coordinates of genome `Igri` (barleymap "other alignments" form). The genome is also highlighted. Needs per-genome coordinates in the build (`has_coords` in the chromosome index); otherwise the hit is listed as not placeable. |
| `<label>\|<either of the above>` | Same, shown with a label (e.g. the query name). |

Chromosome names may carry a suffix after `_` (`chr2H_LR890097.1`); only the part before it is used to pick
the graph chromosome.

The "Load alignment" panel also accepts align2graph TSV rows (`query ref_chr ref_start ref_end ref_strand
genome chr start end strand ...`): each row becomes a reference-coordinate hit labelled with the query, and
the matched genome is highlighted. Its "Copy link" button produces the `hits` form above.

## Examples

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

## Building a link (barleymap / align2graph)

For an align2graph result row, link the graph range in reference coordinates and highlight the genome
it matched:

```python
from urllib.parse import urlencode, quote

def viewer_url(graph, ref_chr, ref_start, ref_end, genome=None, label=None):
    chrom = ref_chr.split("_")[0]
    hit = f"{label}|{chrom}:{ref_start}-{ref_end}" if label else f"{chrom}:{ref_start}-{ref_end}"
    params = {"region": f"{graph}/{chrom}/{ref_start}-{ref_end}", "hits": hit}
    if genome:
        params["highlight"] = genome
    return "https://jsarriaa.github.io/barleygraph_phg_viwer/?" + urlencode(params, quote_via=quote, safe="/")
```

The viewer keeps the URL in step with what is shown (`region`, `highlight`, `hits`), so the address bar can
always be copied to share the current view.
