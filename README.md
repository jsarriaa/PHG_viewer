# PHG_viewer

Static browser viewer for PHGv2 pangenome graphs: haplotype blocks along the reference, the genomes that
share each haplotype, genes, and alignment hits from align2graph / barleymap.

> Website: https://jsarriaa.github.io/PHG_viewer/

## Graphs

| Graph | Genomes | Reference genome | Chromosomes | Gene sources | Publication |
|-------|---------|------------------|-------------|--------------|-------------|
| Pan76_mmap_pro (Barley, mmap_proali) | 76 | MorexV3 | chr1H-chr7H | MorexV3 PGSB HC+LC, PanBaRT20 | [bioRxiv 2026](https://doi.org/10.64898/2026.08.06.741139) |
| Pan20_mmap_pro (Barley, mmap_proali) | 20 | MorexV3 | chr1H-chr7H | MorexV3 PGSB HC+LC, PanBaRT20 | [bioRxiv 2026](https://doi.org/10.64898/2026.08.06.741139) |
| Pan20_gmap_geno (Barley, gmap_genoali) | 20 | MorexV3 | chr1H-chr7H | MorexV3 PGSB HC+LC, PanBaRT20 | [bioRxiv 2026](https://doi.org/10.64898/2026.08.06.741139) |
| Wheat30 (Tetraploid wheat) | 30 | IW143 | chr1A-chr7A, chr1B-chr7B | IW143 projected genes | Unpublished |

The barley graphs share the same reference ranges (MorexV3 high-confidence genes on chr1H-7H, 64,286 ranges),
so switching between them in the viewer keeps the region. Graph ids are the graph names of barleygraph
(`Pan20_mmap_pro`, `Pan20_gmap_geno`, ...), so a barleygraph result opens the same graph in the viewer.

### Data sources

| Graph | Assemblies (FASTA) | Reference annotation (GFF) |
|-------|--------------------|----------------------------|
| Pan20 | [barleygraph `PHG_Pan20_database.config`](https://github.com/eead-csic-compbio/barleygraph/blob/main/graphs/PHG_Pan20_database.config) | MorexV3 GFF, in the same [config](https://github.com/eead-csic-compbio/barleygraph/blob/main/graphs/PHG_Pan20_database.config) |
| Pan76 | supplementary tables of the [article](https://doi.org/10.64898/2026.08.06.741139) | MorexV3 GFF, supplementary tables of the [article](https://doi.org/10.64898/2026.08.06.741139) |
| Wheat30 | Unpublished | IW143 projected annotation (unpublished) |

The exact assembly of each barley genome (ENA/NCBI accession) is in `assemblies` in `viewer_config.yaml`. Pan20 and
Pan76 use the same assemblies except for HOR_10350 (2020 version in Pan20). Some genomes have another name in each
graph: B1K-04-12 / FT11, Chiba / ZDM02064, Du_Li_Huang / ZDM01467, GoldenPromise / Golden_Promise, Planet / RGT_Planet
(`genome_synonyms`; links and hits work with either).

The **About** button in the viewer shows the publication, the data sources and how each graph was built
(aligner, ranges, date).

## Using the viewer

- Choose a graph and a chromosome; drag to pan, scroll to zoom.
- **Find Gene**: exact name, prefix or part of a name; several matches are listed to pick from.
- **Gene labels**: the arrow is the gene's own strand. Click opens the gene's first external page, Shift+click
  the second (MorexV3: PanBarLex, then Ensembl Plants; PanBaRT20: the PanBaRT20 portal).
- **Highlight Genomes**: follow the path of one or more genomes.
- **Click a block** for the genomes in it, their strand and their own coordinates (with a copy button).
- **FASTA** (in the block panel, barley graphs): the sequence of one genome, or of all the genomes in the block,
  to copy (up to 10 kb) or download. It comes from NCBI or ENA and is checked against the hapID.
- **Load alignment**: paste align2graph output rows, barleymap-style genome coordinates
  (`chr4H@HOR_2830:602386783-602388450(-)`) or reference regions (`chr2H:460536769-460539771`).
  The hits are marked on the graph and kept in the URL.
- **From barleygraph**: a barleygraph result row (graph name, `chr`, `start`, `end`, other alignments) opens
  the viewer as it is: `?Pan20_mmap_pro/chr4H/604175958-604219314&hits=chr4H@Igri:602527414-602529082(-);...`.
- Every view has its own URL, so the address bar can be shared.

What the drawing means:

| Mark | Meaning |
|------|---------|
| Dashed wire | genome on the reverse strand in that block |
| Dotted line | a highlighted genome is absent in the blocks it skips |
| Dark bar | length of the haplotype, to scale with the reference in that block |
| Vertical line | length of the reference (written above it) |
| `//` | haplotype more than twice as long as the reference: the bar is cut there |

**Equal size / Real length** switches the lengths off and on. Blocks are wider for longer ranges, on a logarithmic
scale (they go from 500 bp to several Mb): the reference's length is written above each one. Lengths are written on
haplotypes that differ more than 20% from the reference.

## Repository layout

```text
viewer_config.yaml     what to build: graphs, sources, gene annotations, gene links, provenance (edit this)
build_viewer_data.py   builds data/ from the config
check_links.py         checks the gene links on a sample of genes
check_sequences.py     checks that the assembly accessions of the config are the assemblies in each graph
barleygraph_link.py    barleygraph graph names vs the config, and the viewer link of a barleygraph result row
Makefile               build, tests and checks in one command
index.html, css/, js/  the viewer (plain ES modules, no build step)
data/                  generated: manifest.json and per graph/chromosome tiles (do not edit)
sources/               gene tables used by the config (MorexV3 PGSB, PanBaRT20), chromosome accessions of the assemblies
tests/                 unit tests of the build and layout check against the previous viewer
```

The browser reads `data/manifest.json` first: graph and chromosome menus, gene sources, link templates and
provenance all come from it. Each chromosome is split into tiles of `tile_size` blocks (1,000 by default) with
the layout already computed, so the viewer only downloads the part being looked at:

```text
data/<graph>/<chrom>/index.json.gz   block coordinates and tile list
data/<graph>/<chrom>/t###.json.gz    blocks, segments, layout (loaded when shown)
data/<graph>/<chrom>/h###.json.gz    hapIDs and each genome's coordinates (loaded when a block is inspected)
data/<graph>/genes.json.gz           gene index of the graph
```

## Adding or updating a graph

Requirements: Python 3 with PyYAML. Node.js is only needed for `make parity`.

1. Add or edit the graph in `viewer_config.yaml`. For a PHGv2 build give the database outputs:

   ```yaml
   - id: Pan76_mmap_pro
     barleygraph: Pan76_mmap_pro                        # graph name in barleygraph ("Graph: ..."), for its links
     label: Pan76 (Barley, mmap_proali)
     species: Hordeum vulgare
     reference: MorexV3
     source:
       type: phg
       hapidranges: /path/to/output/hapIDranges.tsv     # phg sample-hapid-by-range (hapIDs per genome)
       ref_ranges: /path/to/output/ref_ranges.bed       # phg create-ranges
       hvcf_bed_dir: /path/to/vcf_dbs/hvcf_files        # *.h.bed: strands and each genome's coordinates
                                                        # *.h.vcf.gz: the same for haplotypes stored in pieces
     annotations: [pgsb_morexv3, panbart20]
     assemblies: barley_pan76                           # public assemblies, for the FASTA buttons (optional)
     reference_paper:                                   # shown in About (text only: "Unpublished")
       text: bioRxiv preprint (2026)
       url: https://doi.org/10.64898/2026.08.06.741139
     data_sources:                                      # where the assemblies and the GFF come from
       - label: Assemblies (FASTA) and MorexV3 GFF
         url: https://github.com/eead-csic-compbio/barleygraph/blob/main/graphs/PHG_Pan20_database.config
     provenance:
       aligner: AnchorWave proali
       ranges: MorexV3 HC chr1H-7H GFF
       phg_version: "2.5"
       built: 2026-12-22
   ```

   Gene annotation sources (`annotations:` at the top of the file) are TSV or GFF files; each can have link
   templates to external gene pages. The comments in the config describe every field.

2. Build and check:

   ```bash
   make build GRAPH=Pan76_mmap_pro   # only this graph; the others keep their data
   make links                 # gene links work?
   make sequences             # the FASTA accessions are the assemblies in the graph?
   make barleygraph           # every barleygraph graph has its viewer graph?
   make test
   ```

   or `make all` to run the tests, rebuild everything and check the links. After editing only labels,
   gene links or provenance, `make manifest` updates `data/manifest.json` without rebuilding the data.

   Data of graphs or chromosomes no longer in the config is deleted from `data/`, so it is not published.
   Graphs built on the same reference ranges (e.g. one PHG database per aligner) open at the same region
   when you switch between them in the viewer.

   The build reports blocks, segments, the share of 1-bp placeholders and the number of gap bridges per
   chromosome, and the size of the output. It warns above 50 MB per file and stops above 95 MB (GitHub
   limit 100 MB); the whole site must stay under 1 GB.

3. Look at it locally with `make serve` and open http://127.0.0.1:8000.

4. Commit `viewer_config.yaml` and `data/`, and publish with `make publish` (`make publish-dry` first to see
   what it would do). It runs the tests, removes data that is no longer used (old tiles, deleted graphs or
   chromosomes) from the git history, so the repository only keeps what the website serves, and pushes main;
   GitHub Pages serves the new version. Removing old data rewrites history: other clones then need
   `git fetch && git reset --hard origin/main`. Needs `python3 -m pip install --user git-filter-repo`.

## Gene annotation sources

| Source | File | Origin |
|--------|------|--------|
| MorexV3 genes (PGSB HC+LC) | `sources/pgsb_genes.tsv` | barleymap datasets `pgsb_HC.morexv3` + `pgsb_LC.morexv3` |
| PanBaRT20 transcripts | `sources/panbart_graph.tsv` | PanBaRT20 transcripts in MorexV3 coordinates |
| IW143 genes | IW143 GFF of the Wheat30 build | projected PGSB annotation |

Gene links: HC MorexV3 genes open in PanBarLex (the r3 ID is lifted over to the PanBarLex `HORVU.MOREX.PROJ`
ID on click) and in Ensembl Plants. LC genes are not in Ensembl Plants and about half of them are not in the
PanBarLex liftover either; for those the viewer says so instead of opening an empty page. Wheat genes have no
external link yet.
