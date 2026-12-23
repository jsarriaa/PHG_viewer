# Pangenome graph viewer: data build and checks.
#   make all                  tests, full data build, link check
#   make build GRAPH=Wheat30  rebuild one graph (keeps the others in the manifest)
#   make manifest             refresh annotation sources, links and provenance only
#   make links N=50           check gene links on 50 genes per source
#   make sequences            FASTA: the public assemblies of the config are the ones in the graphs? (NCBI, ~1 min per graph)
#   make barleygraph          graph codes of the barleygraph form vs the `barleygraph:` codes of the config
#   make barleygraph-url G=Pan20_mmap_pro C=chr4H_LR890099.1 S=604188191 E=604202141 [O="other;alignments"] [M=VRN2]
#                             viewer link for one barleygraph result row
#   make serve                local viewer on http://127.0.0.1:8000
#   make publish              tests, old data removed from the git history, push to GitHub (publish-dry: report only)
CONFIG ?= viewer_config.yaml
PYTHON ?= python3
GRAPH ?=
N ?= 20
PORT ?= 8000
BARLEYGRAPH ?= https://barleymap.eead.csic.es/barleymap/graph/

.PHONY: all test build manifest links sequences barleygraph barleygraph-url parity serve publish publish-dry

all: test build links

test:
	$(PYTHON) tests/test_build.py

build:
	$(PYTHON) build_viewer_data.py --config $(CONFIG) $(if $(GRAPH),--graph $(GRAPH))

manifest:
	$(PYTHON) build_viewer_data.py --config $(CONFIG) --manifest-only

links:
	$(PYTHON) check_links.py --config $(CONFIG) --n $(N)

sequences:
	$(PYTHON) check_sequences.py $(if $(GRAPH),--graph $(GRAPH))

barleygraph:
	$(PYTHON) barleygraph_link.py check --config $(CONFIG) --url $(BARLEYGRAPH)

barleygraph-url:
	@$(PYTHON) barleygraph_link.py url "$(G)" "$(C)" "$(S)" "$(E)" --other "$(O)" --marker "$(M)"

# layout of the precomputed tiles against the previous viewer's JavaScript (needs node and an old-format JSON)
OLD ?= /agave/compbio/jsarria/viewer_sources/Pan76_legacy/Pan76_tube_map_chrUn.json.gz
parity:
	$(PYTHON) tests/check_layout_parity.py $(OLD)

serve:
	$(PYTHON) -m http.server $(PORT) --bind 127.0.0.1

# removes old data from the git history and pushes main (rewrites history: see publish.sh)
publish:
	./publish.sh

publish-dry:
	./publish.sh --dry-run
