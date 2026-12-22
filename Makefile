# Pangenome graph viewer: data build and checks.
#   make all                  tests, full data build, link check
#   make build GRAPH=Wheat30  rebuild one graph (keeps the others in the manifest)
#   make manifest             refresh annotation sources, links and provenance only
#   make links N=50           check gene links on 50 genes per source
#   make serve                local viewer on http://127.0.0.1:8000
CONFIG ?= viewer_config.yaml
PYTHON ?= python3
GRAPH ?=
N ?= 20
PORT ?= 8000

.PHONY: all test build manifest links parity serve

all: test build links

test:
	$(PYTHON) tests/test_build.py

build:
	$(PYTHON) build_viewer_data.py --config $(CONFIG) $(if $(GRAPH),--graph $(GRAPH))

manifest:
	$(PYTHON) build_viewer_data.py --config $(CONFIG) --manifest-only

links:
	$(PYTHON) check_links.py --config $(CONFIG) --n $(N)

# layout of the precomputed tiles against the previous viewer's JavaScript (needs node and an old-format JSON)
OLD ?= /agave/compbio/jsarria/viewer_sources/Pan76_legacy/Pan76_tube_map_chrUn.json.gz
parity:
	$(PYTHON) tests/check_layout_parity.py $(OLD)

serve:
	$(PYTHON) -m http.server $(PORT) --bind 127.0.0.1
