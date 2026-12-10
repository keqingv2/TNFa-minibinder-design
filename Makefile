TOOLS_ROOT ?= $(HOME)/tools
CONFIG     ?= configs/pipeline.yaml

.PHONY: help install tools pin check test lint epitope structural dry power run clean

help:
	@grep -E '^[a-z][a-z-]*:.*?## .*$$' $(MAKEFILE_LIST) \
	  | awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-14s\033[0m %s\n",$$1,$$2}'

install:        ## install the package, the analysis layer and dev tools
	pip install -e ".[analysis,dev]"

# Directory names must match the toolchain keys.
tools:          ## clone the GPU tools into TOOLS_ROOT (default $(TOOLS_ROOT))
	@mkdir -p $(TOOLS_ROOT)
	@set -e; cd $(TOOLS_ROOT); \
	clone() { \
	  if [ -d "$$2" ]; then echo "  $$2 already present"; \
	  else echo "  cloning $$2"; git clone --quiet "$$1" "$$2"; fi; \
	}; \
	clone https://github.com/RosettaCommons/RFdiffusion   rfdiffusion; \
	clone https://github.com/dauparas/ProteinMPNN         proteinmpnn; \
	clone https://github.com/nrbennet/dl_binder_design    alphafold2_initial_guess; \
	clone https://github.com/jwohlwend/boltz              boltzgen
	@echo "Check out the versions named in src/tnfa_minibinder/toolchain.py, then: make pin"
	@echo "RFdiffusion needs its own environment: DGL has no build for the newest Python."

pin:            ## write toolchain.lock.json with resolved commit hashes
	python -m tnfa_minibinder.toolchain --pin $(TOOLS_ROOT)

check:          ## report which external tools are usable here
	python -m tnfa_minibinder.toolchain --check

notes:          ## print each tool's version and interaction traps
	python -m tnfa_minibinder.toolchain --notes

test:           ## run the unit tests
	python -m pytest -q

lint:           ## ruff
	ruff check src scripts tests

epitope:        ## reproduce the epitope analysis (no GPU, no network)
	python scripts/01_select_epitope.py

structural:     ## re-run the raw structural measurements (needs PyMOL + network)
	pymol -cq scripts/epitope_mapping.pml

fetch:          ## fetch the structures and write the cropped target (needs network)
	python scripts/00_fetch_inputs.py

dry:            ## print the run plan, the power check and tool availability
	python scripts/run_pipeline.py --config $(CONFIG) --dry-run

power:          ## refuse-to-start check: can this budget detect anything?
	python scripts/run_pipeline.py --config $(CONFIG) --check-power --to generate

run:            ## run the full pipeline (needs GPU + tools)
	python scripts/run_pipeline.py --config $(CONFIG)

clean:          ## remove run outputs and caches
	rm -rf results/stages results/backbones results/sequences results/af2 \
	       results/mouse results/target .pytest_cache .ruff_cache
	find . -name __pycache__ -type d -prune -exec rm -rf {} +
