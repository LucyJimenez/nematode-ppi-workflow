PYTHON ?= python3

.PHONY: example validate-example test check manifest list-reference-data download-reference-data clean-example

example:
	$(PYTHON) scripts/run_workflow.py --config config/example.json

validate-example:
	$(PYTHON) scripts/validate_run.py --run-dir runs/example

test:
	$(PYTHON) -m unittest discover -s tests -v

check: example validate-example test
	$(PYTHON) scripts/check_repository.py --root .

manifest:
	$(PYTHON) scripts/build_manifest.py --root . --output MANIFEST.tsv

list-reference-data:
	$(PYTHON) scripts/download_reference_data.py --list

download-reference-data:
	$(PYTHON) scripts/download_reference_data.py

clean-example:
	$(PYTHON) scripts/clean_run.py --run-dir runs/example
