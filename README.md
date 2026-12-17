# Nematode candidate PPI workflow

## Methodological purpose

This repository provides a reproducible workflow for constructing, analysing, and interpreting a *Caenorhabditis elegans*-referenced interaction network from conserved nematode candidates. The workflow begins with candidates supplied by an upstream comparative-genomics study. It does not generate or reselect that candidate set.

## Required input

A run requires six tabular or ontology resources:

1. a candidate table containing one row per upstream-selected orthogroup representative and its UniProt accession, WBGene identifier, gene names, and Entrez Gene identifier;
2. an orthogroup-to-*C. elegans* representative table;
3. a BioGRID TAB3 organism file;
4. a Gene Ontology GAF annotation file;
5. a GO basic OBO ontology file; and
6. a biological-evidence table with one row per evaluated WBGene identifier.

The included `data/example/` files are a small synthetic dataset for testing the software. They are not biological findings.

## Workflow summary

The workflow tracks orthogroups, accession records, WBGene identifiers, and graph nodes as distinct units. It maps upstream candidates to *C. elegans*, selects candidate-associated physical and genetic BioGRID records, removes self-interactions, collapses repeated undirected node pairs while retaining evidence provenance, and analyses the largest connected component. A physical-only largest connected component is generated as a prespecified sensitivity network.

For the primary network, the workflow calculates centrality metrics, defines hubs at a configurable empirical degree percentile, evaluates hub retention under stratified edge perturbation and evidence-removal conditions, and constructs a majority-coassignment Louvain consensus across multiple seeds. Community sensitivity is evaluated across Louvain resolutions, with Leiden, and in the physical-only network. GO Biological Process enrichment and a rule-based biological-evidence layer complete candidate prioritization.

## Installation

Python 3.11 is recommended. With `venv` and `pip`:

```bash
python3.11 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -r environment/requirements.txt
```

Alternatively, create the Conda environment:

```bash
conda env create -f environment/environment.yml
conda activate nematode-ppi-workflow
```

## Example execution

Run and validate the included example:

```bash
make example
make validate-example
```

The direct commands are:

```bash
python scripts/run_workflow.py --config config/example.json
python scripts/validate_run.py --run-dir runs/example
```

Checksum-locked public reference files for the documented scientific snapshot can be listed or downloaded with:

```bash
make list-reference-data
make download-reference-data
```

Downloaded files are written under the ignored `data/private/reference/` directory. Candidate-derived inputs must be supplied separately with the necessary authorization.

## Outputs produced

Each run writes `tables/`, `intermediate/`, and `docs/` beneath its configured output directory. Principal outputs include the candidate-retention table, deduplicated mixed and physical-only edge tables, centrality metrics, community assignments and sensitivity summaries, GO enrichment results, hub robustness results, study-support diagnostics, and the final rule-based candidate table. See [the output dictionary](docs/OUTPUT_DICTIONARY.md) for file-level definitions.

## Citation

Use the repository citation metadata in `CITATION.cff`. A versioned release or archival DOI has not been assigned. Until one exists, cite the repository URL and the exact Git commit used.

## Analysis policy

- Parameters are read from a run-specific JSON configuration before biological interpretation.
- The primary graph is simple, undirected, and unweighted; repeated source records remain available as edge provenance.
- Physical and genetic evidence are retained in the primary graph and distinguished in all derived edge tables.
- The physical-only network is a sensitivity condition, not a replacement definition of the primary graph.
- Hubs are empirical degree-percentile nodes; tied nodes at the threshold are retained.
- A robust hub must retain hub status in the configured fraction of deterministic, evidence-stratified edge perturbations.
- Community interpretation uses a coassignment consensus, not a selected individual random seed.
- Missing biological evidence remains missing and is never converted to biological absence.
- Network centrality describes position in the available reference evidence. It does not establish essentiality, conservation of an interaction in a parasite, or target suitability.

## Project structure

```text
config/         Run configurations
data/example/   Redistributable synthetic test data
docs/           Method, provenance, availability, and output documentation
environment/    Python dependency specifications
reference/      Input schemas and reference-resource manifest
results/thesis/ Candidate-retention table from the final thesis analysis
runs/example/   Expected example outputs
scripts/        Numbered analysis stages and entry points
tests/          Automated checks
```

## Using a new candidate set

Copy `config/example.json` to a run-specific configuration, point each input field to a locally available file that follows the schemas in `reference/`, choose a new output directory, and record each input SHA-256 in `input_checksums`. Candidate selection remains upstream: this repository expects the selected representatives and does not infer orthogroups or apply comparative-genomics filters.

## Data availability and provenance

The [thesis candidate-retention table](results/thesis/candidate-retention/candidate_retention_status.tsv) reports retention for all 165 input UniProt accession or isoform records in the final thesis PPI analysis. It covers the primary mixed-evidence and physical-only largest connected components. See the [dataset description](results/thesis/candidate-retention/README.md) for provenance, column definitions and citation guidance.

The repository also contains code, documentation, input schemas, a source manifest and a separate synthetic example. The underlying collaborative input files and complete scientific database snapshots are excluded from the deposit. Materials specific to the derived manuscript remain private until the paper is published. Obtain public reference files from the providers and verify the checksums in [the reference manifest](reference/reference_input_manifest.tsv). See [data availability](docs/DATA_AVAILABILITY.md) and [data provenance](docs/DATA_PROVENANCE.md).

## Reuse status

No software license has yet been assigned because ownership and licensing approval for the complete code contribution have not been formally documented. The repository is publicly inspectable, but reuse beyond applicable statutory permissions requires permission from the rights holder until a license is added.
