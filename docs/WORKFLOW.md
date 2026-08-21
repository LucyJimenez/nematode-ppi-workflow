# Workflow specification

## Scope boundary

The workflow begins after an upstream comparative analysis has selected conserved nematode candidates and chosen a *C. elegans* representative for each selected orthogroup. Orthology inference, conservation filtering, host-homolog filtering, functional preselection, and collaborator decisions are outside this repository.

## Identifier units

| Unit | Meaning | Expected behaviour |
|---|---|---|
| Orthogroup | Upstream comparative-genomics unit | One selected representative per row unless explicit IDs show otherwise |
| Accession record | UniProt accession or isoform supplied for mapping | Multiple records may resolve to one WBGene identifier |
| WBGene identifier | Stable *C. elegans* gene identifier | Used to reconcile candidates and external biological evidence |
| Graph node | UniProt accession when available, otherwise gene symbol | Exists only if retained in the constructed interaction graph |

Counts are reported separately because these units are not interchangeable.

## Stages

1. `01_prepare_inputs.py` validates candidate fields, maps representatives, selects candidate-associated BioGRID records, removes self-interactions, and separates physical and genetic records.
2. `02_build_mixed_network.py` collapses repeated unordered node pairs while retaining BioGRID IDs, experimental systems, publications, throughput, and evidence classes. It selects the primary mixed-evidence LCC and the physical-only LCC.
3. `03_analyze_network.py` calculates degree, normalized degree, betweenness, closeness, eigenvector centrality, PageRank, k-core number, ranks, and empirical percentiles.
4. `04_community_consensus.py` runs Louvain across configured seeds, constructs a coassignment matrix, derives a consensus partition, and evaluates Louvain-resolution, Leiden, and physical-only sensitivity.
5. `05_go_enrichment_summary.py` performs one-sided Fisher over-representation tests against all primary-network nodes and applies Benjamini-Hochberg correction within each community.
6. `06_hub_robustness.py` defines degree-percentile hubs, performs evidence-stratified edge perturbations, removes individual publications and experimental systems, and reports study-support correlations.
7. `07_integrate_biological_evidence.py` applies explicit evidence rules to mapped robust hubs without imputing missing values.
8. `validate_run.py` checks structural and logical invariants.

## Community robustness

At the configured resolution, Louvain is run for seeds `0` through `n-1`. For every node pair, coassignment is the fraction of runs in which the pair belongs to the same community. Pairs meeting the configured threshold form a weighted consensus graph, where the edge weight is their coassignment fraction. Louvain is then repeated on that graph. The partition is accepted as seed-independent only when all configured consensus repeats return the same canonical node assignment.

Stability is reported with the number of communities, modularity, pairwise adjusted Rand indices among original runs, adjusted Rand index against the consensus, resolution sensitivity, Leiden sensitivity, and physical-only sensitivity. No individual seed is selected to obtain a preferred community count.

## Hub robustness

The hub threshold is the empirical degree quantile over all nodes in the primary LCC. During each perturbation, the configured proportion of edges is sampled independently within each evidence class, the degree threshold is recalculated, and hub membership is re-evaluated. A node is robust when its hub-retention fraction meets the configured cutoff. Publication-removal, experimental-system-removal, and physical-only results remain separate diagnostics.

## Biological interpretation

The biological-evidence table is deliberately external to network construction. The default rule requires a mapped robust hub, observed lethal support, conservation in at least the configured number of non-reference nematode species, no current *C. elegans* paralog in the supplied evidence, and no detected human evidence in the supplied evidence. Each input field must retain its source and date. A failed retrieval must remain missing.
