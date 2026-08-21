# Output dictionary

## Core tables

| File | Unit | Description |
|---|---|---|
| `candidate_retention_status.tsv` | Candidate input row | Mapping, selected-record, primary-LCC, and physical-only retention status |
| `orthogroup_reference_mapping.csv` | Recovered representative | Orthogroup, representative identifier, linked WBGene identifier, and mapping status |
| `ppi_network_summary.tsv` | Run | Counts from candidate input through graph and component selection |
| `edge_evidence_composition.tsv` | Evidence category | Record and unique-edge composition of the primary LCC |
| `mixed_lcc_unique_edges.tsv` | Undirected node pair | Primary edge set with collapsed provenance |
| `physical_only_lcc_unique_edges.tsv` | Undirected node pair | Physical-only sensitivity edge set |
| `centrality_table.tsv` | Graph node | Topological metrics, ranks, and empirical percentiles |
| `community_assignment.tsv` | Graph node | Majority-coassignment consensus community |
| `community_structure.tsv` | Community | Node and internal-edge counts |
| `community_robustness_summary.tsv` | Run | Consensus and cross-seed stability statistics |
| `community_resolution_sensitivity.tsv` | Resolution | Louvain community-count, modularity, and stability summaries |
| `leiden_sensitivity.tsv` | Seed | Leiden partition sensitivity against the Louvain consensus |
| `physical_only_community_assignment.tsv` | Graph node | Consensus assignment in the physical-only sensitivity network |
| `go_bp_enrichment_all_tested.csv` | Community-GO pair | All tested direct GO annotations and multiple-testing results |
| `go_bp_enrichment_significant.csv` | Community-GO pair | Significant Biological Process associations at the configured FDR |
| `degree_p95_hubs.tsv` | Hub node | Hub metrics, upstream mapping, and robustness results |
| `node_study_bias_indicators.tsv` | Graph node | Supporting record and publication depth used for bias diagnostics |
| `hub_definition_sensitivity.tsv` | Hub percentile | Hub counts at alternative empirical thresholds |
| `prioritized_candidates.tsv` | Hub node | Network and biological evidence with each prioritization criterion |
| `biologically_prioritized_candidates.tsv` | Candidate hub | Rows satisfying the complete configured rule |

## Intermediate files

Intermediate files retain selected source records, self-interactions removed before graph construction, run configuration provenance, and JSON summaries used by validation. They are not substitutes for the input snapshots or the core tables.

## Validation

`validation.tsv` reports each checked invariant and exits non-zero if any check fails. The example output values expected by continuous integration are documented in `docs/EXPECTED_EXAMPLE_OUTPUTS.md`.
