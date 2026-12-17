# Data availability and redistribution

The [candidate-retention TSV](../results/thesis/candidate-retention/candidate_retention_status.tsv) is available for consultation and citation as a standalone output of the final thesis analysis. It contains all 165 input accession or isoform records and their retention status. The thesis author has authorised public deposit of this specific table, including the identifiers and recovered orthogroup links it contains. The [dataset description](../results/thesis/candidate-retention/README.md) defines the columns and records the file checksum.

This permission applies to the thesis TSV. It does not extend to separate collaborative inputs, mapping files, or full database snapshots. The derived manuscript and its accompanying tables, figures and supplements are kept private until publication. The repository provides a separate synthetic example for testing the workflow.

| Resource | Public-use basis | Repository treatment |
|---|---|---|
| Upstream candidate table | Collaborator-provided scientific input | Excluded pending written authorization; schema and checksum metadata may be shared |
| Orthogroup representative mapping | Derived from an upstream collaborative analysis | Excluded pending written authorization; schema documented |
| BioGRID TAB3 organism file | BioGRID downloads state that data are available under the MIT License | Obtain from the BioGRID release archive; verify release and SHA-256 |
| GO ontology and annotations | Gene Ontology data products use CC BY 4.0 | Obtain the dated release and retain attribution, release, and checksum |
| WormBase responses | Public database responses; citation and source-specific terms apply | Prefer timestamped retrieval with endpoint manifest; do not bundle until terms for the exact response type are recorded |
| OrthoDB responses | Public API access is documented, but an explicit redistribution license for the exact response snapshot was not confirmed | Retain endpoint and checksum manifest; exclude response bodies |
| Bgee expression calls | Bgee data are released under CC0 | Download from Bgee and record the file modification date and checksum |
| InterPro annotations | Downloadable InterPro data are released under CC0 | Retrieve from the provider and record release or response date |
| Literature-derived evidence | Facts may be cited; article text and tables remain publisher material | Store only minimal derived fields with citations; do not redistribute article content |

`scripts/download_reference_data.py` retrieves the redistributable files listed in `reference/public_downloads.json` and rejects content that does not match the recorded SHA-256. Candidate-derived inputs are intentionally not downloaded by that script.

The project code currently has no assigned software license. Public visibility alone does not grant general reuse rights.
