# Candidate retention in the thesis PPI analysis

[Candidate retention table (TSV)](candidate_retention_status.tsv)

This table is the unchanged `candidate_retention_status.tsv` output of the final thesis analysis. It reports retention in a candidate-seeded *Caenorhabditis elegans* network constructed from BioGRID 5.0.250. The primary network includes physical and genetic evidence. The physical-only network was analysed as a sensitivity condition. The supplied accession annotations are from UniProt. The [UniProt terms](https://www.uniprot.org/help/license) and [reference resource manifest](../../../reference/reference_input_manifest.tsv) document the source resources.

Each row is one input UniProt accession or isoform record. The 165 records represent 165 distinct accessions and 111 distinct WormBase gene identifiers. Several accessions can refer to the same gene. Graph nodes are counted from the edge tables and include interaction partners beyond the input candidates. LCC means largest connected component.

| Column(s) | Meaning |
|---|---|
| `Input_OG_index`, `Input_OG_ID` | One-based input row number and provisional local row label, `InputOG_001` to `InputOG_165`. |
| `Input_unit_assumption` | The assumption recorded at analysis time that each supplied row represented an investigator-selected orthogroup. The local row label does not verify a distinct original OrthoFinder orthogroup. |
| `Recovered_orthogroup_ID` | Orthogroup identifier recovered from the available reference mapping through the WormBase gene identifier. Several input rows can share this identifier. |
| `Entry`, `WBGeneID`, `GeneID` | UniProt accession, WormBase gene identifier and supplied Entrez Gene identifier, respectively. Five `GeneID` cells are blank because no identifier was supplied. |
| `Reviewed`, `Protein names`, `Gene Names`, `Length` | Supplied annotation fields for review status, protein names, gene names or aliases, and protein length in amino acids. |
| `In_selected_physical_records`, `In_selected_genetic_records`, `In_selected_records` | Whether the accession occurs in the selected BioGRID records of the indicated evidence type, or in either type, before component selection and after removing self-interactions. |
| `In_primary_mixed_LCC`, `In_physical_only_LCC` | Whether the accession occurs among the edge endpoints of the mixed-evidence or physical-only LCC, respectively. A value of `False` indicates that the accession was not retained under that network definition. |
| `Retention_class` | Mixed-network summary. `retained_in_primary_mixed_LCC` means the accession was retained in the mixed LCC. `selected_record_outside_primary_LCC` means it was found among the selected records but not retained in that LCC. `no_selected_interaction_record` means it was absent from the selected records. Read `In_physical_only_LCC` for the separate sensitivity status. |

The three mixed-network classes contain 40, 26 and 99 input records, respectively. Both LCCs retained the same 40 accessions, corresponding to 40 distinct WBGene identifiers. The mixed LCC has 525 nodes and 688 unique edges supported by 757 BioGRID records. The physical-only LCC has 523 nodes and 683 unique edges.

SHA-256 of `candidate_retention_status.tsv`: `82412494e3eeb7aafa1c517fc6adca2fcf3ddafac7193b4b2f101ca4bdd00378`.

To cite this table, use the repository's [citation metadata](../../../CITATION.cff) and include the exact Git commit and the path to the TSV.
