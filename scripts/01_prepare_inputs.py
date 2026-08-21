from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from common import build_orthogroup_mapping, primary_accession, write_json


def main() -> None:
    parser = argparse.ArgumentParser(description="Map candidates and select candidate-associated physical and genetic BioGRID records.")
    parser.add_argument("--candidate-map", required=True)
    parser.add_argument("--orthogroup-map", required=True)
    parser.add_argument("--biogrid", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--expected-candidates", type=int)
    args = parser.parse_args()
    intermediate = Path(args.intermediate_dir)
    tables = Path(args.tables_dir)
    intermediate.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)

    candidates = pd.read_csv(args.candidate_map, sep="\t")
    if args.expected_candidates is not None and len(candidates) != args.expected_candidates:
        raise ValueError(
            f"Expected {args.expected_candidates} upstream candidate rows, found {len(candidates)}"
        )
    candidates.insert(0, "Input_OG_index", range(1, len(candidates) + 1))
    if "Orthogroup_ID" in candidates:
        candidates["Input_OG_ID"] = candidates["Orthogroup_ID"].astype(str)
        candidates["Input_unit_assumption"] = "explicit upstream orthogroup identifier supplied"
    else:
        candidates["Input_OG_ID"] = candidates["Input_OG_index"].map(lambda value: f"InputOG_{value:03d}")
        candidates["Input_unit_assumption"] = "one input row is treated as one upstream-selected orthogroup representative"

    representatives = pd.read_csv(args.orthogroup_map)
    og_mapping = build_orthogroup_mapping(candidates, representatives)
    og_mapping.to_csv(tables / "orthogroup_reference_mapping.csv", index=False)
    wbgene_to_recovered_og = (
        og_mapping.loc[og_mapping["Mapping_status"] == "unique_link"]
        .drop_duplicates("Mapped_WBGeneID")
        .set_index("Mapped_WBGeneID")["Orthogroup_ID"]
        .to_dict()
    )
    candidates["Recovered_orthogroup_ID"] = candidates["WBGeneID"].map(wbgene_to_recovered_og)
    candidates["Clean_GeneID"] = candidates["GeneID"].astype(str).str.replace(";", "", regex=False).str.strip()
    candidates["Primary_Symbol"] = candidates["Gene Names"].astype(str).str.split().str[0].str.removeprefix("CELE_").str.strip()
    candidate_entrez = {value for value in candidates["Clean_GeneID"] if value.isdigit()}
    candidate_symbols = {value.upper() for value in candidates["Primary_Symbol"].dropna() if value}

    biogrid = pd.read_csv(args.biogrid, sep="\t", low_memory=False)
    eligible = biogrid.loc[biogrid["Experimental System Type"].isin(["physical", "genetic"])].copy()
    eligible["UniProt_A"] = eligible.apply(
        primary_accession, axis=1,
        swiss_column="SWISS-PROT Accessions Interactor A",
        trembl_column="TREMBL Accessions Interactor A",
    )
    eligible["UniProt_B"] = eligible.apply(
        primary_accession, axis=1,
        swiss_column="SWISS-PROT Accessions Interactor B",
        trembl_column="TREMBL Accessions Interactor B",
    )
    entrez_a = eligible["Entrez Gene Interactor A"].astype(str).str.strip()
    entrez_b = eligible["Entrez Gene Interactor B"].astype(str).str.strip()
    symbol_a = eligible["Official Symbol Interactor A"].astype(str).str.removeprefix("CELE_").str.strip().str.upper()
    symbol_b = eligible["Official Symbol Interactor B"].astype(str).str.removeprefix("CELE_").str.strip().str.upper()
    candidate_match = (
        entrez_a.isin(candidate_entrez)
        | entrez_b.isin(candidate_entrez)
        | (symbol_a.isin(candidate_symbols) & entrez_a.eq("-"))
        | (symbol_b.isin(candidate_symbols) & entrez_b.eq("-"))
    )
    selected = eligible.loc[candidate_match].rename(
        columns={
            "Official Symbol Interactor A": "Gene_Symbol_A",
            "Official Symbol Interactor B": "Gene_Symbol_B",
            "Entrez Gene Interactor A": "Entrez_A",
            "Entrez Gene Interactor B": "Entrez_B",
            "#BioGRID Interaction ID": "Interaction_ID",
            "Experimental System": "Experimental_System",
            "Experimental System Type": "Experimental_System_Type",
            "Publication Source": "Publication_Source",
        }
    ).copy()
    keep = [
        "Gene_Symbol_A", "Gene_Symbol_B", "UniProt_A", "UniProt_B", "Entrez_A", "Entrez_B",
        "Interaction_ID", "Experimental_System", "Experimental_System_Type", "Publication_Source",
        "Throughput", "Author", "Source Database",
    ]
    selected = selected[keep]
    self_entrez = selected["Entrez_A"].eq(selected["Entrez_B"]) & selected["Entrez_A"].ne("-")
    self_accession = selected["UniProt_A"].eq(selected["UniProt_B"]) & selected["UniProt_A"].notna() & selected["Entrez_A"].eq("-")
    self_interactions = selected.loc[self_entrez | self_accession].copy()
    selected = selected.loc[~(self_entrez | self_accession)].copy()
    selected.to_csv(intermediate / "selected_interaction_records.tsv", sep="\t", index=False)
    selected.loc[selected["Experimental_System_Type"].eq("physical")].to_csv(
        intermediate / "selected_physical_interaction_records.tsv", sep="\t", index=False
    )
    selected.loc[selected["Experimental_System_Type"].eq("genetic")].to_csv(
        intermediate / "selected_genetic_interaction_records.tsv", sep="\t", index=False
    )
    self_interactions.to_csv(intermediate / "self_interactions_removed.tsv", sep="\t", index=False)

    candidate_status = candidates.drop(columns=["Clean_GeneID", "Primary_Symbol"]).copy()
    for edge_type in ("physical", "genetic"):
        subset = selected.loc[selected["Experimental_System_Type"].eq(edge_type)]
        endpoints = set(subset["UniProt_A"].dropna().astype(str)) | set(subset["UniProt_B"].dropna().astype(str))
        candidate_status[f"In_selected_{edge_type}_records"] = candidate_status["Entry"].isin(endpoints)
    all_endpoints = set(selected["UniProt_A"].dropna().astype(str)) | set(selected["UniProt_B"].dropna().astype(str))
    candidate_status["In_selected_records"] = candidate_status["Entry"].isin(all_endpoints)
    candidate_status.to_csv(intermediate / "candidate_reference_status.csv", index=False)

    summary = {
        "upstream_selected_orthogroups": int(candidates["Input_OG_ID"].nunique()),
        "candidate_accession_or_isoform_rows": int(len(candidates)),
        "unique_candidate_wbgene_ids_after_identifier_collapse": int(candidates["WBGeneID"].nunique()),
        "recovered_reference_orthogroups_available": int(og_mapping["Orthogroup_ID"].nunique()),
        "recovered_reference_orthogroups_linked": int((og_mapping["Mapping_status"] == "unique_link").sum()),
        "selected_records_before_self_removal": int(len(selected) + len(self_interactions)),
        "self_interactions_removed": int(len(self_interactions)),
        "selected_records": int(len(selected)),
        "selected_physical_records": int(selected["Experimental_System_Type"].eq("physical").sum()),
        "selected_genetic_records": int(selected["Experimental_System_Type"].eq("genetic").sum()),
        "candidate_rows_in_selected_records": int(candidate_status["In_selected_records"].sum()),
        "candidate_wbgenes_in_selected_records": int(candidate_status.loc[candidate_status["In_selected_records"], "WBGeneID"].nunique()),
    }
    write_json(summary, intermediate / "prepare_inputs_summary.json")
    print(summary)


if __name__ == "__main__":
    main()
