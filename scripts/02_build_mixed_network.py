from __future__ import annotations

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

from common import graph_from_edges, hybrid_id, write_json


def joined(values: pd.Series) -> str:
    return ";".join(sorted({str(value) for value in values if pd.notna(value) and str(value)}))


def main() -> None:
    parser = argparse.ArgumentParser(description="Build the primary mixed BioGRID network and physical-only sensitivity network.")
    parser.add_argument("--selected-records", required=True)
    parser.add_argument("--candidate-status", required=True)
    parser.add_argument("--prepare-summary", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--tables-dir", required=True)
    args = parser.parse_args()
    intermediate = Path(args.intermediate_dir)
    tables = Path(args.tables_dir)
    intermediate.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)

    records = pd.read_csv(args.selected_records, sep="\t", dtype={"Interaction_ID": str})
    records["Hybrid_Node_ID_A"] = records.apply(hybrid_id, axis=1, side="A")
    records["Hybrid_Node_ID_B"] = records.apply(hybrid_id, axis=1, side="B")
    hybrid_self = records["Hybrid_Node_ID_A"].eq(records["Hybrid_Node_ID_B"])
    records.loc[hybrid_self].to_csv(intermediate / "hybrid_self_interactions_removed.tsv", sep="\t", index=False)
    records = records.loc[~hybrid_self].copy()
    records["Canonical_Node_Pair"] = records.apply(
        lambda row: "||".join(sorted((str(row["Hybrid_Node_ID_A"]), str(row["Hybrid_Node_ID_B"])))), axis=1
    )

    graph = graph_from_edges(records)
    components = sorted(nx.connected_components(graph), key=lambda nodes: (-len(nodes), min(map(str, nodes))))
    lcc_nodes = components[0]
    lcc_records = records.loc[
        records["Hybrid_Node_ID_A"].isin(lcc_nodes) & records["Hybrid_Node_ID_B"].isin(lcc_nodes)
    ].copy()

    support = lcc_records.groupby("Canonical_Node_Pair", sort=False).agg(
        Supporting_Record_Count=("Interaction_ID", "size"),
        Supporting_Interaction_IDs=("Interaction_ID", joined),
        Supporting_Experimental_Systems=("Experimental_System", joined),
        Supporting_Experimental_System_Types=("Experimental_System_Type", joined),
        Supporting_Publications=("Publication_Source", joined),
        Supporting_Authors=("Author", joined),
        Supporting_Throughput=("Throughput", joined),
    ).reset_index()
    unique_edges = lcc_records.drop_duplicates("Canonical_Node_Pair", keep="first").merge(
        support, on="Canonical_Node_Pair", how="left", validate="one_to_one"
    )
    unique_edges["Has_physical_support"] = unique_edges["Supporting_Experimental_System_Types"].str.contains("physical")
    unique_edges["Has_genetic_support"] = unique_edges["Supporting_Experimental_System_Types"].str.contains("genetic")
    unique_edges["Edge_evidence_class"] = np.select(
        [
            unique_edges["Has_physical_support"] & unique_edges["Has_genetic_support"],
            unique_edges["Has_physical_support"],
            unique_edges["Has_genetic_support"],
        ],
        ["physical_and_genetic", "physical_only", "genetic_only"],
        default="unclassified",
    )
    lcc_records.to_csv(intermediate / "mixed_lcc_interaction_records.tsv", sep="\t", index=False)
    unique_edges.to_csv(tables / "mixed_lcc_unique_edges.tsv", sep="\t", index=False)
    pd.DataFrame(
        [{"Component_rank": rank, "Nodes": len(nodes)} for rank, nodes in enumerate(components, start=1)]
    ).to_csv(tables / "mixed_component_sizes.tsv", sep="\t", index=False)

    physical_records = records.loc[records["Experimental_System_Type"].eq("physical")].copy()
    physical_graph = graph_from_edges(physical_records)
    physical_components = sorted(nx.connected_components(physical_graph), key=lambda nodes: (-len(nodes), min(map(str, nodes))))
    physical_lcc_nodes = physical_components[0]
    physical_lcc_records = physical_records.loc[
        physical_records["Hybrid_Node_ID_A"].isin(physical_lcc_nodes)
        & physical_records["Hybrid_Node_ID_B"].isin(physical_lcc_nodes)
    ].copy()
    physical_unique = physical_lcc_records.drop_duplicates("Canonical_Node_Pair", keep="first").copy()
    physical_unique.to_csv(tables / "physical_only_lcc_unique_edges.tsv", sep="\t", index=False)

    candidate_status = pd.read_csv(args.candidate_status)
    lcc_accessions = set(unique_edges["UniProt_A"].dropna().astype(str)) | set(unique_edges["UniProt_B"].dropna().astype(str))
    physical_accessions = set(physical_unique["UniProt_A"].dropna().astype(str)) | set(physical_unique["UniProt_B"].dropna().astype(str))
    candidate_status["In_primary_mixed_LCC"] = candidate_status["Entry"].isin(lcc_accessions)
    candidate_status["In_physical_only_LCC"] = candidate_status["Entry"].isin(physical_accessions)
    candidate_status["Retention_class"] = np.select(
        [candidate_status["In_primary_mixed_LCC"], candidate_status["In_selected_records"]],
        ["retained_in_primary_mixed_LCC", "selected_record_outside_primary_LCC"],
        default="no_selected_interaction_record",
    )
    candidate_status.to_csv(tables / "candidate_retention_status.tsv", sep="\t", index=False)

    prepare = json.loads(Path(args.prepare_summary).read_text(encoding="utf-8"))
    edge_counts = unique_edges["Edge_evidence_class"].value_counts()
    summary = {
        "input_orthogroups": prepare["upstream_selected_orthogroups"],
        "selected_records_after_self_removal": int(len(records)),
        "nodes_before_lcc": int(graph.number_of_nodes()),
        "unique_edges_before_lcc": int(graph.number_of_edges()),
        "connected_components_before_lcc": int(len(components)),
        "primary_lcc_nodes": int(len(lcc_nodes)),
        "primary_lcc_records": int(len(lcc_records)),
        "primary_lcc_unique_edges": int(len(unique_edges)),
        "physical_records_in_primary_lcc": int(lcc_records["Experimental_System_Type"].eq("physical").sum()),
        "genetic_records_in_primary_lcc": int(lcc_records["Experimental_System_Type"].eq("genetic").sum()),
        "physical_record_percentage": float(100 * lcc_records["Experimental_System_Type"].eq("physical").mean()),
        "genetic_record_percentage": float(100 * lcc_records["Experimental_System_Type"].eq("genetic").mean()),
        "physical_only_unique_edges": int(edge_counts.get("physical_only", 0)),
        "genetic_only_unique_edges": int(edge_counts.get("genetic_only", 0)),
        "physical_and_genetic_unique_edges": int(edge_counts.get("physical_and_genetic", 0)),
        "physical_only_sensitivity_nodes": int(len(physical_lcc_nodes)),
        "physical_only_sensitivity_unique_edges": int(len(physical_unique)),
        "candidate_rows_retained_primary_lcc": int(candidate_status["In_primary_mixed_LCC"].sum()),
        "candidate_wbgenes_retained_primary_lcc": int(candidate_status.loc[candidate_status["In_primary_mixed_LCC"], "WBGeneID"].nunique()),
    }
    pd.DataFrame([summary]).to_csv(tables / "ppi_network_summary.tsv", sep="\t", index=False)
    write_json(summary, intermediate / "network_construction_summary.json")

    composition = lcc_records.groupby(["Experimental_System_Type", "Experimental_System"], dropna=False).agg(
        Records=("Interaction_ID", "size"),
        Unique_node_pairs=("Canonical_Node_Pair", "nunique"),
        Publications=("Publication_Source", "nunique"),
    ).reset_index()
    composition["Record_percentage"] = 100 * composition["Records"] / len(lcc_records)
    composition.to_csv(tables / "edge_evidence_composition.tsv", sep="\t", index=False)
    genetic = lcc_records.loc[lcc_records["Experimental_System_Type"].eq("genetic")].copy()
    genetic.to_csv(tables / "genetic_records_in_primary_lcc.tsv", sep="\t", index=False)
    print(summary)


if __name__ == "__main__":
    main()
