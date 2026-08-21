from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import clean_symbol, graph_from_edges, write_json


def hub_nodes(graph: nx.Graph, nodes: list[str], quantile: float) -> tuple[float, set[str]]:
    degrees = pd.Series({node: graph.degree(node) if node in graph else 0 for node in nodes}, dtype=float)
    threshold = float(degrees.quantile(quantile))
    return threshold, set(degrees.index[degrees >= threshold])


def graph_with_all_nodes(edges: pd.DataFrame, nodes: list[str]) -> nx.Graph:
    graph = graph_from_edges(edges) if len(edges) else nx.Graph()
    graph.add_nodes_from(nodes)
    return graph


def split_tokens(value: object) -> set[str]:
    return {token for token in str(value).split(";") if token and token != "nan"}


def main() -> None:
    parser = argparse.ArgumentParser(description="Define degree-p95 hubs and quantify robustness to evidence perturbations and study bias.")
    parser.add_argument("--edges", required=True)
    parser.add_argument("--physical-edges", required=True)
    parser.add_argument("--centrality", required=True)
    parser.add_argument("--membership", required=True)
    parser.add_argument("--candidate-status", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--quantile", type=float, default=0.95)
    parser.add_argument("--replicates", type=int, default=100)
    parser.add_argument("--edge-retention", type=float, default=0.9)
    parser.add_argument("--robust-fraction", type=float, default=0.9)
    parser.add_argument("--random-seed", type=int, default=20260806)
    parser.add_argument("--focal-genes", default="")
    args = parser.parse_args()
    tables = Path(args.tables_dir)
    intermediate = Path(args.intermediate_dir)
    tables.mkdir(parents=True, exist_ok=True)
    intermediate.mkdir(parents=True, exist_ok=True)

    edges = pd.read_csv(args.edges, sep="\t")
    physical_edges = pd.read_csv(args.physical_edges, sep="\t")
    centrality = pd.read_csv(args.centrality, sep="\t")
    membership = pd.read_csv(args.membership, sep="\t")[["Hybrid_Node_ID", "Community_ID"]]
    centrality = centrality.merge(membership, on="Hybrid_Node_ID", how="left", validate="one_to_one")
    candidates = pd.read_csv(args.candidate_status, sep="\t")
    graph = graph_from_edges(edges)
    nodes = sorted(map(str, graph.nodes()))
    threshold, primary_hubs = hub_nodes(graph, nodes, args.quantile)

    rng = np.random.default_rng(args.random_seed)
    perturb_hits = defaultdict(int)
    perturb_thresholds = []
    strata = {name: group.index.to_numpy() for name, group in edges.groupby("Edge_evidence_class")}
    for replicate in range(args.replicates):
        selected_indices = []
        for indices in strata.values():
            size = max(1, int(round(args.edge_retention * len(indices))))
            selected_indices.extend(rng.choice(indices, size=size, replace=False).tolist())
        perturbed = graph_with_all_nodes(edges.loc[selected_indices], nodes)
        current_threshold, current_hubs = hub_nodes(perturbed, nodes, args.quantile)
        perturb_thresholds.append(current_threshold)
        for node in current_hubs:
            perturb_hits[node] += 1

    publications = sorted(set().union(*(split_tokens(value) for value in edges["Supporting_Publications"])))
    publication_hits = defaultdict(int)
    for publication in publications:
        keep = edges["Supporting_Publications"].map(lambda value: split_tokens(value) != {publication})
        current = graph_with_all_nodes(edges.loc[keep], nodes)
        _, current_hubs = hub_nodes(current, nodes, args.quantile)
        for node in current_hubs:
            publication_hits[node] += 1

    systems = sorted(set().union(*(split_tokens(value) for value in edges["Supporting_Experimental_Systems"])))
    system_hits = defaultdict(int)
    for system in systems:
        keep = edges["Supporting_Experimental_Systems"].map(lambda value: split_tokens(value) != {system})
        current = graph_with_all_nodes(edges.loc[keep], nodes)
        _, current_hubs = hub_nodes(current, nodes, args.quantile)
        for node in current_hubs:
            system_hits[node] += 1

    physical_graph = graph_from_edges(physical_edges)
    _, physical_hubs = hub_nodes(physical_graph, sorted(map(str, physical_graph.nodes())), args.quantile)
    entry_to_wbgene = candidates.drop_duplicates("Entry").set_index("Entry")["WBGeneID"].astype(str).to_dict()
    candidate_accessions = set(candidates["Entry"].astype(str))

    hubs = centrality.loc[centrality["Hybrid_Node_ID"].astype(str).isin(primary_hubs)].copy()
    hubs["Gene_Symbol"] = hubs["Gene_Symbol"].map(clean_symbol)
    hubs["Mapped_upstream_candidate"] = hubs["UniProt_Accession"].astype(str).isin(candidate_accessions)
    hubs["Candidate_WBGeneID"] = hubs["UniProt_Accession"].map(entry_to_wbgene).fillna("")
    hubs["Perturbation_hub_fraction"] = hubs["Hybrid_Node_ID"].map(lambda node: perturb_hits[str(node)] / args.replicates)
    hubs["Robust_hub"] = hubs["Perturbation_hub_fraction"].ge(args.robust_fraction)
    hubs["Physical_only_hub"] = hubs["Hybrid_Node_ID"].astype(str).isin(physical_hubs)
    hubs["Leave_one_publication_out_hub_fraction"] = hubs["Hybrid_Node_ID"].map(
        lambda node: publication_hits[str(node)] / len(publications) if publications else np.nan
    )
    hubs["Leave_one_experimental_system_out_hub_fraction"] = hubs["Hybrid_Node_ID"].map(
        lambda node: system_hits[str(node)] / len(systems) if systems else np.nan
    )
    focal_genes = {value.strip() for value in args.focal_genes.split(",") if value.strip()}
    hubs["Focal_candidate"] = hubs["Gene_Symbol"].isin(focal_genes)
    hubs["Hub_definition"] = f"degree >= empirical p95 ({threshold:g}); ties included"
    hubs["Robust_hub_definition"] = f"hub in >= {args.robust_fraction:.0%} of {args.replicates} stratified {args.edge_retention:.0%}-edge perturbations"
    hubs = hubs.sort_values(
        ["Degree", "Perturbation_hub_fraction", "Betweenness_Centrality", "Hybrid_Node_ID"],
        ascending=[False, False, False, True],
    ).reset_index(drop=True)
    hubs.insert(0, "Hub_rank", range(1, len(hubs) + 1))
    hubs.to_csv(tables / "degree_p95_hubs.tsv", sep="\t", index=False)

    support = {node: {"records": 0, "publications": set(), "systems": set()} for node in nodes}
    for row in edges.itertuples(index=False):
        pubs = split_tokens(row.Supporting_Publications)
        exps = split_tokens(row.Supporting_Experimental_Systems)
        for node in (str(row.Hybrid_Node_ID_A), str(row.Hybrid_Node_ID_B)):
            support[node]["records"] += int(row.Supporting_Record_Count)
            support[node]["publications"].update(pubs)
            support[node]["systems"].update(exps)
    bias = centrality[["Hybrid_Node_ID", "UniProt_Accession", "Gene_Symbol", "Degree"]].copy()
    bias["Supporting_interaction_records"] = bias["Hybrid_Node_ID"].map(lambda node: support[str(node)]["records"])
    bias["Unique_supporting_publications"] = bias["Hybrid_Node_ID"].map(lambda node: len(support[str(node)]["publications"]))
    bias["Unique_experimental_systems"] = bias["Hybrid_Node_ID"].map(lambda node: len(support[str(node)]["systems"]))
    bias["Primary_degree_p95_hub"] = bias["Hybrid_Node_ID"].astype(str).isin(primary_hubs)
    bias.to_csv(tables / "node_study_bias_indicators.tsv", sep="\t", index=False)
    rho_pub, p_pub = spearmanr(bias["Degree"], bias["Unique_supporting_publications"])
    rho_records, p_records = spearmanr(bias["Degree"], bias["Supporting_interaction_records"])
    pd.DataFrame([
        {"Comparison": "degree_vs_unique_publications", "Spearman_rho": rho_pub, "P_value": p_pub, "Nodes": len(bias)},
        {"Comparison": "degree_vs_supporting_records", "Spearman_rho": rho_records, "P_value": p_records, "Nodes": len(bias)},
    ]).to_csv(tables / "study_bias_correlations.tsv", sep="\t", index=False)

    sensitivity_rows = []
    for quantile in (0.90, 0.95, 0.975, 0.99):
        current_threshold, current = hub_nodes(graph, nodes, quantile)
        sensitivity_rows.append({
            "Analysis": "degree_threshold", "Decision": f"degree_p{quantile * 100:g}",
            "Degree_threshold": current_threshold, "Hub_count": len(current),
            "Overlap_with_primary_p95": len(current & primary_hubs),
            "Jaccard_with_primary_p95": len(current & primary_hubs) / len(current | primary_hubs),
        })
    sensitivity_rows.append({
        "Analysis": "edge_type", "Decision": "physical_only_LCC",
        "Degree_threshold": float(pd.Series(dict(physical_graph.degree())).quantile(args.quantile)),
        "Hub_count": len(physical_hubs), "Overlap_with_primary_p95": len(physical_hubs & primary_hubs),
        "Jaccard_with_primary_p95": len(physical_hubs & primary_hubs) / len(physical_hubs | primary_hubs),
    })
    pd.DataFrame(sensitivity_rows).to_csv(tables / "hub_definition_sensitivity.tsv", sep="\t", index=False)

    summary = {
        "primary_degree_p95_threshold": threshold,
        "primary_hubs": len(primary_hubs),
        "mapped_candidate_hubs": int(hubs["Mapped_upstream_candidate"].sum()),
        "robust_hubs": int(hubs["Robust_hub"].sum()),
        "focal_candidates_that_are_hubs": int(hubs["Focal_candidate"].sum()),
        "physical_only_hubs": len(physical_hubs),
        "mixed_physical_hub_overlap": len(primary_hubs & physical_hubs),
        "perturbation_replicates": args.replicates,
        "perturbation_threshold_range": [min(perturb_thresholds), max(perturb_thresholds)],
        "publications_tested": len(publications),
        "experimental_systems_tested": len(systems),
        "spearman_degree_unique_publications": rho_pub,
        "spearman_degree_supporting_records": rho_records,
    }
    write_json(summary, intermediate / "hub_robustness_summary.json")
    print(summary)


if __name__ == "__main__":
    main()
