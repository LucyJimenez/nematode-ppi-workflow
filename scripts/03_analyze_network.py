from __future__ import annotations

import argparse
from pathlib import Path

import networkx as nx
import pandas as pd

from common import clean_symbol, graph_from_edges, write_json


def main() -> None:
    parser = argparse.ArgumentParser(description="Calculate topology for the primary simple undirected network.")
    parser.add_argument("--edges", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--pagerank-alpha", type=float, default=0.85)
    args = parser.parse_args()
    tables = Path(args.tables_dir)
    intermediate = Path(args.intermediate_dir)
    tables.mkdir(parents=True, exist_ok=True)
    intermediate.mkdir(parents=True, exist_ok=True)

    edges = pd.read_csv(args.edges, sep="\t")
    graph = graph_from_edges(edges)
    mapping_rows = []
    for side in ("A", "B"):
        mapping_rows.append(edges[[f"Hybrid_Node_ID_{side}", f"UniProt_{side}", f"Gene_Symbol_{side}"]].rename(
            columns={
                f"Hybrid_Node_ID_{side}": "Hybrid_Node_ID",
                f"UniProt_{side}": "UniProt_Accession",
                f"Gene_Symbol_{side}": "Gene_Symbol",
            }
        ))
    mapping = pd.concat(mapping_rows, ignore_index=True).drop_duplicates("Hybrid_Node_ID", keep="first")
    mapping["Gene_Symbol"] = mapping["Gene_Symbol"].map(clean_symbol)
    metrics = mapping.copy()
    metric_maps = {
        "Degree": dict(graph.degree()),
        "Degree_Centrality": nx.degree_centrality(graph),
        "Betweenness_Centrality": nx.betweenness_centrality(graph, normalized=True),
        "Closeness_Centrality": nx.closeness_centrality(graph),
        "Eigenvector_Centrality": nx.eigenvector_centrality(graph, max_iter=3000, tol=1e-10),
        "PageRank_Score": nx.pagerank(graph, alpha=args.pagerank_alpha),
        "K_Core_Number": nx.core_number(graph),
    }
    for column, values in metric_maps.items():
        metrics[column] = metrics["Hybrid_Node_ID"].map(values)
        metrics[f"{column}_rank"] = metrics[column].rank(method="average", ascending=False)
        metrics[f"{column}_percentile"] = metrics[column].rank(method="average", pct=True, ascending=True)
    metrics = metrics.sort_values(["Degree", "Hybrid_Node_ID"], ascending=[False, True])
    metrics.to_csv(tables / "centrality_table.tsv", sep="\t", index=False)
    summary = {
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "connected": nx.is_connected(graph),
        "density": nx.density(graph),
        "average_degree": sum(dict(graph.degree()).values()) / graph.number_of_nodes(),
        "average_clustering": nx.average_clustering(graph),
        "transitivity": nx.transitivity(graph),
        "diameter": nx.diameter(graph),
        "average_shortest_path_length": nx.average_shortest_path_length(graph),
        "pagerank_alpha": args.pagerank_alpha,
    }
    pd.DataFrame([summary]).to_csv(tables / "network_topology_summary.tsv", sep="\t", index=False)
    write_json(summary, intermediate / "network_topology_summary.json")
    print(summary)


if __name__ == "__main__":
    main()
