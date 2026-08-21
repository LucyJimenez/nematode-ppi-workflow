from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

import community as community_louvain
import igraph as ig
import leidenalg
import networkx as nx
import numpy as np
import pandas as pd

from common import adjusted_rand_index, canonicalize_partition, graph_from_edges, write_json


def run_louvain(graph: nx.Graph, seeds: range, resolution: float) -> tuple[list[dict[str, int]], list[dict[str, float]]]:
    partitions: list[dict[str, int]] = []
    rows: list[dict[str, float]] = []
    for seed in seeds:
        raw = community_louvain.best_partition(graph, resolution=resolution, random_state=seed)
        canonical = canonicalize_partition(raw)
        partitions.append(canonical)
        rows.append({
            "Seed": seed,
            "Resolution": resolution,
            "Communities": len(set(canonical.values())),
            "Modularity": community_louvain.modularity(raw, graph),
        })
    return partitions, rows


def coassignment(partitions: list[dict[str, int]], nodes: list[str]) -> np.ndarray:
    matrix = np.zeros((len(nodes), len(nodes)), dtype=np.uint16)
    for partition in partitions:
        labels = np.array([partition[node] for node in nodes])
        matrix += labels[:, None] == labels[None, :]
    return matrix.astype(float) / len(partitions)


def consensus_partition(
    matrix: np.ndarray, nodes: list[str], threshold: float, repeats: int
) -> tuple[dict[str, int], nx.Graph, bool]:
    graph = nx.Graph()
    graph.add_nodes_from(nodes)
    rows, columns = np.where(np.triu(matrix, 1) >= threshold)
    graph.add_weighted_edges_from((nodes[i], nodes[j], float(matrix[i, j])) for i, j in zip(rows, columns))
    candidates = []
    for seed in range(repeats):
        raw = community_louvain.best_partition(graph, weight="weight", resolution=1.0, random_state=seed)
        candidates.append(canonicalize_partition(raw))
    signature = lambda partition: tuple(partition[node] for node in nodes)
    deterministic = len({signature(partition) for partition in candidates}) == 1
    return candidates[0], graph, deterministic


def pairwise_ari(partitions: list[dict[str, int]], nodes: list[str]) -> tuple[pd.DataFrame, list[float]]:
    labels = [[partition[node] for node in nodes] for partition in partitions]
    rows = []
    sums = [0.0] * len(partitions)
    for left in range(len(partitions)):
        for right in range(left + 1, len(partitions)):
            ari = adjusted_rand_index(labels[left], labels[right])
            rows.append({"Seed_A": left, "Seed_B": right, "Adjusted_Rand_Index": ari})
            sums[left] += ari
            sums[right] += ari
    means = [value / (len(partitions) - 1) for value in sums]
    return pd.DataFrame(rows), means


def partition_summary(graph: nx.Graph, partition: dict[str, int]) -> pd.DataFrame:
    internal = Counter()
    for left, right in graph.edges():
        if partition[left] == partition[right]:
            internal[partition[left]] += 1
    counts = Counter(partition.values())
    return pd.DataFrame([
        {"Community_ID": community, "Nodes": counts[community], "Internal_edges": internal[community]}
        for community in sorted(counts)
    ])


def physical_consensus(
    path: str, seeds: range, threshold: float, consensus_repeats: int
) -> tuple[dict[str, object], pd.DataFrame]:
    edges = pd.read_csv(path, sep="\t")
    graph = graph_from_edges(edges)
    nodes = sorted(map(str, graph.nodes()))
    partitions, rows = run_louvain(graph, seeds, 1.0)
    matrix = coassignment(partitions, nodes)
    consensus, _, deterministic = consensus_partition(matrix, nodes, threshold, consensus_repeats)
    membership = pd.DataFrame({"Hybrid_Node_ID": nodes, "Physical_only_Community_ID": [consensus[node] for node in nodes]})
    summary = {
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "consensus_communities": len(set(consensus.values())),
        "consensus_modularity": community_louvain.modularity(consensus, graph),
        "seed_community_count_min": min(int(row["Communities"]) for row in rows),
        "seed_community_count_max": max(int(row["Communities"]) for row in rows),
        "consensus_repeats": consensus_repeats,
        "consensus_deterministic": deterministic,
    }
    return summary, membership


def main() -> None:
    parser = argparse.ArgumentParser(description="Build a majority-coassignment consensus partition and quantify community stability.")
    parser.add_argument("--edges", required=True)
    parser.add_argument("--physical-edges", required=True)
    parser.add_argument("--centrality", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--seeds", type=int, default=100)
    parser.add_argument("--resolution", type=float, default=1.0)
    parser.add_argument("--consensus-threshold", type=float, default=0.5)
    parser.add_argument("--resolution-sweep", default="0.5,0.75,1.0,1.25,1.5")
    parser.add_argument("--consensus-repeats", type=int, default=100)
    args = parser.parse_args()
    tables = Path(args.tables_dir)
    intermediate = Path(args.intermediate_dir)
    tables.mkdir(parents=True, exist_ok=True)
    intermediate.mkdir(parents=True, exist_ok=True)
    seeds = range(args.seeds)

    edges = pd.read_csv(args.edges, sep="\t")
    graph = graph_from_edges(edges)
    nodes = sorted(map(str, graph.nodes()))
    partitions, seed_rows = run_louvain(graph, seeds, args.resolution)
    matrix = coassignment(partitions, nodes)
    consensus, consensus_graph, consensus_deterministic = consensus_partition(
        matrix, nodes, args.consensus_threshold, args.consensus_repeats
    )
    ari_pairs, mean_ari = pairwise_ari(partitions, nodes)
    medoid_seed = min(index for index, value in enumerate(mean_ari) if np.isclose(value, max(mean_ari)))
    consensus_labels = [consensus[node] for node in nodes]
    for seed, row in enumerate(seed_rows):
        labels = [partitions[seed][node] for node in nodes]
        row["ARI_vs_consensus"] = adjusted_rand_index(labels, consensus_labels)
        row["Mean_pairwise_ARI"] = mean_ari[seed]
        row["Is_medoid_run"] = seed == medoid_seed
    pd.DataFrame(seed_rows).to_csv(tables / "louvain_seed_results.tsv", sep="\t", index=False)
    ari_pairs.to_csv(tables / "louvain_pairwise_ari.tsv", sep="\t", index=False)

    pair_rows = []
    for left in range(len(nodes)):
        for right in range(left + 1, len(nodes)):
            pair_rows.append({
                "Node_A": nodes[left], "Node_B": nodes[right],
                "Coassignment_fraction": matrix[left, right],
                "Included_in_majority_consensus_graph": matrix[left, right] >= args.consensus_threshold,
            })
    pd.DataFrame(pair_rows).to_csv(tables / "community_pair_coassignment.tsv", sep="\t", index=False)

    centrality = pd.read_csv(args.centrality, sep="\t")
    membership = centrality[["Hybrid_Node_ID", "UniProt_Accession", "Gene_Symbol"]].copy()
    membership["Community_ID"] = membership["Hybrid_Node_ID"].map(consensus)
    membership["Medoid_seed_Community_ID"] = membership["Hybrid_Node_ID"].map(partitions[medoid_seed])
    membership.sort_values(["Community_ID", "Hybrid_Node_ID"]).to_csv(
        tables / "community_assignment.tsv", sep="\t", index=False
    )
    community = partition_summary(graph, consensus)
    community.to_csv(tables / "community_structure.tsv", sep="\t", index=False)

    distribution = pd.DataFrame(seed_rows).groupby("Communities").size().rename("Seeds").reset_index()
    distribution["Fraction"] = distribution["Seeds"] / args.seeds
    distribution.to_csv(tables / "louvain_community_count_distribution.tsv", sep="\t", index=False)

    resolution_rows = []
    for resolution in [float(value) for value in args.resolution_sweep.split(",")]:
        sweep_partitions, sweep = run_louvain(graph, seeds, resolution)
        sweep_matrix = coassignment(sweep_partitions, nodes)
        sweep_consensus, _, deterministic = consensus_partition(
            sweep_matrix, nodes, args.consensus_threshold, args.consensus_repeats
        )
        sweep_aris, _ = pairwise_ari(sweep_partitions, nodes)
        counts = [int(row["Communities"]) for row in sweep]
        modularities = [float(row["Modularity"]) for row in sweep]
        resolution_rows.append({
            "Resolution": resolution,
            "Seed_runs": args.seeds,
            "Community_count_min": min(counts),
            "Community_count_median": float(np.median(counts)),
            "Community_count_max": max(counts),
            "Modularity_mean": float(np.mean(modularities)),
            "Pairwise_ARI_mean": float(sweep_aris["Adjusted_Rand_Index"].mean()),
            "Consensus_communities": len(set(sweep_consensus.values())),
            "Consensus_modularity_on_primary_graph": community_louvain.modularity(sweep_consensus, graph),
            "Consensus_deterministic": deterministic,
        })
    pd.DataFrame(resolution_rows).to_csv(tables / "community_resolution_sensitivity.tsv", sep="\t", index=False)

    index = {node: position for position, node in enumerate(nodes)}
    igraph_graph = ig.Graph(n=len(nodes), edges=[(index[str(a)], index[str(b)]) for a, b in graph.edges()], directed=False)
    leiden_rows = []
    for seed in seeds:
        partition = leidenalg.find_partition(
            igraph_graph, leidenalg.RBConfigurationVertexPartition,
            resolution_parameter=args.resolution, seed=seed,
        )
        labels = list(partition.membership)
        leiden_rows.append({
            "Seed": seed,
            "Communities": len(set(labels)),
            "Quality": float(partition.quality()),
            "ARI_vs_Louvain_consensus": adjusted_rand_index(labels, consensus_labels),
        })
    pd.DataFrame(leiden_rows).to_csv(tables / "leiden_sensitivity.tsv", sep="\t", index=False)

    physical_summary, physical_membership = physical_consensus(
        args.physical_edges, seeds, args.consensus_threshold, args.consensus_repeats
    )
    physical_partition = dict(zip(
        physical_membership["Hybrid_Node_ID"].astype(str),
        physical_membership["Physical_only_Community_ID"].astype(int),
    ))
    shared_nodes = sorted(set(nodes) & set(physical_partition))
    physical_summary["ARI_vs_mixed_consensus_on_shared_nodes"] = adjusted_rand_index(
        [consensus[node] for node in shared_nodes],
        [physical_partition[node] for node in shared_nodes],
    )
    physical_membership.to_csv(tables / "physical_only_community_assignment.tsv", sep="\t", index=False)
    pd.DataFrame([
        {
            "Network": "mixed_physical_and_genetic",
            "Nodes": graph.number_of_nodes(), "Edges": graph.number_of_edges(),
            "Consensus_communities": len(set(consensus.values())),
            "Consensus_modularity": community_louvain.modularity(consensus, graph),
            "ARI_vs_mixed_on_shared_nodes": 1.0,
        },
        {
            "Network": "physical_only",
            "Nodes": physical_summary["nodes"], "Edges": physical_summary["edges"],
            "Consensus_communities": physical_summary["consensus_communities"],
            "Consensus_modularity": physical_summary["consensus_modularity"],
            "ARI_vs_mixed_on_shared_nodes": physical_summary["ARI_vs_mixed_consensus_on_shared_nodes"],
        },
    ]).to_csv(tables / "edge_type_community_sensitivity.tsv", sep="\t", index=False)

    seed_frame = pd.DataFrame(seed_rows)
    summary = {
        "seed_range": f"0-{args.seeds - 1}",
        "resolution": args.resolution,
        "consensus_threshold": args.consensus_threshold,
        "seed_community_count_min": int(seed_frame["Communities"].min()),
        "seed_community_count_median": float(seed_frame["Communities"].median()),
        "seed_community_count_max": int(seed_frame["Communities"].max()),
        "consensus_communities": len(set(consensus.values())),
        "consensus_modularity": community_louvain.modularity(consensus, graph),
        "consensus_graph_edges": consensus_graph.number_of_edges(),
        "consensus_repeats": args.consensus_repeats,
        "consensus_partition_deterministic": consensus_deterministic,
        "medoid_seed": medoid_seed,
        "medoid_mean_pairwise_ari": mean_ari[medoid_seed],
        "mean_pairwise_ari_all_runs": float(ari_pairs["Adjusted_Rand_Index"].mean()),
        "median_ari_vs_consensus": float(seed_frame["ARI_vs_consensus"].median()),
        "physical_only_sensitivity": physical_summary,
        "leiden_community_count_range": [min(row["Communities"] for row in leiden_rows), max(row["Communities"] for row in leiden_rows)],
        "leiden_median_ari_vs_louvain_consensus": float(np.median([row["ARI_vs_Louvain_consensus"] for row in leiden_rows])),
    }
    pd.DataFrame([{key: value for key, value in summary.items() if not isinstance(value, (dict, list))}]).to_csv(
        tables / "community_robustness_summary.tsv", sep="\t", index=False
    )
    write_json(summary, intermediate / "community_robustness_summary.json")
    print(summary)


if __name__ == "__main__":
    main()
