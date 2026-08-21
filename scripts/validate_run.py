from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate structural and logical workflow invariants.")
    parser.add_argument("--run-dir", required=True)
    args = parser.parse_args()
    run_dir = Path(args.run_dir)
    tables = run_dir / "tables"
    intermediate = run_dir / "intermediate"
    checks: list[dict[str, object]] = []

    def check(name: str, condition: bool, detail: str) -> None:
        checks.append({"check": name, "status": "PASS" if condition else "FAIL", "detail": detail})

    required = [
        tables / "mixed_lcc_unique_edges.tsv",
        tables / "physical_only_lcc_unique_edges.tsv",
        tables / "centrality_table.tsv",
        tables / "community_assignment.tsv",
        tables / "degree_p95_hubs.tsv",
        tables / "prioritized_candidates.tsv",
        intermediate / "network_construction_summary.json",
    ]
    for path in required:
        check(f"required:{path.name}", path.is_file(), str(path))
    if any(item["status"] == "FAIL" for item in checks):
        raise SystemExit(json.dumps(checks, indent=2))

    edges = pd.read_csv(required[0], sep="\t")
    physical = pd.read_csv(required[1], sep="\t")
    centrality = pd.read_csv(required[2], sep="\t")
    membership = pd.read_csv(required[3], sep="\t")
    hubs = pd.read_csv(required[4], sep="\t")
    priorities = pd.read_csv(required[5], sep="\t")
    summary = json.loads(required[6].read_text(encoding="utf-8"))

    check("no_self_edges", bool((edges.Hybrid_Node_ID_A != edges.Hybrid_Node_ID_B).all()), "primary network")
    check("unique_undirected_edges", edges.Canonical_Node_Pair.is_unique, "one row per node pair")
    check("physical_subset", bool(physical.Experimental_System_Type.eq("physical").all()), "sensitivity network")
    check("node_count", len(centrality) == summary["primary_lcc_nodes"], "centrality rows equal primary nodes")
    check("community_coverage", set(centrality.Hybrid_Node_ID) == set(membership.Hybrid_Node_ID), "all nodes assigned")
    check("hub_rule", bool((hubs.Degree >= hubs.Hub_definition.str.extract(r"\(([^;]+)", expand=False).str.extract(r"([0-9.]+)", expand=False).astype(float)).all()), "reported hubs meet threshold")
    final = priorities.loc[priorities.Biologically_prioritized_candidate]
    rule = (
        final.Mapped_upstream_candidate.astype(bool)
        & final.Robust_hub.astype(bool)
        & final.Observed_lethal_support.astype(bool)
        & final.Conserved_in_nematode_threshold.astype(bool)
        & final.No_current_C_elegans_paralogs.astype(bool)
        & final.No_retrieved_human_evidence.astype(bool)
    )
    check("biological_rule", bool(rule.all()), "all final candidates satisfy every configured criterion")

    report = pd.DataFrame(checks)
    report.to_csv(run_dir / "validation.tsv", sep="\t", index=False)
    failures = report.loc[report.status.eq("FAIL")]
    print(report.to_string(index=False))
    if len(failures):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
