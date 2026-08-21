from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

from common import sha256, write_json


ROOT = Path(__file__).resolve().parents[1]


def resolved(value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else ROOT / path


def portable_path(path: Path) -> str:
    try:
        return str(path.resolve().relative_to(ROOT))
    except ValueError:
        return path.name


def run(script: str, arguments: list[object]) -> None:
    command = [sys.executable, str(ROOT / "scripts" / script), *map(str, arguments)]
    print("+", " ".join(command))
    subprocess.run(command, check=True, cwd=ROOT)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the candidate-seeded PPI workflow.")
    parser.add_argument("--config", required=True, help="JSON configuration file")
    args = parser.parse_args()
    config_path = resolved(args.config)
    config = json.loads(config_path.read_text(encoding="utf-8"))
    output = resolved(config["output_dir"])
    intermediate = output / "intermediate"
    tables = output / "tables"
    docs = output / "docs"
    for directory in (intermediate, tables, docs):
        directory.mkdir(parents=True, exist_ok=True)

    inputs = {key: resolved(value) for key, value in config["inputs"].items()}
    for key, path in inputs.items():
        if not path.is_file():
            raise FileNotFoundError(f"Required input does not exist: {key} -> {path}")
    for key, expected in config.get("input_checksums", {}).items():
        if key not in inputs:
            raise ValueError(f"Checksum supplied for unknown input key: {key}")
        observed = sha256(inputs[key])
        if observed.lower() != str(expected).lower():
            raise ValueError(
                f"SHA-256 mismatch for {key}: expected {expected}, observed {observed}"
            )
    parameters = config.get("parameters", {})
    prepare_args: list[object] = [
        "--candidate-map", inputs["candidate_map"],
        "--orthogroup-map", inputs["orthogroup_map"],
        "--biogrid", inputs["biogrid"],
        "--intermediate-dir", intermediate,
        "--tables-dir", tables,
    ]
    if parameters.get("expected_candidates") is not None:
        prepare_args.extend(["--expected-candidates", parameters["expected_candidates"]])
    run("01_prepare_inputs.py", prepare_args)
    run("02_build_mixed_network.py", [
        "--selected-records", intermediate / "selected_interaction_records.tsv",
        "--candidate-status", intermediate / "candidate_reference_status.csv",
        "--prepare-summary", intermediate / "prepare_inputs_summary.json",
        "--intermediate-dir", intermediate,
        "--tables-dir", tables,
    ])
    run("03_analyze_network.py", [
        "--edges", tables / "mixed_lcc_unique_edges.tsv",
        "--tables-dir", tables,
        "--intermediate-dir", intermediate,
        "--pagerank-alpha", parameters.get("pagerank_alpha", 0.85),
    ])
    run("04_community_consensus.py", [
        "--edges", tables / "mixed_lcc_unique_edges.tsv",
        "--physical-edges", tables / "physical_only_lcc_unique_edges.tsv",
        "--centrality", tables / "centrality_table.tsv",
        "--tables-dir", tables,
        "--intermediate-dir", intermediate,
        "--seeds", parameters.get("community_seeds", 100),
        "--resolution", parameters.get("community_resolution", 1.0),
        "--consensus-threshold", parameters.get("consensus_threshold", 0.5),
        "--resolution-sweep", parameters.get("resolution_sweep", "0.5,0.75,1.0,1.25,1.5"),
        "--consensus-repeats", parameters.get("consensus_repeats", 100),
    ])
    run("05_go_enrichment_summary.py", [
        "--membership", tables / "community_assignment.tsv",
        "--community-base", tables / "community_structure.tsv",
        "--gaf", inputs["go_gaf"],
        "--obo", inputs["go_obo"],
        "--tables-dir", tables,
        "--docs-dir", docs,
    ])
    focal = parameters.get("focal_genes", [])
    run("06_hub_robustness.py", [
        "--edges", tables / "mixed_lcc_unique_edges.tsv",
        "--physical-edges", tables / "physical_only_lcc_unique_edges.tsv",
        "--centrality", tables / "centrality_table.tsv",
        "--membership", tables / "community_assignment.tsv",
        "--candidate-status", tables / "candidate_retention_status.tsv",
        "--tables-dir", tables,
        "--intermediate-dir", intermediate,
        "--quantile", parameters.get("hub_quantile", 0.95),
        "--replicates", parameters.get("perturbation_replicates", 100),
        "--edge-retention", parameters.get("edge_retention", 0.9),
        "--robust-fraction", parameters.get("robust_fraction", 0.9),
        "--random-seed", parameters.get("random_seed", 20260806),
        "--focal-genes", ",".join(focal),
    ])
    run("07_integrate_biological_evidence.py", [
        "--hubs", tables / "degree_p95_hubs.tsv",
        "--evidence", inputs["biological_evidence"],
        "--tables-dir", tables,
        "--intermediate-dir", intermediate,
        "--nematode-species-threshold", parameters.get("nematode_species_threshold", 10),
    ])
    write_json(
        {
            "config": portable_path(config_path),
            "output_dir": portable_path(output),
            "input_sha256": {key: sha256(path) for key, path in sorted(inputs.items())},
        },
        intermediate / "workflow_run.json",
    )


if __name__ == "__main__":
    main()
