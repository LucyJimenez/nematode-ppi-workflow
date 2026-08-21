from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from common import write_json


def as_boolean(series: pd.Series) -> pd.Series:
    mapping = {
        "true": True,
        "false": False,
        "1": True,
        "0": False,
        "yes": True,
        "no": False,
    }
    return series.astype("string").str.strip().str.lower().map(mapping).astype("boolean")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Integrate documented biological evidence with mapped robust hubs."
    )
    parser.add_argument("--hubs", required=True)
    parser.add_argument("--evidence", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--intermediate-dir", required=True)
    parser.add_argument("--nematode-species-threshold", type=int, default=10)
    args = parser.parse_args()

    tables = Path(args.tables_dir)
    intermediate = Path(args.intermediate_dir)
    tables.mkdir(parents=True, exist_ok=True)
    intermediate.mkdir(parents=True, exist_ok=True)

    hubs = pd.read_csv(args.hubs, sep="\t", dtype={"Candidate_WBGeneID": "string"})
    evidence = pd.read_csv(args.evidence, sep="\t", dtype={"WBGeneID": "string"})
    required = {
        "Gene_Symbol",
        "WBGeneID",
        "Observed_lethal_support",
        "Nematode_species_count_excluding_reference",
        "C_elegans_paralog_count",
        "Human_evidence_detected",
        "Independent_functional_validation",
        "Evidence_sources",
    }
    missing = sorted(required - set(evidence.columns))
    if missing:
        raise ValueError(f"Evidence table is missing required columns: {', '.join(missing)}")
    if evidence["WBGeneID"].dropna().duplicated().any():
        raise ValueError("Evidence table must contain at most one row per WBGeneID")

    merged = hubs.merge(
        evidence,
        left_on="Candidate_WBGeneID",
        right_on="WBGeneID",
        how="left",
        suffixes=("", "_evidence"),
        validate="many_to_one",
    )
    for column in (
        "Observed_lethal_support",
        "Human_evidence_detected",
        "Independent_functional_validation",
    ):
        merged[column] = as_boolean(merged[column])
    species = pd.to_numeric(
        merged["Nematode_species_count_excluding_reference"], errors="coerce"
    ).astype("Float64")
    paralogs = pd.to_numeric(merged["C_elegans_paralog_count"], errors="coerce").astype(
        "Float64"
    )
    merged["Conserved_in_nematode_threshold"] = (
        species.ge(args.nematode_species_threshold).astype("boolean")
    )
    merged["No_current_C_elegans_paralogs"] = paralogs.eq(0).astype("boolean")
    merged["No_retrieved_human_evidence"] = (~merged["Human_evidence_detected"]).astype(
        "boolean"
    )

    rule_columns = [
        "Observed_lethal_support",
        "Conserved_in_nematode_threshold",
        "No_current_C_elegans_paralogs",
        "No_retrieved_human_evidence",
    ]
    merged["Evidence_complete"] = merged[rule_columns].notna().all(axis=1)
    merged["Biological_support_dimensions"] = merged[rule_columns].fillna(False).sum(axis=1)
    merged["Biologically_prioritized_candidate"] = (
        merged["Mapped_upstream_candidate"].astype(bool)
        & merged["Robust_hub"].astype(bool)
        & merged["Evidence_complete"]
        & merged[rule_columns].fillna(False).all(axis=1)
    )
    merged.to_csv(tables / "prioritized_candidates.tsv", sep="\t", index=False)
    final = merged.loc[merged["Biologically_prioritized_candidate"]].copy()
    final.to_csv(tables / "biologically_prioritized_candidates.tsv", sep="\t", index=False)

    summary = {
        "hub_rows": int(len(hubs)),
        "mapped_candidate_hubs": int(hubs["Mapped_upstream_candidate"].sum()),
        "candidate_hubs_with_complete_evidence": int(
            (merged["Mapped_upstream_candidate"] & merged["Evidence_complete"]).sum()
        ),
        "biologically_prioritized_candidates": int(len(final)),
        "nematode_species_threshold_excluding_reference": args.nematode_species_threshold,
        "biological_rule": (
            "mapped candidate and robust hub with lethal support, conservation at or above "
            "the configured nematode-species threshold, zero current C. elegans paralogs, "
            "and no retrieved human evidence"
        ),
    }
    write_json(summary, intermediate / "evidence_integration_summary.json")
    print(summary)


if __name__ == "__main__":
    main()
