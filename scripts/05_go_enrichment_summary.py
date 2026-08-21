from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

from common import bh_adjust, parse_gaf, parse_obo


def main() -> None:
    parser = argparse.ArgumentParser(description="Reconstruct within-community GO BP enrichment.")
    parser.add_argument("--membership", required=True)
    parser.add_argument("--community-base", required=True)
    parser.add_argument("--gaf", required=True)
    parser.add_argument("--obo", required=True)
    parser.add_argument("--tables-dir", required=True)
    parser.add_argument("--docs-dir", required=True)
    args = parser.parse_args()
    tables = Path(args.tables_dir)
    docs = Path(args.docs_dir)
    tables.mkdir(parents=True, exist_ok=True)
    docs.mkdir(parents=True, exist_ok=True)
    membership = pd.read_csv(args.membership, sep="\t")
    base = pd.read_csv(args.community_base, sep="\t")
    annotations, evidence_rows = parse_gaf(Path(args.gaf))
    names = parse_obo(Path(args.obo))

    gene_terms: dict[str, set[str]] = defaultdict(set)
    term_aspect: dict[str, str] = {}
    for gene in membership["Gene_Symbol"].astype(str):
        for go_id, aspect in annotations.get(gene, set()):
            gene_terms[gene].add(go_id)
            term_aspect[go_id] = aspect
    background = set(membership["Gene_Symbol"].astype(str))
    background_size = len(background)
    all_terms = sorted({term for terms in gene_terms.values() for term in terms})
    background_counts = {
        term: sum(term in gene_terms.get(gene, set()) for gene in background)
        for term in all_terms
    }
    rows = []
    for community, group in membership.groupby("Community_ID"):
        genes = set(group["Gene_Symbol"].astype(str))
        local = []
        for term, background_count in background_counts.items():
            supporting = sorted(gene for gene in genes if term in gene_terms.get(gene, set()))
            observed = len(supporting)
            if observed == 0:
                continue
            a = observed
            b = len(genes) - observed
            c = background_count - observed
            d = (background_size - len(genes)) - c
            _, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
            local.append(
                {
                    "Community_ID": int(community),
                    "GO_ID": term,
                    "GO_term": names.get(term, "name unavailable"),
                    "Aspect": term_aspect[term],
                    "Observed_genes": observed,
                    "Community_size": len(genes),
                    "Background_genes": background_count,
                    "Background_size": background_size,
                    "Gene_ratio": observed / len(genes),
                    "Fold_enrichment": (observed / len(genes)) / (background_count / background_size),
                    "P_value": p_value,
                    "Supporting_genes": ";".join(supporting),
                }
            )
        adjusted = bh_adjust([row["P_value"] for row in local])
        for row, fdr in zip(local, adjusted):
            row["FDR_BH_within_community"] = fdr
            row["Method_note"] = (
                "One-sided Fisher exact test; all final-network nodes as background; "
                "BH correction across all directly annotated GO aspects within each "
                "community; Biological Process rows reported here."
            )
        rows.extend(local)
    all_tested_all_aspects = pd.DataFrame(rows).sort_values(
        ["Community_ID", "FDR_BH_within_community", "P_value", "GO_ID"]
    )
    all_tested = all_tested_all_aspects.loc[
        all_tested_all_aspects["Aspect"] == "P"
    ].copy()
    all_tested.to_csv(tables / "go_bp_enrichment_all_tested.csv", index=False)
    significant = all_tested.loc[all_tested["FDR_BH_within_community"] < 0.05].copy()
    significant.to_csv(tables / "go_bp_enrichment_significant.csv", index=False)
    top = significant.groupby("Community_ID", group_keys=False).head(3).copy()
    top.to_csv(tables / "go_bp_enrichment_top3_per_community.csv", index=False)

    rows_summary = []
    for row in base.sort_values("Community_ID").itertuples(index=False):
        community = int(row.Community_ID)
        members = membership.loc[membership["Community_ID"] == community]
        sig = significant.loc[significant["Community_ID"] == community]
        best = sig.head(3).to_dict(orient="records")
        record = {
            "Community_ID": community,
            "Nodes": int(row.Nodes),
            "Internal_edges": int(row.Internal_edges),
            "Annotated_network_genes": int(sum(bool(gene_terms.get(gene, set())) for gene in members["Gene_Symbol"].astype(str))),
            "Significant_GO_BP_terms": int(len(sig)),
        }
        for index in range(3):
            term = best[index] if index < len(best) else {}
            record[f"Top{index + 1}_GO_ID"] = term.get("GO_ID", pd.NA)
            record[f"Top{index + 1}_GO_BP_term"] = term.get("GO_term", pd.NA)
            record[f"Top{index + 1}_FDR"] = term.get("FDR_BH_within_community", pd.NA)
            record[f"Top{index + 1}_gene_ratio"] = term.get("Gene_ratio", pd.NA)
        rows_summary.append(record)
    community = pd.DataFrame(rows_summary)
    community.to_csv(tables / "community_functional_summary.csv", index=False, na_rep="NA")
    community.to_csv(tables / "community_functional_summary.tsv", sep="\t", index=False, na_rep="NA")

    lines = [
        "# Community functional summary",
        "",
        "All terms shown pass within-community BH FDR < 0.05. Empty cells indicate that no significant GO BP term was recovered.",
        "",
        "| Community | Nodes | Annotated genes | Significant BP terms | Top enriched BP terms |",
        "|---:|---:|---:|---:|---|",
    ]
    for row in community.itertuples(index=False):
        terms = [
            getattr(row, f"Top{index}_GO_BP_term")
            for index in range(1, 4)
            if pd.notna(getattr(row, f"Top{index}_GO_BP_term"))
        ]
        lines.append(
            f"| {row.Community_ID} | {row.Nodes} | {row.Annotated_network_genes} | {row.Significant_GO_BP_terms} | {'; '.join(terms) or '-'} |"
        )
    (docs / "COMMUNITY_FUNCTIONAL_TABLE.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print({"background_nodes": background_size, "significant_bp_rows": len(significant), "gaf_evidence_rows": evidence_rows})


if __name__ == "__main__":
    main()
