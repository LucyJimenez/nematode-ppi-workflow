from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(value: object, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def hybrid_id(row: pd.Series, side: str) -> str:
    accession = row[f"UniProt_{side}"]
    if pd.notna(accession) and str(accession).strip():
        return str(accession).strip()
    return str(row[f"Gene_Symbol_{side}"]).strip()


def graph_from_edges(edges: pd.DataFrame) -> nx.Graph:
    frame = edges.copy()
    if "Hybrid_Node_ID_A" not in frame:
        frame["Hybrid_Node_ID_A"] = frame.apply(hybrid_id, axis=1, side="A")
        frame["Hybrid_Node_ID_B"] = frame.apply(hybrid_id, axis=1, side="B")
    return nx.from_pandas_edgelist(
        frame, "Hybrid_Node_ID_A", "Hybrid_Node_ID_B", create_using=nx.Graph
    )


def clean_symbol(value: object) -> str:
    return ("" if pd.isna(value) else str(value)).removeprefix("CELE_")


def normalize_gene_token(value: str) -> str:
    value = value.strip().removeprefix("CELE_")
    if value and value[-1:].islower() and any(char.isdigit() for char in value):
        return value[:-1]
    return value


def primary_accession(row: pd.Series, swiss_column: str, trembl_column: str) -> str | float:
    for column in (swiss_column, trembl_column):
        value = row[column]
        if pd.isna(value):
            continue
        for accession in str(value).split("|"):
            accession = accession.strip()
            if accession and accession != "-":
                return accession.upper()
    return np.nan


def build_orthogroup_mapping(
    candidates: pd.DataFrame, representatives: pd.DataFrame
) -> pd.DataFrame:
    tokens_by_wbgene: dict[str, set[str]] = {}
    for _, row in candidates.iterrows():
        wbgene = str(row["WBGeneID"]).strip()
        tokens = {
            normalize_gene_token(token) for token in str(row["Gene Names"]).split()
        }
        tokens.add(wbgene)
        tokens_by_wbgene.setdefault(wbgene, set()).update(tokens)
    accessions = (
        candidates.groupby("WBGeneID")["Entry"]
        .apply(lambda values: ";".join(sorted(set(map(str, values)))))
        .to_dict()
    )
    rows = []
    for row in representatives.itertuples(index=False):
        raw = str(row.orthoID)
        orthogroup = raw.split()[0]
        representative = raw.split("CAEELE|", 1)[-1].strip()
        identifiers = {
            str(row.geneID).strip(),
            representative,
            normalize_gene_token(str(row.geneID)),
            normalize_gene_token(representative),
        }
        matches = [
            wbgene
            for wbgene, tokens in tokens_by_wbgene.items()
            if identifiers & tokens
        ]
        mapped = matches[0] if len(matches) == 1 else ""
        rows.append(
            {
                "Orthogroup_ID": orthogroup,
                "C_elegans_representative": representative,
                "Recovered_gene_identifier": str(row.geneID),
                "Mapped_WBGeneID": mapped,
                "Mapped_UniProt_accessions": accessions.get(mapped, ""),
                "Mapping_status": (
                    "unique_link"
                    if len(matches) == 1
                    else "ambiguous_link"
                    if len(matches) > 1
                    else "not_linked"
                ),
                "Candidate_match_count": len(matches),
            }
        )
    return pd.DataFrame(rows).sort_values("Orthogroup_ID")


def canonicalize_partition(partition: dict[str, int]) -> dict[str, int]:
    groups: dict[int, set[str]] = defaultdict(set)
    for node, group in partition.items():
        groups[group].add(node)
    ordered = sorted(groups.values(), key=lambda nodes: (-len(nodes), min(map(str, nodes))))
    return {node: label for label, nodes in enumerate(ordered) for node in nodes}


def adjusted_rand_index(labels_a: list[int], labels_b: list[int]) -> float:
    if len(labels_a) != len(labels_b):
        raise ValueError("Label vectors must have equal length")
    total = len(labels_a)
    if total < 2:
        return 1.0
    contingency = Counter(zip(labels_a, labels_b))
    rows = Counter(labels_a)
    columns = Counter(labels_b)
    comb2 = lambda value: value * (value - 1) / 2
    sum_cells = sum(comb2(value) for value in contingency.values())
    sum_rows = sum(comb2(value) for value in rows.values())
    sum_columns = sum(comb2(value) for value in columns.values())
    total_pairs = comb2(total)
    expected = sum_rows * sum_columns / total_pairs
    maximum = 0.5 * (sum_rows + sum_columns)
    return 1.0 if math.isclose(maximum, expected) else (sum_cells - expected) / (maximum - expected)


def bh_adjust(values: list[float]) -> list[float]:
    if not values:
        return []
    order = sorted(range(len(values)), key=values.__getitem__)
    adjusted = [1.0] * len(values)
    previous = 1.0
    total = len(values)
    for reverse_rank, index in enumerate(reversed(order), start=1):
        rank = total - reverse_rank + 1
        current = min(previous, values[index] * total / rank)
        adjusted[index] = min(1.0, current)
        previous = current
    return adjusted


def parse_obo(path: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    current_id = current_name = None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line == "[Term]":
            if current_id and current_name:
                mapping[current_id] = current_name
            current_id = current_name = None
        elif line.startswith("id: GO:"):
            current_id = line[4:].strip()
        elif line.startswith("name: "):
            current_name = line[6:].strip()
    if current_id and current_name:
        mapping[current_id] = current_name
    return mapping


def parse_gaf(path: Path) -> tuple[dict[str, set[tuple[str, str]]], int]:
    annotations: dict[str, set[tuple[str, str]]] = defaultdict(set)
    evidence_rows = 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            gene, go_id, aspect = parts[2], parts[4], parts[8]
            if gene and go_id.startswith("GO:") and aspect in {"P", "F", "C"}:
                annotations[gene].add((go_id, aspect))
                evidence_rows += 1
    return annotations, evidence_rows
