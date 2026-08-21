from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from common import adjusted_rand_index, bh_adjust, canonicalize_partition  # noqa: E402


class CoreTests(unittest.TestCase):
    def test_bh_adjust_is_monotone_in_rank_order(self) -> None:
        values = [0.04, 0.001, 0.02, 0.5]
        adjusted = bh_adjust(values)
        ordered = sorted(range(len(values)), key=values.__getitem__)
        self.assertEqual([adjusted[i] for i in ordered], sorted(adjusted[i] for i in ordered))

    def test_partition_labels_are_canonical(self) -> None:
        result = canonicalize_partition({"c": 8, "a": 4, "b": 4})
        self.assertEqual(result, {"a": 0, "b": 0, "c": 1})

    def test_adjusted_rand_identity(self) -> None:
        self.assertEqual(adjusted_rand_index([0, 0, 1], [4, 4, 8]), 1.0)

    def test_example_outputs_match_documented_counts(self) -> None:
        summary_path = ROOT / "runs/example/intermediate/network_construction_summary.json"
        self.assertTrue(summary_path.is_file(), "Run `make example` before the test suite")
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        self.assertEqual(summary["primary_lcc_nodes"], 12)
        self.assertEqual(summary["primary_lcc_unique_edges"], 19)
        self.assertEqual(summary["physical_only_sensitivity_unique_edges"], 18)
        priorities = pd.read_csv(ROOT / "runs/example/tables/biologically_prioritized_candidates.tsv", sep="\t")
        self.assertEqual(len(priorities), 1)

    def test_validator_succeeds_for_example(self) -> None:
        result = subprocess.run(
            [sys.executable, "scripts/validate_run.py", "--run-dir", "runs/example"],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
