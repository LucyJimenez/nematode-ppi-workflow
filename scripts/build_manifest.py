from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from common import sha256


def main() -> None:
    parser = argparse.ArgumentParser(description="Create a SHA-256 manifest for tracked project files.")
    parser.add_argument("--root", default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", default="MANIFEST.tsv")
    args = parser.parse_args()
    root = Path(args.root).resolve()
    output = root / args.output
    excluded_parts = {".git", ".venv", "__pycache__", ".pytest_cache", "runs"}
    rows = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path == output or excluded_parts.intersection(path.parts):
            continue
        rows.append({"path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": sha256(path)})
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False)
    print(f"Wrote {output} with {len(rows)} entries")


if __name__ == "__main__":
    main()
