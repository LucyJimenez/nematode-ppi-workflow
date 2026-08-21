from __future__ import annotations

import argparse
import shutil
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description="Remove generated contents from one explicitly named run directory.")
    parser.add_argument("--run-dir", required=True)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    target = (root / args.run_dir).resolve()
    runs = (root / "runs").resolve()
    if target == runs or runs not in target.parents:
        raise ValueError("The target must be a named directory inside runs/")
    if target.exists():
        shutil.rmtree(target)
        print(f"Removed generated run directory: {target.relative_to(root)}")


if __name__ == "__main__":
    main()
