from __future__ import annotations

import argparse
import re
from pathlib import Path


TEXT_SUFFIXES = {".cff", ".csv", ".json", ".md", ".py", ".tsv", ".txt", ".yml", ".yaml"}
PRIVATE_PATH = re.compile(r"/(Users|home)/[^/]+/")
SECRET_PATTERNS = {
    "private key": re.compile(r"BEGIN (RSA |EC |OPENSSH )?PRIVATE KEY"),
    "GitHub token": re.compile(r"gh[pousr]_[A-Za-z0-9]{20,}"),
    "AWS access key": re.compile(r"AKIA[0-9A-Z]{16}"),
}


def main() -> None:
    parser = argparse.ArgumentParser(description="Check repository portability and common credential patterns.")
    parser.add_argument("--root", default=".")
    args = parser.parse_args()
    root = Path(args.root).resolve()
    problems: list[str] = []
    for path in sorted(root.rglob("*")):
        if not path.is_file() or ".git" in path.parts or ".venv" in path.parts or "__pycache__" in path.parts:
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES and path.name not in {"Makefile", ".gitignore"}:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        relative = path.relative_to(root)
        if PRIVATE_PATH.search(text):
            problems.append(f"personal filesystem path: {relative}")
        for label, pattern in SECRET_PATTERNS.items():
            if pattern.search(text):
                problems.append(f"{label}: {relative}")
    if problems:
        raise SystemExit("\n".join(problems))
    print("Repository portability and credential-pattern checks passed.")


if __name__ == "__main__":
    main()
