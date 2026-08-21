from __future__ import annotations

import argparse
import gzip
import json
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from common import sha256


ROOT = Path(__file__).resolve().parents[1]


def extract(download: Path, resource: dict[str, str], output: Path) -> None:
    archive = resource["archive"]
    if archive == "none":
        shutil.copyfile(download, output)
    elif archive == "gzip":
        with gzip.open(download, "rb") as source, output.open("wb") as target:
            shutil.copyfileobj(source, target)
    elif archive == "zip":
        with zipfile.ZipFile(download) as source:
            candidates = [name for name in source.namelist() if Path(name).name == resource["member_basename"]]
            if len(candidates) != 1:
                raise ValueError(f"Expected one archive member named {resource['member_basename']}")
            with source.open(candidates[0]) as member, output.open("wb") as target:
                shutil.copyfileobj(member, target)
    else:
        raise ValueError(f"Unsupported archive type: {archive}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Download checksum-locked public reference files.")
    parser.add_argument("--spec", default="reference/public_downloads.json")
    parser.add_argument("--output-dir", default="data/private/reference")
    parser.add_argument("--list", action="store_true", help="List resources without downloading")
    args = parser.parse_args()
    spec_path = Path(args.spec)
    if not spec_path.is_absolute():
        spec_path = ROOT / spec_path
    resources = json.loads(spec_path.read_text(encoding="utf-8"))["resources"]
    if args.list:
        for resource in resources:
            print(f"{resource['name']}\t{resource['output']}\t{resource['url']}")
        return
    output_dir = Path(args.output_dir)
    if not output_dir.is_absolute():
        output_dir = ROOT / output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    for resource in resources:
        output = output_dir / resource["output"]
        with tempfile.TemporaryDirectory(prefix="nematode-ppi-download-") as temporary:
            download = Path(temporary) / "download"
            request = urllib.request.Request(resource["url"], headers={"User-Agent": "nematode-ppi-workflow/1"})
            with urllib.request.urlopen(request) as response, download.open("wb") as target:
                shutil.copyfileobj(response, target)
            extract(download, resource, output)
        observed = sha256(output)
        if observed != resource["sha256"]:
            output.unlink(missing_ok=True)
            raise ValueError(
                f"SHA-256 mismatch for {resource['name']}: expected {resource['sha256']}, observed {observed}"
            )
        print(f"Verified {resource['name']}: {output.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
