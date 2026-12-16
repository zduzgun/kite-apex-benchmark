"""Fetch the two public Apex deposits, or verify an existing directory. Python 3.11+."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile
from urllib.parse import quote
from urllib.request import urlopen


def check(path, size, digest):
    if path.stat().st_size != size:
        raise ValueError(f"Size mismatch: {path}")
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    manifest = Path(__file__).with_name("apex-files.tsv")
    with manifest.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 26 or len({r["file"] for r in rows}) != 26:
        raise ValueError("Expected 26 unique names")
    if not args.verify_only:
        args.directory.mkdir(parents=True, exist_ok=True)
    for row in rows:
        record, name = row["record"], row["file"]
        if record not in {"25163148", "25252652"} or Path(name).name != name:
            raise ValueError("Unrecognized record or filename")
        target = args.directory / name
        size, digest = int(row["bytes"]), row["sha256"]
        if not target.exists() and not args.verify_only:
            url = f"https://zenodo.org/records/{record}/files/{quote(name)}?download=1"
            with tempfile.TemporaryDirectory(dir=args.directory) as tmp:
                staged = Path(tmp) / name
                with urlopen(url, timeout=180) as response, staged.open("xb") as out:
                    shutil.copyfileobj(response, out, 1024 * 1024)
                check(staged, size, digest)
                staged.rename(target)
        else:
            check(target, size, digest)
        print("OK", record, name, flush=True)


if __name__ == "__main__":
    main()
