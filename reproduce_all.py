"""Check the numerical supplement and reproduce the archived statistics offline."""
import csv
import hashlib
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

def main():
    manifest = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    if len(manifest) != 68:
        raise ValueError("Expected 68 numerical supplement files")
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        for line in manifest:
            expected, name = line.split("  ", 1)
            path = ROOT / name
            if path.parent != ROOT / "source-data" or path.is_symlink():
                raise ValueError(name)
            if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError("Checksum mismatch for " + name)
            shutil.copyfile(path, dest / path.name)
        cohort = rows(dest / "Selection.csv")
        counts = (len(cohort), sum(r["evaluation"] == "1" for r in cohort),
                  sum(r["known_pocket_status"] == "ready" for r in cohort))
        if counts != (1515, 1512, 1396):
            raise ValueError(counts)
        print("Selected, evaluated, known pocket:", counts, flush=True)
        before = rows(dest / "Effects.csv")
        for script in ("reproduce", "compare", "check_rmsd", "check_torsions", "transitions","check","ligand","sensitivity","crossed","verify_revision"):
            subprocess.run([sys.executable, "-B", script + ".py"], cwd=dest, check=True)
        after = rows(dest / "Effects.csv")
        if len(before) != 32 or len(after) != 32:
            raise ValueError("Expected 32 effect rows")
        for a, b in zip(before, after):
            if a.keys() != b.keys():
                raise ValueError("Effect columns differ")
            for k in a:
                if a[k] != b[k] and not math.isclose(float(a[k]), float(b[k]), abs_tol=1e-8, rel_tol=0):
                    raise ValueError((k, a[k], b[k]))
        for filename in ('ligand.csv','sensitivity.csv','crossed.csv','failures.csv'):
            ref=rows(ROOT/'source-data'/filename)
            got=rows(dest/filename)
            if len(ref)!=len(got):raise ValueError(filename)
            for r,z in zip(ref,got):
                if r.keys()!=z.keys():raise ValueError(filename)
                for k in r:
                    if r[k]!=z[k] and not math.isclose(float(r[k]),float(z[k]),rel_tol=0,abs_tol=1e-8):raise ValueError((filename,k,r[k],z[k]))
        print("PASS: 68 files, 10 scripts, 32 effect rows.")

if __name__ == "__main__":
    main()
