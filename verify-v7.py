from pathlib import Path
import hashlib, subprocess, sys, tempfile, zipfile
archive=Path(__file__).resolve().with_name('F_Bench-V7-20261222.zip')
if hashlib.sha256(archive.read_bytes()).hexdigest()!='0e296295ae5c2864b78b0369b1a0ba65f0e9976d45d9fbd2fd8e05c776fea2f2':
    raise SystemExit('V7 archive does not match the release checksum')
with tempfile.TemporaryDirectory() as folder:
    with zipfile.ZipFile(archive) as z:
        z.extractall(folder)
    subprocess.run([sys.executable,'v7/verify.py'],cwd=folder,check=True)
