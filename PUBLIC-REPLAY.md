# Replaying the Apex benchmark from public files

Use the [R6 data](https://doi.org/10.5281/zenodo.25252652) with the [replication software](https://doi.org/10.5281/zenodo.25163148). No login or access request is needed. Start in an empty Linux x86-64 directory with Python 3.11 or newer, uv, tar and coreutils. Keep the repository outside the analysis directory.

## 1. Download and verify

From the repository root run the following commands. The two deposits contain 26 files totalling 2,771,166,573 bytes before extraction. Allow extra disk space for uncompressed alignments, environments and generated files.

```bash
set -e
python3 public_download.py replay
python3 public_download.py --verify-only replay
cd replay
sha256sum -c SHA256SUMS.txt
sha256sum -c SHA256SUMS-PAPER-R4.txt
for name in Reproduction-kit.zip F_Bench.zip KITE2-native-control-r3.zip Apex-R4-checks-v2.2.zip
do
    python3 -m zipfile -e "$name" .
done
```

The downloader checks sizes and SHA-256 against [apex-files.tsv](apex-files.tsv). It skips valid files and stops on a mismatch. You can also download the two records manually into the same directory and use `--verify-only`. Leave the three pose ZIPs intact.

## 2. Recalculate the published analyses

```bash
uv venv --python 3.12.10 .analysis
uv pip install --python .analysis/bin/python -r requirements.txt
.analysis/bin/python reproduce_all.py
.analysis/bin/python rebuild.py --all
.analysis/bin/python native/verify-native.py
```

The first two commands after installation check the source tables, paired analyses, F_Bench selection and archived rankings. In the three pose archives expect 69,800 attempts, 69,648 rankings and 5,419,911 poses. The native control is separate. Read RUNBOOK.md for denominators. Rebuilding from archived outcomes does not generate new predictions.

## 3. Verify the inputs for new runs

```bash
for name in KITE-Academic-20261213-r3.tar.gz KITE-Academic-supplement-20261214-r4.tar.gz Apex-replay-paper-R4.tar.gz
do
    tar xzf "$name"
done
(cd software && sha256sum -c FILES.sha256)
(cd paper-r4 && sha256sum -c FILES.sha256)
tar xJf Boltz2-MSA-1346.tar.xz
(cd frozen && sha256sum -c FILES.sha256)
python3 F_Bench/tools/fbench.py extract-inputs --all --out inputs
python3 F_Bench/tools/fbench.py extract-references --all --out truth
.analysis/bin/python s4/verify.py --require-msa
```

Expect 1,396 pocket cases, 116 additional cases and 1,346 distinct alignment files. There are 2,096 protein references across 1,512 input specifications. An input can have more than one reference.

## 4. Test a fresh CPU run

Install the dependencies for model conversion in a separate environment. This CPU setup covers the four converted assets for the Apex example. For Apex+ and KITE2, use the full runtime instructions supplied in the software record instead.

```bash
uv venv --python 3.11.17 .conversion
uv pip install --python .conversion/bin/python --torch-backend=cpu torch==2.14.1 numpy==1.26.4 protobuf==5.29.6
.conversion/bin/python software/assets.py --download
.analysis/bin/python poses.py CPU --case 10GW --out archived-10GW.sdf
.analysis/bin/python evaluate.py 10GW archived-10GW.sdf --pool > archived-10GW.json
.analysis/bin/python software/rerun.py cpu --case 10GW --cores 0,2,4,6 --run --evaluate
```

Choose four allowed core IDs for your machine. Compare the JSON with `runs/cpu/10GW/20261201/0/evaluation.json`. The archived first pose has RMSD 1.898968 Å and passes PB22. Check pose identity and order separately from floating-point CNN scores. For another trial, use a separate output directory. Keep the original tables untouched.

Read START-HERE-PAPER-R4.txt, START-HERE-r3.txt and START-HERE-r4.txt for raw structure acquisition, the CUDA matrix, Apex+, blind docking and external comparators. These require additional downloads, compatible hardware and upstream software. A successful CPU trial only checks that trial. The files in the R6 data deposit take precedence over older references to earlier datasets.

## Licensing

On 16 December 2026 the author made the software record public and granted Apache-2.0 for the author-controlled KITE software and binaries. Older academic-only and access notices in the preserved archives and checksummed reader notes do not limit that grant. The historic file names and bytes remain unchanged. Follow the separate terms of third-party software, model parameters and data. See the [software deposit](https://doi.org/10.5281/zenodo.25163148) and [third-party notices](THIRD_PARTY_NOTICES.md).
