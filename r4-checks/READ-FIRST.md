# Reader checks for KITE Apex R6

Reader addendum v2.2 with the 10GW CNN control. See [the experiment](CONTROL.md) for the source of the score differences and commands to repeat the analysis. Use the timing script with the R6 kit. The 10GW control is unchanged from R4. Extract this directory as `r4-checks` in the study root. The unchanged SHA-256 manifests apply to the original files. These checks use no engine source. The timing data and this text follow the data record terms. The five checking programs use the kit's LICENSE-CODE.txt. The restricted software is still required for fresh docking and whole-receptor assessment.

From the study root verify the addendum files with

~~~sh
(cd r4-checks && sha256sum -c CHECKSUMS)
~~~

## Choose one entry point

* For the stand-alone GitHub checkout, follow its requirements.txt with Python 3.12.10 and NumPy 2.5.5.
* For the full Zenodo kit, start with START-HERE-PAPER-R4.txt and use the extracted requirements.txt with Python 3.12.10 and NumPy 2.3.5. Keep the other Python environments separate. Use a fresh working directory. Do not mix the checkout and the kit. The PoseBusters pin is 0.6.5.

If uv or unzip is unavailable, install uv from its official Astral distribution and use `python3 -m zipfile -e FILE.zip .` for ZIP extraction. Keep the three main pose ZIPs unopened. Do not run with Python optimization enabled.

## Check Table 1 elapsed times

From the kit root after extracting Reproduction-kit.zip, run

~~~sh
.analysis/bin/python r4-checks/table1_time.py
~~~

The check reads all ten timed rows, including the pooled GNINA 32/132 row. The additional file apex-plus-time.csv reports the 1,396 original attempts at seed 20261201. The archival key, case and status must match Masked.csv. The Apex+ duration includes failed attempts. The KITE2 generation clock is present for 1,365 cases. A blank field is missing time. This clock measures generation only and cannot establish standalone CNN throughput. The script checks the published median only for this control. In paired timing comparisons, preserve the hardware and clock boundaries.

The standard Apex row uses the 1,335 cases with all 15 generator masks on the original schedule for that seed. Filtering just mask 15 would retain 1,342 cases. Table 2 uses 1,244 cases with all masks on the original schedule for all three seeds. The corresponding accuracy calculations include 1,396 cases. Matcha and GNINA use docking_s in the timing check. For these rows using case_s gives the same rounded statistics.

## CPU-only conversion for standard Apex

On Linux x86-64 the following optional route avoids downloading the CUDA 13 environment for CPU-only analysis. It requires curl or equivalent network access through uv to the pinned public PyTorch wheel. The installer checks the four converted assets against software/upstream.json. Use the full KITE2 setup for Apex+.

~~~sh
uv venv --python 3.11.17 .cpu-convert
uv pip install --python .cpu-convert/bin/python --no-deps -r r4-checks/cpu-requirements.txt
.cpu-convert/bin/python software/assets.py --download
.analysis/bin/python software/rerun.py cpu --case 10GW --out cpu-example --run --evaluate
~~~

The bundled launcher reads inputs/CASE. To test raw preparation as the actual starting point after generating prep-10GW, create a new study view. This uses no replacement of the archive.

~~~sh
diff -rq prep-10GW/inputs/10GW inputs/10GW
mkdir raw-example
mkdir raw-example/inputs
ln -s "$PWD/prep-10GW/inputs/10GW" raw-example/inputs/10GW
for p in software F_Bench truth evaluate.py mapping.py dock22.py .analysis paper-r4 comparators
do
  ln -s "$PWD/$p" "raw-example/$p"
done
(cd raw-example && .analysis/bin/python software/rerun.py cpu --case 10GW --out fresh --run --evaluate)
~~~

Stop on a failed comparison. For cases with variable modeled atom coordinates, label runs from historical repaired coordinates separately. Keep an audit of which coordinates were used. A raw preparation mismatch is a diagnostic observation.

## Rebuild and score whole-receptor cases

The distributed s4/blind.py writes **blind-rebuilt2**. Use this name throughout section 2 of START-HERE-r4.txt. Run the full raw selection first. In a new root where blind-rebuilt2 does not exist, run

~~~sh
.prep/bin/python s4/blind.py
.analysis/bin/python s4/verify.py --inputs rebuilt-inputs --extra blind-rebuilt2
~~~

The second command is for the full repaired input tree. For the pinned alternative use `--inputs pinned/inputs`. Do not claim a successful rebuild based only on checks of the supplied extra/ tree. The original program still reads software/blind/extra. To run with verified regenerated files use a separate study copy as specified by the original guide.

For fresh DiffDock-L receipts from s4/comparators.py use the following command. Substitute the actual case and seed. The program selects the whole receptor by case, including the 116 cases outside the pocket panel, verifies input digests, collects ten submitted ranks and uses the distributed assessment function.

~~~sh
.analysis/bin/python r4-checks/grade_blind.py external-results/diffdock/9BKS/20261202/receipt.json
~~~

The grading command requires the original s4/comparators.py receipt with its command and file hashes. A missing rank-one mapping produces unmapped_top1 and a null joint field. An incomplete pool produces partial_pool_mapping. Both return exit code 2 and require review. Do not substitute an input ligand for a prediction. Keep failed receipts in the denominator. A missing evaluation requires investigation. New runs on different hardware can change ordering or endpoint classifications. The archived tables and fresh trial results must be reported separately.

## Small whole-receptor preparation check

The optional launchers subset.py and prepare_blind.py adapt the supplied
paper-r4/subset.py and s4/blind.py for named output paths. They use the
existing compiled modules and do not change the originals. After the
selection filter and unpacking the software, run from the study root

~~~sh
.selection/bin/python r4-checks/subset.py 11GN --out geo-11GN.jsonl
.prep/bin/python r4-checks/prepare_blind.py --case 11GN --geo geo-11GN.jsonl --out one-blind
~~~

Check one-blind/comparison.csv for five matching digests. This is a
preparation test only. Use a new output name for another batch. A fetch
failure leaves a .partial file. Preserve it for diagnosis, resolve the
input problem, and rerun the same batch with a new output name. Never
substitute a partial file for a completed batch. For the full run omit
--case and --geo, provide selection/geom.jsonl from the full geometry
stage, and use --out blind-rebuilt to align with the earlier guide.

## Earlier notes

For the 14 December R4 records read these corrections before START-HERE-PAPER-R4.txt,
then START-HERE-r4.txt, then START-HERE-r3.txt. The original data manifest covers ten files. The addendum has its own checksums. The software validation table is validation-r3.tsv.
Use the original Boltz2-MSA-1346.tar.xz from the data record. Earlier notes
on unavailable alignments predate that file. Keep Python, wheel and model
caches separate from the 23 delivered files. The reader checks bundle is
additional and is outside the original manifests.
