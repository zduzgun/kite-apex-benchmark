# Graphical abstract data

Each method has 1,396 known-pocket F_Bench complexes and three matched random seeds (20261201, 20261202 and 20261203). The 4,188 attempts per method include failures. The table gives rates over all attempts, equivalent to the mean of the unrounded rates for the three seeds. Computing budgets differed. The separate four-core 240 s experiment is not part of this table.

- paired.csv contains one row per complex and seed. Pool success requires at least one returned pose with symmetry-corrected heavy-atom RMSD ≤2 Å in the receptor frame. Top1 applies this criterion to the first-ranked pose. Neither measure requires a PoseBusters pass.
- rates.csv reports counts by method and seed and for all seeds combined.
- vs-GNINA.csv gives the paired discordant counts and percentage-point differences relative to stand-alone GNINA 1.3.3 (exhaustiveness 32, up to 132 poses).
- plus.csv records the separate Apex+ pool audit using archived ranked poses and F_Bench references. The scan stopped at the first hit and does not yield a minimum RMSD distribution. The 95 attempts without a ranking count as failures for both measures. The unmatched pose at rank 70 for 28IT, seed 20261203, had a relaxed atom-assignment lower bound of 6.493 Å and could not meet the threshold.

Standard Apex uses MN5.csv mask 15. GNINA uses GNINA-ALL-4188.csv. The Apex+ pool rate was derived from archived poses separately. The last row reports stand-alone GNINA. The GNINA search inside Apex and the three GNINA networks that rank the pool play separate roles.

## Check the numbers

From the repository root run python graphical-abstract/verify.py. For the standalone download, extract the graphical archive and Source-Data.zip, then run python graphical-abstract/verify.py path/to/extracted/source-data with the directory containing MN5.csv. Python 3.10 or later suffices. The script checks archived hit flags and tabulated differences. It does not redo docking or remeasure the SDF files.

[Zenodo V6](https://zenodo.org/records/25252652) provides ApexPlus-poses.zip and the evaluation references in F_Bench.zip. The first-pose RMSDs for all 4,093 rankings agreed with V6 within 0.00001 Å. 83 E_NO_VALID_SAMPLE and 12 E_RES_NUMBERING outcomes account for the remaining 95 attempts.

OpenAI Codex generated the schematic and formatted the results in Python. The ligand and pocket are illustrative.

The author thanks the Barcelona Supercomputing Center (MareNostrum 5) and TÜBİTAK ULAKBİM (TRUBA) for computing resources, Google for complimentary access to Antigravity Ultra during software development and Anthropic for complimentary access to Claude. The study received no dedicated project funding.

Zekeriya Düzgün, Giresun University. Original data and documentation are available under CC BY 4.0. The verification script uses the repository MIT license. This supplement accompanies the archived V6 data without modifying Source-Data.zip.
