# Reproduce the R6 results

## V6 verification

Run python reproduce_all.py from the repository or kit root with NumPy installed. It checks the full numerical manifest and runs verify_v6.py in a temporary directory. Stand-alone GNINA 32/132 uses exhaustiveness 32 and exports at most 132 poses per attempt. The protocol and checksums are in source-data/PROTOCOL.json. The 4,188 rows of source-data/GNINA-ALL-4188.csv include the original 1,396 cases from comparators/pocket.csv. The latter also supplies the single Matcha run. Table S2 uses TRUBA CPU timings. The 20261201 GNINA seed has the same per-case Top1 and minimum RMSDs and exported counts as the corresponding MN5 run in Table S16. They have separate clocks. Figure S5 retains its original single-seed design.

For an independent check of all 14 Table 1 outcome rows and all 56 cells of the torsion summary, run python analysis.py. The time check requires the v2.2 reader addendum and reads ten rows. Run python r4-checks/table1_time.py. Run python figures.py with Matplotlib installed to produce the eight numerical plots. In a working copy of source-data, run python draw_main.py and python draw_torsions.py for the manuscript versions of Figure 1, the earlier paired-outcome panel and Figures S2 and S4.

The additional GNINA data include native ranking, RMSD, physical checks, per-attempt timing and output hashes. They support numerical reanalysis. The raw stand-alone GNINA pose library is separate. The CPU deadline evidence and the three core pose archives are unchanged.

## Reader addendum

Use [the setup guide](r4-checks/READ-FIRST.md) with the Zenodo kit. The [10GW control](r4-checks/CONTROL.md) includes all four combinations of polar hydrogen coordinates and grid centers. Its recorded scores can be inspected without the executable. Repeating the CNN calculation requires the archived replication binary and separately obtained model assets.

## Public numerical check

A fresh clone of the release and Python 3.12.10 with NumPy 2.5.5 suffice. In the checkout, run these commands.

~~~sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce_all.py
~~~

On Windows use .venv\Scripts\python.exe in place of python after creating the environment. Run without -O. All 100 source-data entries are verified before the scripts work on temporary copies. The runner checks 32 effect rows and the new sensitivity and failure tables. It does not rerun docking. With just the release ZIP, extract it and follow README.txt and Table-S15-guide.txt in a scratch directory.

## Additional checks

| Question | Inputs and commands | Expected evidence |
|---|---|---|
| What did KITE3 and KITE-GA add? | Run kite_contributions.py in an extracted copy. See Table-S15-guide.txt. | S15. Compare masks 6 and 15 over 4,188 paired attempts. Joint success increased from 2,480 to 2,580. |
| Can the error split be reconstructed? | Run verify_revision.py in an extracted copy of Source-Data.zip | Tables S9, S11 and S12. 1,030 ranking and 454 sampling misses at 2 Å. |
| Does the result depend on repeated ligands? | Run sensitivity.py and crossed.py | S10 and the 927-case subset. Crossed intervals for both paired gains include zero on that subset. |
| Is the SAM sign conflict reproducible without KITE? | Run upstream.py alongside sam-query.json and upstream.csv using the separate versions in README.txt | 108 center records, two distinct starting geometries across 18 cases. 18 sulfur conflicts, zero among 90 carbon centers. |
| Are the data archives intact? | In the Zenodo data directory check SHA256SUMS.txt. Unpack Reproduction-kit.zip, F_Bench.zip and KITE2-native-control-r3.zip. Follow RUNBOOK.md. | The panel rebuild, pose hashes, counts, numerical tables and regenerated plots. |
| Can I remeasure the pose budget? | From the kit root, with truth extracted, run python source-data/caps.py and python source-data/rank_comparison.py. Both read the original pose ZIPs and write separate files at the root. | 16,752 capped records and 4,093 paired rankings. Use Python 3.12 with RDKit 2025.09.4 or the separately tested 2026.09.1. |
| Can I rerun the programs? | Request the software record and read START-HERE-PAPER-R4.txt. Keep third-party environments separate. | Compare by case, seed, generator mask and method. Track missing returns, coordinate hashes, first hits, joint hits and resource settings. |

The archived pose check covers CPU, MN5 and Apex+ rankings. Comparator outcome tables are not complete archives of comparator poses. Regenerating the full study also needs authorized reference collections, unchanged upstream structures, software and weights. R4 preserves the observed failures. The diagnostic SAM intervention is separate from the original campaigns. The paired pilot covers 9BKS and 9PRG only. A new trial on a different GPU can change pose order or coordinates. Report the complete attempted denominator and keep the original measurements separate.

The [Zenodo data record](https://doi.org/10.5281/zenodo.25252652) is public. The [KITE Apex and Apex+ source](https://github.com/zduzgun/kite-suite/tree/main/apex) is available under Apache-2.0 for the author’s code. Third-party software, weights and data retain their own terms. The [software archive](https://doi.org/10.5281/zenodo.25163148) is open. Its additional Apache-2.0 grant covers the author’s archived KITE executables. See the [download and replay guide](PUBLIC-REPLAY.md) for checksums, setup and historical licensing notes. The numerical checks here run without the executables.

## Graphical abstract update

Run python graphical-abstract/verify.py in the updated main branch. For the original V6 tag, use the [separate download](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Graphical-abstract-V6.zip) and follow its README. The archived TOC-BANDS.csv describes the earlier paired-outcome panel. The revised graphic reports pool and Top1 success. The original numerical supplement is unchanged.
