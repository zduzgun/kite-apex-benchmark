# KITE Apex and Apex+ · F_Bench

**How often does a docking search find a near-native pose that the scoring function fails to rank first?** In 1,030 of 1,484 first-pose misses with standard Apex (69.4%), the candidate pool already contained a pose within 2 Å of the crystal pose.

[Download the numerical supplement](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.13/Source-Data.zip) · [File guide](source-data/README.txt) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS)

This repository accompanies *Complementary Pose Sampling and Ranking in Protein–Ligand Docking with KITE Apex and Apex+* by Zekeriya Düzgün, Giresun University. It contains the F_Bench records and Python code for reanalysis. The release version identifies the dataset. The original docking executables, network weights, input structures and full pose archives are outside this distribution.

## What was measured

The [selection manifest](source-data/Selection.csv) lists 1,515 complexes. Three failed graph validation, leaving 1,512 for the evaluation without a pocket box. Of these, 1,396 had prepared known-pocket inputs. Three seeds per complex gave 4,188 attempts per method. These are repeated observations on the same complexes.

| Known-pocket redocking | Apex | Apex+ | Paired change in percentage points (95% interval) |
|---|---:|---:|---:|
| First pose within 2 Å | 2,704 (64.57%) | 2,835 (67.69%) | +3.13 (1.74 to 4.54) |
| First pose within 2 Å and passing 22 PoseBusters checks | 2,580 (61.60%) | 2,718 (64.90%) | +3.30 (1.92 to 4.67) |

[Apex](source-data/MN5.csv) pools candidates from KITE3, KITE-GA, QVina2.1 and GNINA. Three GNINA networks rank the poses. The 15 nonempty combinations of those generators account for 62,820 runs. Apex+ also accepts candidates from a separate KITE2 installation. The two complete implementations used different computing arrangements.

In a separate [replay](source-data/Masked.csv), removing KITE2 candidates preserved all remaining scores. Keeping KITE2 candidates increased first-pose recovery by 4.42 percentage points across 4,093 returned rankings. The other 95 attempts had no ranking. The full comparison above includes them. See [paired estimates](source-data/Effects.csv) for all denominators.

The known-pocket comparisons use the ligand-bound receptor and a search box derived from the crystal ligand. The blind and co-folding comparisons use different inputs. The archived development subsets and similarity strata are identified in the selection and sensitivity analyses. These records measure pose recovery, not experimental binding affinity.

## Reproduce the analyses

Use Python 3.11 or later with NumPy. The release was checked under Python 3.12.10 with NumPy 2.5.5. No GPU or network connection is needed once dependencies are installed. From the repository root, run the following commands in a Python environment.

```sh
python -m pip install -r requirements.txt
python reproduce_all.py
```

On Windows, use `py -3` in place of `python` if needed. The runner checks the SHA-256 manifest, copies the data to a temporary directory, runs five scripts and compares the 32 recalculated effect rows with the archived estimates. It leaves the original files intact. To work from the release ZIP alone, extract it into an empty directory and follow README.txt. Direct execution of transitions.py rewrites derived files in that directory.

| Files | Contents |
|---|---|
| [Selection](source-data/Selection.csv) and [boxes](source-data/boxes.csv) | Inclusion decisions, cluster assignments, search centers and dimensions |
| [Generator combinations](source-data/MN5.csv) and [CPU](source-data/CPU.csv) | MN5 observations and paired TRUBA timings with a 240 s deadline |
| [Paired results](source-data/Matched-effects.csv) and [changes in outcomes](source-data/Transitions.csv) | Receptor-cluster bootstrap estimates and gains or losses |
| [Blind checks](source-data/Blind-checks.csv) and [torsion groups](source-data/TOC-torsion-success.csv) | Physical validity and performance by ligand flexibility |

## Recompute the main table and plots

The [v2026.12.13 release](https://github.com/zduzgun/kite-apex-benchmark/releases/tag/v2026.12.13) preserves the 42-file numerical supplement. This branch adds case-level comparator tables and two scripts. To reconstruct the 13 rows of Table 1 and plot the main outcomes from the repository root, use Python 3.12.

```sh
python -m pip install -r requirements-plots.txt
python figures.py
```

The script runs [analysis.py](analysis.py), verifies the Top1 and joint counts against the manuscript and writes results/endpoints.csv, results/by-torsions.csv, a PDF and eight PNGs. These are numerical reconstructions of selected panels. The charts use new layouts. See [comparator definitions](comparators/README.md) and [checksums](ANALYSIS-SHA256.txt).

The companion Zenodo deposit has reserved DOI `10.5281/zenodo.25160840`. **The deposit is still a draft.** It holds the frozen F_Bench input panel, separate crystal references and 5,419,911 pose records across the generator, Apex+ and paired CPU experiments. Its kit supports archive checks, masked ranking replay and RMSD and PoseBusters checks from SDF files. The separate docking engines, weights and full upstream preparation environments are outside the dataset. For academic access inquiries, contact zekeriya.duzgun@giresun.edu.tr and specify the platform and experiment.

## Versions and reuse

The known-pocket methods and paired CPU experiment describe standard Apex `1.0.0-alpha.5.standalone.1`. The later Windows and Linux build `1.0.0-alpha.5.standalone.4` is a separate software candidate. Its example tests do not replace the benchmark. Neither version is installed by the Python commands above.

Original numerical data and documentation are licensed under [CC BY 4.0](LICENSE-DATA.md). The Python analysis scripts are licensed under [MIT](LICENSE-CODE.txt). These grants do not cover the KITE engines, external software or model weights. Please cite the [dataset](CITATION.cff) and the original structures identified by their PDB accessions.
