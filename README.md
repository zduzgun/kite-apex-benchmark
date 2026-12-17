# KITE Apex and Apex+ · F_Bench

**How often does a docking search find a near-native pose that the scoring function fails to rank first?** In 1,030 of 1,484 first-pose misses with standard Apex (69.4%), the candidate pool already contained a pose within 2 Å of the crystal pose.

[Docking source](https://github.com/zduzgun/kite-suite/tree/main/apex) · [Download the numerical supplement](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Source-Data.zip) · [File guide](source-data/README.txt) · [Citation](CITATION.cff) · [Checksums](SHA256SUMS)

This repository accompanies *Complementary Pose Sampling Reveals a Ranking Bottleneck in Protein–Ligand Docking with KITE Apex and Apex+* by Zekeriya Düzgün, Giresun University. It contains the F_Bench records and Python code for reanalysis. The release version identifies the dataset. This public repository includes 18 SAM query records for the geometry audit. Docking engines, trained weights, prepared receptors and pose libraries are separate.

## Graphical abstract · 16 December 2026

[![Known-pocket success rates for Apex, Apex+ and GNINA](graphical-abstract/Graphical-abstract.png)](graphical-abstract/Graphical-abstract.pdf)

[Download the graphic, data and verification script](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Graphical-abstract-V6.zip) · [SHA-256](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Graphical-abstract-V6.zip.sha256)

[Counts by seed](graphical-abstract/rates.csv) · [Paired comparisons](graphical-abstract/vs-GNINA.csv) · [Verification guide](graphical-abstract/README.md)

Across 4,188 attempts per method, a near-native pose appeared in 3,734 pools for Apex (89.16%), 3,839 for Apex+ (91.67%) and 3,718 for stand-alone GNINA 32/132 (88.78%). Apex+ exceeded GNINA by 2.89 percentage points for pool success and 5.75 points for Top1. Both measures use heavy-atom RMSD ≤2 Å without a PoseBusters requirement. The 95 missing Apex+ rankings count as failures. Computing budgets differed.

OpenAI Codex generated the schematic and formatted the results in Python. The ligand and pocket are illustrative.

## How Apex and Apex+ rank poses

[![Scheme 1. Apex+ runs KITE2 first and adds its accepted poses last.](scheme-1/Scheme-1.png)](scheme-1/Scheme-1.pdf)

**Scheme 1. Pose generation and ranking in KITE Apex and Apex+.** Apex and Apex+ use four built-in generators to search the same pocket. Apex+ first runs KITE2 externally. If KITE2 fails or no pose passes its chemical filters, Apex+ stops without a ranking. Otherwise, Apex+ appends the accepted KITE2 poses to the pool after the four searches. All three GNINA networks score every pooled pose, including duplicates from different generators.

Poses are ranked by decreasing mean probability across the three networks. Exact ties retain the original pool order.

[Download Scheme 1 (PDF)](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Scheme-1.pdf) · [SHA-256](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Scheme-1.pdf.sha256) · [V6 dataset](https://zenodo.org/records/25252652) · [All versions](https://doi.org/10.5281/zenodo.25160839)

## Three matched seeds in V6

[Zenodo data](https://zenodo.org/records/25252652) · [By seed](source-data/Table-S16-by-seed.csv) · [Paired contrasts](source-data/Table-S16-paired.csv) · [Reanalysis](source-data/verify_v6.py)

Each workflow used the same 1,396 prepared complexes at seeds 20261201, 20261202 and 20261203. The 4,188 attempts per method retain missing predictions as failures. A Top1 hit requires heavy-atom RMSD ≤2 Å for the first-ranked pose. Joint success also requires all 22 PoseBusters checks.

| Known-pocket workflow | Top1 | Joint |
|---|---:|---:|
| Apex+ | 2,835 (67.69%) | 2,718 (64.90%) |
| Standard Apex | 2,704 (64.57%) | 2,580 (61.60%) |
| Stand-alone GNINA 1.3.3 at 32/132 | 2,594 (61.94%) | 2,491 (59.48%) |
| DiffDock-Pocket RL++ | 2,430 (58.02%) | 2,316 (55.30%) |

The two additional GNINA runs extend the original run at seed 20261201. Count that first seed once. Apex+ had 566 gains and 325 losses against GNINA for Top1. The paired difference was 5.75 percentage points (95% receptor-cluster interval, 3.88 to 7.62). For joint success it was 5.42 points (3.51 to 7.33). The [restricted analysis](source-data/EARLY-GROUPS-EXCLUDED.csv) leaves 927 complexes after excluding the earlier groups. Its crossed interval for joint success includes zero. Hardware and computational budgets differed.

In a separate [four-core, 240-second experiment](source-data/Table-3.csv), standard Apex and stand-alone GNINA achieved joint success on 863 and 809 of 1,396 complexes, respectively. This CPU comparison used one attempt per complex. GNINA reached the deadline in 57 cases.

The [R5 archive](https://zenodo.org/records/25234285) preserves the earlier single-run GNINA comparison. The [software record](https://zenodo.org/records/25163148) provides the archived replication builds without an access request.

## Repeating the study

[Reader checks v2.2](https://github.com/zduzgun/kite-apex-benchmark/releases/download/v2026.12.15-r6/Apex-R4-checks-v2.2.zip) · [Setup and timings](r4-checks/READ-FIRST.md) · [CNN control](r4-checks/CONTROL.md) · [Recorded scores](r4-checks/cnn-check.csv)

The v2.2 addendum retains the R4 controls and updates the timing script for V6. For the Zenodo kit, extract the checks in the same study directory and read the setup notes first. To verify the ten Table 1 timing rows from this checkout, run `python r4-checks/table1_time.py` in the repository root.

In the 10GW replay, the same pose ranked first, but the full ranking changed. With the three CNNs fixed, restoring the historical polar hydrogen positions and grid centers brought the scores of all 133 matched poses within 0.00001 of their archived scores. This test excludes the ten KITE2 proposals that changed coordinates. It covers one complex and one seed.

## What the two KITE searches added in R5

[Table S15 guide](source-data/Table-S15-guide.txt) · [Paired outcomes](source-data/KITE-paired.csv) · [Coverage](source-data/KITE-pool-origin.csv) · [Analysis](source-data/kite_contributions.py)

Across 1,396 known pockets and three seeds per complex, the embedded QVina2.1 and GNINA searches sampled a near-native pose in 3,462 of 4,188 attempts. The four searches covered 3,734 attempts. Of the 272 additional hits, 168 came from KITE3 alone, 37 from KITE-GA alone and 67 from both. Only 74 of these 272 attempts placed a near-native pose first.

Across all attempts, requiring both a first pose within 2 Å and a pass on all 22 PoseBusters checks gave 244 gains and 144 losses, a net gain of 100 (2.39 percentage points). The exploratory comparison uses separately run generator combinations with a common ranking rule. Search budgets differ. R5 preserves the 68 original files and adds six files for this analysis.

## Earlier R4 analyses

[Candidate budgets](source-data/caps.csv) · [Crossed intervals](source-data/crossed.csv) · [SAM test](source-data/upstream.py) · [Paired pilot](source-data/pilot-ranking.csv) · [Reproduction guide](REPRODUCE.md)

The ranking share of misses was 69.41% with the full pool, 61.95% at nine candidates per generator and 27.42% at one. At 2 Å, moving from nine to all candidates gained 111 first-pose hits and lost 84. These are post hoc changes to archived pools, without a new search or a matched-compute experiment.

## What was measured

The [selection manifest](source-data/Selection.csv) lists 1,515 complexes. Three failed graph validation, leaving 1,512 for the evaluation without a pocket box. Of these, 1,396 had prepared known-pocket inputs. Three seeds per complex gave 4,188 attempts per method. These are repeated observations on the same complexes.

| Known-pocket redocking | Apex | Apex+ | Paired change in percentage points (95% interval) |
|---|---:|---:|---:|
| First pose within 2 Å | 2,704 (64.57%) | 2,835 (67.69%) | +3.13 (1.74 to 4.54) |
| First pose within 2 Å and passing 22 PoseBusters checks | 2,580 (61.60%) | 2,718 (64.90%) | +3.30 (1.92 to 4.67) |

The table resamples 923 receptor clusters. Independently resampling receptor clusters and ligand codes gave intervals of −0.06 to 6.01 points for first-pose recovery and 0.19 to 6.08 for joint success. In the 927 complexes outside both early groups the corresponding intervals included zero for both outcomes. This subset does not constitute an external validation.

The [15 nonempty combinations](source-data/MN5.csv) of KITE3, QVina2.1, GNINA and KITE-GA account for 62,820 runs. The two complete implementations used different computing arrangements.

In a separate [replay](source-data/Masked.csv), removing KITE2 candidates preserved all remaining scores. Keeping KITE2 candidates increased first-pose recovery by 4.42 percentage points across 4,093 returned rankings. The other 95 attempts had no ranking. The full comparison above includes them. See [paired estimates](source-data/Effects.csv) for all denominators.

The known-pocket comparisons use the ligand-bound receptor and a search box derived from the crystal ligand. The blind and co-folding comparisons use different inputs. The archived development subsets and similarity strata are identified in the selection and sensitivity analyses. These records measure pose recovery, not experimental binding affinity.

## Why 54 SAM attempts failed

The 18 complexes used two distinct starting geometries (17 + 1). The H100 diagnostic replay inverted sulfur geometry in 540/540 samples. Changing just the conflicting orientation constraint restored 537 accepted samples and at least one in every run. All original failures remain in the reported comparisons. The geometry-only audit uses Boltz 2.2.1 and RDKit without KITE, a GPU or weights. It does not perform docking. See [instructions](source-data/README.txt) and [measurements](source-data/upstream.csv).

## Reproduce the analyses

Use Python 3.11 or later with NumPy. The release was checked under Python 3.12.10 with NumPy 2.5.5. No GPU or network connection is needed once dependencies are installed. From the repository root, run the following commands in a Python environment.

```sh
python -m pip install -r requirements.txt
python reproduce_all.py
```

On Windows, use `py -3` in place of `python` if needed. The runner checks the SHA-256 manifest, copies the data to a temporary directory, runs eleven scripts and compares the 32 recalculated effect rows with the archived estimates. It leaves the original files intact. To work from the release ZIP alone, extract it into an empty directory and follow README.txt and Table-S15-guide.txt. Direct execution of transitions.py rewrites derived files in that directory.

| Files | Contents |
|---|---|
| [Selection](source-data/Selection.csv) and [boxes](source-data/boxes.csv) | Inclusion decisions, cluster assignments, search centers and dimensions |
| [Generator combinations](source-data/MN5.csv) and [CPU](source-data/CPU.csv) | MN5 observations and paired TRUBA timings with a 240 s deadline |
| [Paired results](source-data/Matched-effects.csv) and [changes in outcomes](source-data/Transitions.csv) | Receptor-cluster bootstrap estimates and gains or losses |
| [Blind checks](source-data/Blind-checks.csv) and [torsion groups](source-data/TOC-torsion-success.csv) | Physical validity and performance by ligand flexibility |

## Data and software access

The [Zenodo data record](https://zenodo.org/records/25252652) is public. The [KITE Apex and Apex+ source](https://github.com/zduzgun/kite-suite/tree/main/apex) is available under Apache-2.0 for the author’s code. Third-party software, weights and data retain their own terms. The [software archive](https://doi.org/10.5281/zenodo.25163148) is open. Its additional Apache-2.0 grant covers the author’s archived KITE executables. See the [download and replay guide](PUBLIC-REPLAY.md) for checksums, setup and historical licensing notes. The numerical checks here run without the executables.

## Versions and reuse

The known-pocket methods and paired CPU experiment describe standard Apex `1.0.0-alpha.5.standalone.1`. The later Windows and Linux build `1.0.0-alpha.5.standalone.4` is a separate software candidate. Its example tests do not replace the benchmark. Neither version is installed by the Python commands above.

Original numerical data and documentation are licensed under [CC BY 4.0](LICENSE-DATA.md). The Python analysis scripts are available under [Apache-2.0](LICENSE) and [MIT](LICENSE-CODE.txt) (`Apache-2.0 OR MIT`, preserving prior MIT grants). These grants do not cover the KITE engines, external software or model weights. Please cite the [dataset](CITATION.cff) and the original structures identified by their PDB accessions.


---

## License, Commercial Use, Citation & Trademark

### License

kite-apex-benchmark is available under the [Apache License, Version 2.0](LICENSE) (`SPDX-License-Identifier: Apache-2.0`). The license permits academic and commercial use, modification, and redistribution subject to its terms.

Third-party software, model weights, datasets, and other materials retain their respective upstream licenses. See [`NOTICE`](NOTICE) and [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for component-level details.

The [Zenodo grant](https://doi.org/10.5281/zenodo.25163148) of 16 December 2026 applies to the original, unchanged files. Older academic-only wording inside those files does not limit that grant for author-controlled KITE code.

### Citation

If you use kite-apex-benchmark in scientific research, please cite the software release ([`CITATION.cff`](CITATION.cff)) and associated publication as good scientific practice.

### Commercial use

Commercial use of the Apache-2.0-licensed software does not require a separate commercial agreement.

Optional enterprise support, custom integrations, and managed deployment services may be offered separately under independent agreements.

### Trademark

The Apache-2.0 software license does not grant rights to use `KITE`, `KITE Studio`, `KITE Apex`, `KITE Affinity`, or `AssayHub` names, logos, or branding beyond reasonable nominative attribution permitted by applicable law and Section 6 of the license. See [`TRADEMARK_POLICY.md`](TRADEMARK_POLICY.md).

## Acknowledgments

The author thanks the Barcelona Supercomputing Center (MareNostrum 5) and TÜBİTAK ULAKBİM (TRUBA) for computing resources, Google for complimentary access to Antigravity Ultra during software development and Anthropic for complimentary access to Claude. The study received no dedicated project funding.
