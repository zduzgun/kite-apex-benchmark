# F_Bench V7 · KITE Apex and Apex+

Zekeriya Düzgün, Giresun University · 22 December 2026

**What changes when KITE2 supplies no usable pose?** Apex+ now runs standard Apex with the same receptor, ligand, pocket and seed on two specified failures. That recovered 58 first-pose hits in 95 runs. All 4,093 existing rankings retained the same first-pose RMSD. The full MN5 rerun and the case-level reconstruction agree on all 4,188 first-pose hits, pool hits and joint outcomes.

[![Apex, Apex+ and GNINA over three seeds](V7-Graphical-abstract.png)](V7-Graphical-abstract.pdf)

## Known pockets

Each of the 1,396 complexes has three seeds (20261201, 20261202 and 20261203). The denominator is 4,188 runs per method. A hit has symmetry-corrected heavy-atom RMSD ≤ 2 Å. Pool counts any hit. Top1 counts a first-ranked hit. Joint requires a first-ranked hit and all 22 PoseBusters checks.

| Method | Pool | Top1 | Joint |
|---|---:|---:|---:|
| Apex+ V7 | 3,929 (93.82%) | 2,893 (69.08%) | 2,773 (66.21%) |
| Standard Apex | 3,734 (89.16%) | 2,704 (64.57%) | 2,580 (61.60%) |
| GNINA 1.3.3, 32/132 | 3,718 (88.78%) | 2,594 (61.94%) | 2,491 (59.48%) |
| Apex+ V6, including 95 failed runs | 3,839 (91.67%) | 2,835 (67.69%) | 2,718 (64.90%) |

See [per-seed results](V7-control-run.csv), [full panel](V7-full-4188.csv), [paired contrasts](V7-contrasts.csv) and [MN5 measurements](V7-measured.csv). Search and compute budgets vary across methods.

## Comparison with Boltz-2

We restricted all methods to the same 1,096 complexes with three evaluable Boltz-2 predictions per complex. The other 300 complexes are excluded from both sides. References match by complex, ligand, instance, assembly copy and reference digest. The inputs and information available to each method differ. Boltz-2 received no pocket definition.

| Workflow | Top1 / 3,288 | Top1 |
|---|---:|---:|
| Apex+ | 2,388 | 72.63% |
| Standard Apex | 2,246 | 68.31% |
| GNINA 32/132 | 2,144 | 65.21% |
| Boltz-2 | 2,139 | 65.05% |

Boltz-2 PoseBusters measurements exist only for the confidence-selected prediction per complex. Empty cells denote unmeasured or inapplicable outcomes. See the [inclusion ledger](V7-boltz-inclusion.csv), [matched panel](V7-matched-3288.csv) and [summary](V7-summary.csv).

## Route and ranking

[![Scheme 1. KITE2 acceptance and fallback to standard Apex](V7-Scheme-1.png)](V7-Scheme-1.pdf)

Apex+ control 1.0.0-rc.3.v6control.4 calls KITE2 first. Accepted poses are appended to the four-engine pool. E_NO_VALID_SAMPLE (83 runs) and E_RES_NUMBERING (12 runs) select standard Apex 1.0.0-alpha.5.standalone.1. Other failures do not trigger this route. The three GNINA networks score the pool. The mean pose probability sets the rank, with original order breaking exact ties.

## Reproduction

Run `python v7/verify.py` from the extracted [V7 archive](F_Bench-V7-20261222.zip) using Python 3 with NumPy. It checks file hashes, rebuilds the six CSVs in a temporary directory and compares the measured run ledger with the reconstructed endpoints. No new docking, network access or model installation is required. The same files can also be inspected directly in a spreadsheet.

The MN5 ledger retains observed timings, pose counts, route status, first-pose RMSD, best RMSD, binary outcomes and pose hashes. Times are seconds per run on the recorded allocation. Eight of 599,101 poses could not be mapped. One affected run had no mapped hit. The per-run PB flag covers the selected pose. In the extracted archive the last four columns of V7-verification.csv refer only to fallback runs.

The verification covers recorded results. The experimental control executable, external KITE2 runtime, model weights and raw pose archives are not bundled. The [historical software archive](https://doi.org/10.5281/zenodo.25163148) predates this control. The [V6 data record](https://doi.org/10.5281/zenodo.25252652) and [V6 source snapshot](https://github.com/zduzgun/kite-apex-benchmark/tree/026c1e6d09b9b5a05ae140e68c41b9502687d9a7) remain unchanged. V7 adds the fallback, direct validation and matched analysis.

Data and documentation follow the F_Bench [CC BY 4.0 terms](https://creativecommons.org/licenses/by/4.0/). See the repository license and notices for code and third-party components. The graphical abstract is schematic. The ligand and pocket are illustrative. OpenAI Codex assisted with the analysis, schematic and verification under author supervision.
