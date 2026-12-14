# What changed in the 10GW replay?

The first pose, GNINA candidate 1, had the same heavy-atom RMSD (1.713041 Å) and passed all 22 physical checks in both the original and repeated Apex+ run. Only 27 of 143 poses retained both their global rank and their exported coordinates. Ten KITE2 candidates changed coordinates. We excluded them from this control.

## Holding the CNN fixed

For 10GW at seed 20261201, we ran the historical rc.3 binary and the academic replication binary on the same Linux host with KITE2 disabled. We matched each of the 133 remaining candidates by generator and rank within generator. The SDF molecule blocks matched across the archived Apex+ pool, the repeated Apex+ pool and both four-generator runs. Both binaries returned the same receptor features, ligand heavy atoms, channels and radii. The 115 KITE3 and QuickVina2 poses required the software to place seven polar hydrogens from an implicit-hydrogen template. The two versions placed them differently, shifting the CNN grid center by up to 0.326 Å. The 18 GNINA and KITE-GA controls retained the same typed inputs.

We crossed the two sets of polar hydrogen coordinates with the two grid centers. The academic binary scored all four combinations with the same ensemble of three networks. Each entry in the last column counts poses with an absolute difference above 0.00001 from the archived CNN score.

| Polar H | Grid center | QuickVina2 candidate 8 | Count out of 133 |
|---|---|---:|---:|
| Historical | Historical | 0.84323183 | 0 |
| Historical | Replication | 0.81045984 | 115 |
| Replication | Historical | 0.83995775 | 115 |
| Replication | Replication | 0.81092871 | 115 |

Restoring both inputs reduced the largest absolute difference from 0.0770623 to 0.00000247 or less. Center position and polar hydrogen placement both affected the result. The crossed combinations are diagnostic interventions. They do not represent new docking methods. The replication binary still uses its own preparation by default. This control explains the score discrepancy for these poses only. It does not establish the cause of KITE2 coordinate changes or full-panel ranking agreement.

## Repeat the comparison

Use the extracted study directory, prepared 10GW inputs, verified academic software and converted model assets described in READ-FIRST.md. Use a new output filename for each test.

~~~sh
.analysis/bin/python poses.py ApexPlus --case 10GW --seed 20261201 --out baseline.sdf
.analysis/bin/python r4-checks/cnn_control.py baseline.sdf --out observed.csv
~~~

Compare observed.csv to cnn-check.csv by pose ID. LL, LR, RL and RR follow the row order above. The first letter refers to hydrogen coordinates and the second to the center. L denotes historical inputs and R the replication inputs. The field shift_A gives the distance between centers in ångströms. Report absolute differences and counts above the reference tolerance. Hardware and numerical libraries can affect the last digits.

The file 10GW-legacy.json supplies only the historical polar H coordinates and center for each matched ligand, obtained in the same-host control using type-raw with rc.3 (SHA-256 adb6a80ece615f501062a4d337df57bd137eb158dddfa6804d240cf229e786ec). Readers can repeat the crossed calculation using these recorded values. Regenerating the historical values themselves would require the historical build. The script verifies the archived SDF and replication binary, reconstructs the other atom features, and calls score-typed. It does not require the historical executable or KITE engine source.

## Six pilot runs

We checked whether the same change in ligand preparation could explain the two-complex pilot in Table S13. We used the original Apex+ SDFs for 9BKS and 9PRG, seeds 20261201 to 20261203. The same replication CNN ensemble scored the receptor and ligand inputs from each binary. All 802 matched poses, including 59 KITE2 candidates with matching exported coordinates, retained the same typed heavy atoms. Ligand inputs differed in 694 pairs. These were exactly the pairs with a score change above 0.00001. Each of the 1,604 scores agreed with its corresponding pilot value to within 0.000005. This paired test varied the complete ligand preparation. Only the separate 10GW experiment crossed the two components.

For 9BKS at seed 20261203, QuickVina2 candidate 4 fell from 0.92664886 to 0.92156010. GNINA candidate 1 stayed at 0.92346334 and became the winner. Its first-pose RMSD was 1.894 Å, compared with 3.805 Å for the original winner. The archived benchmark retains the original result.

Join pilot-control.csv to source-data/pilot-ranking.csv on run and source. The old and new columns are the two reported scores. The rescore_old and rescore_new columns use the same ensemble with historical and replication inputs respectively. The heavy_equal field checks the typed heavy atoms. The inputs_equal field checks all ligand features including the grid center. These recorded pairs support numerical checks. The historical preparation program is excluded from the distribution.
