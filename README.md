# KITE Apex and Apex+ · F_Bench V7

**Apex+ recovered 2,893 of 4,188 first poses (69.08%) within 2 Å.** In 95 runs, two specified KITE2 failures triggered standard Apex. This recovered 58 first poses. The 4,093 runs with accepted KITE2 candidates retained their first-pose RMSD.

[Results and methods](V7-protocol.md) · [Measured runs](V7-measured.csv) · [Summary](V7-summary.csv) · [Matched Boltz-2 panel](V7-matched-3288.csv) · [Scheme 1](V7-Scheme-1.pdf) · [Version manifest](V7-versions.json)

[![Known-pocket recovery for Apex, Apex+ and GNINA](V7-Graphical-abstract.png)](V7-Graphical-abstract.pdf)

This repository accompanies *Complementary Pose Sampling Reveals a Ranking Bottleneck in Protein–Ligand Docking with KITE Apex and Apex+* by Zekeriya Düzgün, Giresun University.

## Verify V7

Download [the complete V7 archive](F_Bench-V7-20261222.zip) and [its checksum](F_Bench-V7-20261222.zip.sha256). Extract the archive and run `python v7/verify.py` in the extracted folder using Python 3 and NumPy. Alternatively, run `python verify-v7.py` from a fresh clone. It rebuilds six tables from the benchmark inputs and checks the fresh MN5 measurements. Full docking requires separate software and model files.

For Boltz-2, only compare the [1,096 complexes](V7-boltz-inclusion.csv) with three usable predictions each. Across the same 3,288 case–seed pairs, Apex+ recovered 72.63% and Boltz-2 recovered 65.05%. The binding pocket was supplied to Apex+ only. See [the paired results](V7-Figure-4.pdf) for details.

## Versions and reuse

- [V7 workflow and data dictionary](V7-protocol.md) · [V7 dataset](https://doi.org/10.5281/zenodo.25524837) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25160839)
- [Historical V6 documentation and analyses](https://github.com/zduzgun/kite-apex-benchmark/tree/026c1e6d09b9b5a05ae140e68c41b9502687d9a7) · [V6 dataset](https://doi.org/10.5281/zenodo.25252652). V6 counted the 95 missing rankings as failures. Root-level historical analyses, checksums and source tables are retained for reproduction. Use the versioned archive for V7.
- KITE Suite is currently private. The public numerical comparison is independent of repository access. [Historical software](https://doi.org/10.5281/zenodo.25163148). The V7 control executable is identified by hash and is not included in the historical software deposit.
- Original benchmark data and documentation are available under [CC BY 4.0](LICENSE-DATA.md). The repository includes derived numerical results, analysis scripts and figures. Model weights, raw pose libraries and private validation packages are excluded.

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
