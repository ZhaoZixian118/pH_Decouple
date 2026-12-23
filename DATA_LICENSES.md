# Data, code and third-party licenses

## Code

The Python code in `code/` is released under the MIT License (see `LICENSE`).

## Derived data in this repository

- `data/processed/dataset_v1.tsv` — harmonized, deduplicated mutation–condition
  table (6,592 rows) derived from FireProtDB 2.0 and ThermoMutDB 2023 legacy.
- `data/processed/cross_ph_pairs_v1.tsv` — 741 same-mutation cross-pH pairs.
- `data/exp2/` — derived Experiment 2 tables for the 45-mutation golden cohort
  (cohort metadata, PROPKA3/KaML-CBtree pKa features, FoldX coverage, PypKa
  and FastRelax summary tables and charge curves).
- `results/*.json`, `results/*.tsv`, `results/exp1/`, `results/exp2/` — derived
  analysis outputs.

These derived tables are provided for research use under CC BY 4.0, with
attribution to the upstream databases and resources. They contain no raw
third-party dump and no personally identifying information.

## Upstream databases

| Source | URL | Terms |
|---|---|---|
| FireProtDB 2.0 | https://www.fireprot.org/ | CC BY 4.0 (database terms) |
| ThermoMutDB 2023 legacy | https://thermomutdb.chm.udel.edu/ | CC BY 4.0 (database terms) |

Users re-downloading the raw exports are responsible for complying with the
current upstream terms. Raw exports are not redistributed in this repository.

## Models and software

| Resource | Status in this repository |
|---|---|
| ThermoMPNN | Code/weights not included; obtain from the original release |
| ESM-2 / ESM-IF1 | Weights not included; obtain from the ESM release |
| GeoDDG-3D | Code/weights not included; obtain from the original release |
| FoldX 5.1 | Binary and license not included; academic license required |
| PROPKA3 3.5.1 | External executable; not included |
| FreeSASA 2.2.1 | External executable; not included |
| MMseqs2 | External executable; not included |
| PyMOL 3.0 | External executable; not included |
| PypKa 2.10.0 (delphi4py 1.3.0, pdb2pqr 3.8.0) | External package; not included |
| PyRosetta 2026.6 | External package (license required); not included |
| KaML-CBtree | Model pickles/weights not included; obtain from the original release |
| DSSP 4.x (`mkdssp`) | External executable; not included |

The derived tables in `data/exp2/` include outputs computed with PypKa and
PyRosetta; the corresponding structures, executables and model files are not
redistributed. KaML-CBtree-derived pKa values are reported as derived numbers
only; the KaML-CBtree model pickles are not redistributed.

The 981 FoldX-derived mutant PDB structures generated for the manuscript, the
45 golden-cohort mutant structures and the FastRelax-relaxed structures are not
redistributed. `REPRODUCE.md` describes how to rebuild them with a licensed
FoldX 5.1 installation and the tools listed above.

## Citation of upstream data

Please cite the original FireProtDB and ThermoMutDB publications when using the
derived tables, in addition to the associated manuscript.
