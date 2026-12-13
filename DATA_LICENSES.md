# Data, code and third-party licenses

## Code

The Python code in `code/` is released under the MIT License (see `LICENSE`).

## Derived data in this repository

- `data/processed/dataset_v1.tsv` — harmonized, deduplicated mutation–condition
  table (6,592 rows) derived from FireProtDB 2.0 and ThermoMutDB 2023 legacy.
- `data/processed/cross_ph_pairs_v1.tsv` — 741 same-mutation cross-pH pairs.
- `results/*.json`, `results/*.tsv` — derived analysis outputs.

These derived tables are provided for research use under CC BY 4.0, with
attribution to the upstream databases. They contain no raw third-party dump and
no personally identifying information.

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

The 981 FoldX-derived mutant PDB structures generated for the manuscript are
not redistributed. `REPRODUCE.md` describes how to rebuild them with a licensed
FoldX 5.1 installation.

## Citation of upstream data

Please cite the original FireProtDB and ThermoMutDB publications when using the
derived tables, in addition to the associated manuscript.
