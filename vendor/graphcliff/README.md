# Vendored GraphCliff source

Four files copied **unmodified** from the GraphCliff reference implementation so that the
activity-cliff-aware architecture evaluated in Stage 3 is the authors' own, not a
reimplementation of it.

| file | sha256 | what it provides |
|---|---|---|
| `model.py` | `20d90ec7602e63bd20a063ac6db94faf3194d1c12c4c96902d927b08d634cb52` | `GraphCliffRegressor` and the short/long gated filter |
| `dataset_utils.py` | `7811462425d9c0c44e4ef3ba007a8043960121da42c24745156755b537179226` | atom and bond featurisation, `smiles_to_graph` |
| `dataset.py` | `1bc32a95b516dd5d7648c2a8127f36a67302da3ee60b26c60bf296c01a35ea60` | `collate_graphs` (the dataset class itself is not used) |
| `train.py` | `6d0e4696f1739cbb4939b38abc6f71deb28e8d916023b284a0e9beaa76d5490c` | `train_one_epoch`, `evaluate` |

**Provenance.** `GraphCliff-main`, as unpacked on the project's compute server at
`/home/jovyan/work/graphcliff_official/GraphCliff-main`, files dated 2026-08-06. The hashes above
were taken on the server and verified against these copies. Published as
Kim, Park, Choe, Baek, Hwang & Kang, *GraphCliff: Short–Long Range Gating for Modeling Critical
Activity Changes Caused by Subtle Molecular Differences*, KDD 2026, DOI `10.1145/3770855.3818898`.

**Licence: MIT**, © 2026 DMIS Laboratory — Korea University; the full text is in `LICENSE` beside
this file and is reproduced as the licence requires. Unlike the MTAC potency deposit, which
carries no licence at all, these files **may** be redistributed with the project.

## What is *not* used, and why

`dataset.GraphDataset` and `main.py` are deliberately not used.

* `GraphDataset` reads `./benchmark_data/<target>.csv` and carves its own 10 % validation split
  out of the training partition, **stratified on `cliff_mol`**. This project's protocol
  deliberately never uses the cliff label to choose a partition, and its fitting set is 70 % of
  the training partition rather than 90 %. Stage 3's comparability requirement is that every
  model family sees the identical partitions from `common.split_indices`, so the partitions come
  from there and only the architecture, the featurisation, the collation and the training step
  come from here.
* `main.py` carries the argument parser, the seeding and a warm-up cosine schedule. The schedule
  is transcribed into `../../scripts/graphcliff_bridge.py` with its parameters unchanged, because
  importing `main` would pull in the experiment driver and its optional logging dependency.

Everything the architecture itself does — the atom encoder, the gated short/long filters, the
Chebyshev long-range path, SAGPooling, the regression head, the loss, the gradient clipping — is
theirs, byte for byte.
