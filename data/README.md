# Benchmark data

The benchmark CSVs are **not committed to this repository**. They are fetched from the upstream
release at a pinned revision and verified against `manifest.json`, which is committed:

```bash
scripts/fetch_benchmark.sh
```

This writes the 30 target files plus the upstream metadata into this directory and aborts if the
downloaded archive, or any file inside it, differs from the audited one.

## Provenance

| item | value |
|---|---|
| repository | [`molML/MoleculeACE`](https://github.com/molML/MoleculeACE) |
| revision | `7e6de0bd2968c56589c580f2a397f01c531ede26` (2025-02-15) |
| archive SHA-256 | `3112ecd7dd6278a6b1bcdc5d46552f10c84cf65fd55d10bf8d99bb886e582443` |
| subpath | `MoleculeACE/Data/benchmark_data` |
| scale | 30 targets, 48 714 molecules, 23 Kᵢ and 7 EC₅₀ endpoints |
| per-file hashes | `manifest.json` (31 files) |

The revision is pinned to a full 40-character commit hash rather than a branch, because the
benchmark's bioactivity data were corrected during 2023: the correction changed 1 739 cliff
labels, 11 372 split assignments and 5 004 concentrations, so results computed before and after
it are not comparable. `activity_cliff.data.fetch_data` refuses a revision given as a branch
name.

Every run re-verifies the per-file hashes before it starts, and every stored result cell records
the hash of the file it was computed from, so data drift cannot pass unnoticed.

## Licensing

The upstream repository is MIT licensed. The bioactivity measurements it curates are derived
from ChEMBL, which is released under CC BY-SA 3.0. Nothing in this repository redistributes
either; both are obtained from their own sources at fetch time.

## Column conventions used here

| column | meaning |
|---|---|
| `smiles` | the molecule as published; re-canonicalised on load with stereochemistry retained |
| `exp_mean [nM]` | the curated potency in nanomolar |
| `cliff_mol` | the benchmark's own activity-cliff label |
| `split` | the benchmark's own train/test assignment |

Potency is converted to `y = 9 − log₁₀(exp_mean [nM])`, which agrees with the official
`y [pEC50/pKi]` column to 3.6 × 10⁻¹⁵ across all molecules.

A pre-correction release is retained in the research archive for provenance only. It is never
fitted or evaluated, and it is not published here.
