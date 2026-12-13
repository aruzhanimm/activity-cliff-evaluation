"""Reproducible read-out of the external ADMET arm of `PROTOCOL_NDSE.md` section 5.

The table this produces was first computed by an ad-hoc script that was never saved, so the
reported external endpoint could not be regenerated from the repository. The final
independent audit treats that as a reproducibility defect and repairs it here: the read-out
is recomputed from the stored per-molecule artefacts under `results_external_admet/`, which
are the same schema as the benchmark's frozen difficulty cells, and the result is asserted
against the published table when one is supplied.

Three sizing rules are reported, not one.

* ``matched``      -- the hard subset by h is given the dataset's observed cliff count. Uses
  the evaluated labels to fix the size; this is the arm the protocol pre-registered.
* ``prospective``  -- the size is the cliff fraction among the dataset's non-test molecules,
  with the cliff labels **recomputed inside that subset**, so no evaluated label reaches the
  size by any route. This is the external counterpart of the benchmark's leakage-free arm.
* ``fixed_25``     -- the hardest quarter by h, depending on no label at all. On these sets
  the observed cliff fractions run from 0.07 to 0.78, so a fixed quarter is not a
  size-matched contrast against the cliff subset and is reported for completeness only.
* per-quartile RMSE, so the pre-registered **secondary** endpoint, monotonicity of error
  across h quartiles, is reported rather than omitted.

Aggregation over datasets is a plain percentile bootstrap over the datasets, as the protocol
specifies. With four units it resolves only a large effect, and that limit is printed with
the number.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd

SIGNAL = "local_dispersion_16"


def rmse(values: np.ndarray) -> float:
    return float(np.sqrt((values ** 2).mean())) if len(values) else float("nan")


def ratio(error: np.ndarray, hard: np.ndarray) -> float:
    if hard.all() or not hard.any():
        return float("nan")
    return rmse(error[hard]) / rmse(error[~hard])


def top_fraction(score: np.ndarray, fraction: float) -> np.ndarray:
    n = len(score)
    k = min(max(int(np.ceil(fraction * n)), 1), n - 1) if n > 1 else n
    mask = np.zeros(n, dtype=bool)
    mask[np.argsort(-score, kind="stable")[:k]] = True
    return mask


def restricted_nontest_fraction(data_path: pathlib.Path) -> float:
    """Cliff fraction among non-test molecules, with the labels rebuilt inside that subset.

    Uses the same three-channel upstream rule as the benchmark audit, and first checks that
    the rule reproduces the file's own published ``cliff_mol`` column, so a silent change in
    the external file's conventions cannot pass unnoticed.
    """
    from audit_cliff_label_leakage import pair_matrix
    frame = pd.read_csv(data_path)
    published = pd.to_numeric(frame.cliff_mol).to_numpy().astype(bool)
    pair = pair_matrix(frame)
    reproduced = pair.any(axis=1)
    agreement = float((reproduced == published).mean())
    assert agreement > 0.99, f"{data_path}: cliff rule not reproduced ({agreement:.4f})"
    nontest = (frame.split.astype(str).str.strip().str.lower() != "test").to_numpy()
    restricted = pair[np.ix_(nontest, nontest)].any(axis=1)
    return float(restricted.mean())


def read_dataset(path: pathlib.Path, data_dir: pathlib.Path) -> dict:
    frame = pd.read_csv(path)
    error = frame.abs_error.to_numpy()
    score = frame[SIGNAL].to_numpy(float)
    cliff = frame.cliff_official.to_numpy().astype(bool)
    fraction = float(cliff.mean())
    quartile = pd.qcut(pd.Series(score).rank(method="first"), 4, labels=False)
    per_quartile = [rmse(error[(quartile == q).to_numpy()]) for q in range(4)]
    dataset = path.parents[2].name
    prospective_fraction = restricted_nontest_fraction(data_dir / f"{dataset}.csv")
    matched = top_fraction(score, fraction)
    prospective = top_fraction(score, prospective_fraction)
    fixed = top_fraction(score, 0.25)
    return {
        "dataset": dataset, "n": len(frame), "cliff_fraction": fraction,
        "n_cliff": int(cliff.sum()),
        "prospective_fraction": prospective_fraction,
        "cliff_ratio": ratio(error, cliff),
        "h_matched_ratio": ratio(error, matched),
        "h_prospective_ratio": ratio(error, prospective),
        "h_fixed25_ratio": ratio(error, fixed),
        "paired_matched_minus_cliff": ratio(error, matched) - ratio(error, cliff),
        "paired_prospective_minus_cliff": ratio(error, prospective) - ratio(error, cliff),
        "paired_fixed25_minus_cliff": ratio(error, fixed) - ratio(error, cliff),
        "overlap_matched": float(cliff[matched].mean()),
        "rmse_q1": per_quartile[0], "rmse_q2": per_quartile[1],
        "rmse_q3": per_quartile[2], "rmse_q4": per_quartile[3],
        "monotone_across_quartiles": bool(all(a <= b for a, b in
                                              zip(per_quartile, per_quartile[1:]))),
        "quartile_ratio_q4_q1": per_quartile[3] / per_quartile[0] if per_quartile[0] else np.nan,
    }


def bootstrap(values: np.ndarray, n: int = 20000, seed: int = 42) -> dict:
    rng = np.random.default_rng(seed)
    draws = rng.choice(values, (n, len(values)), replace=True).mean(1)
    return {"mean": float(values.mean()),
            "ci_low": float(np.quantile(draws, 0.025)),
            "ci_high": float(np.quantile(draws, 0.975)),
            "same_direction": int((np.sign(values) == np.sign(values.mean())).sum()),
            "n_datasets": int(len(values))}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=pathlib.Path, default=pathlib.Path("results_external_admet"))
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("external/admet"))
    parser.add_argument("--published", type=pathlib.Path,
                        default=pathlib.Path("report/table_ndse_external_admet.csv"),
                        help="the earlier table; the matched endpoint is asserted against it")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    paths = sorted(args.results.glob("*/*/*/per_molecule.csv"))
    if not paths:
        raise SystemExit(f"no per-molecule artefacts under {args.results}")
    table = pd.DataFrame([read_dataset(p, args.data) for p in paths]).sort_values("dataset")
    table.to_csv(args.out / "table_ndse_external_admet_v2.csv", index=False)
    print(table.to_string(index=False))

    summary = {
        "matched": bootstrap(table.paired_matched_minus_cliff.to_numpy()),
        "prospective": bootstrap(table.paired_prospective_minus_cliff.to_numpy()),
        "fixed25": bootstrap(table.paired_fixed25_minus_cliff.to_numpy()),
        "monotone_datasets": int(table.monotone_across_quartiles.sum()),
        "datasets": list(table.dataset),
        "note": ("A bootstrap over this many datasets resolves only a large effect; six of the "
                 "ten declared sets were degenerate under the tenfold-gap rule and are absent."),
    }
    print("\n" + json.dumps(summary, indent=2))

    if args.published.is_file():
        old = pd.read_csv(args.published).set_index("dataset").sort_index()
        new = table.set_index("dataset").sort_index()
        shared = sorted(set(old.index) & set(new.index))
        for column, mine in (("cliff_ratio", "cliff_ratio"),
                             ("h_matched_ratio", "h_matched_ratio"),
                             ("paired_diff", "paired_matched_minus_cliff")):
            np.testing.assert_allclose(old.loc[shared, column].to_numpy(),
                                       new.loc[shared, mine].to_numpy(), rtol=1e-9,
                                       err_msg=f"{column} does not reproduce")
        summary["reproduces_published_table"] = True
        summary["datasets_checked"] = shared
        print(f"\nreproduces the published table exactly on {len(shared)} datasets")

    (args.out / "table_ndse_external_admet_summary.json").write_text(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
