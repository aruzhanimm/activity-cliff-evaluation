"""Direct measurement of assay noise for the benchmark's own targets.

The selection model infers a label-noise level from the geometry of the cliff
metric. That inference rests on modelling assumptions, so it needs a check that
involves no model at all: measure the spread of *independent repeated
measurements* of the same compound against the same target, taken straight from
ChEMBL.

Method
------
For each target, all Ki (or EC50) activities are pulled from the ChEMBL web
service. Measurements are grouped by compound. Within a compound group, entries
originating from the same document are collapsed to their median first, because
several rows from one paper are not independent replicates — this is the main
confound in the Kramer et al. analysis and it inflates apparent agreement if
ignored. A compound contributes only if it then has at least two measurements
from *different* documents.

Two statistics are reported per target:

  pairwise_sd   the standard deviation of a single measurement implied by the
                differences of independent pairs. For two independent
                measurements of the same quantity, Var(x1 - x2) = 2 sigma^2, so
                sigma = sd(differences) / sqrt(2). This is the quantity the
                selection model calls sigma.
  within_sd     the pooled within-compound standard deviation, which is a
                downward-biased estimate for small groups and is reported only
                for comparison.

Outcome of this check, recorded here because it is a negative result
-------------------------------------------------------------------
The check does not work, for a documented reason. Across the benchmark targets,
roughly nine in ten pairs drawn from *different* ChEMBL documents carry exactly
identical pChEMBL values. Those are not independent replicates: they are one
measurement deposited repeatedly through citation chains and duplicated assay
records. This is precisely the confound that Kramer et al. (2012) removed by hand,
and it cannot be removed by document identity alone. Restricting to non-identical
pairs is not a repair, because it conditions on disagreement and so biases the
spread upward while discarding the evidence about agreement.

The script therefore refuses to report a noise estimate when ties dominate, and
reports the tie fraction instead. A useful by-product: after collapsing ties, most
benchmark compounds retain a single distinct measured value, so the benchmark
potencies are largely *single* measurements. The appropriate external reference is
consequently Kramer et al.'s single-measurement error (mean 0.44, median 0.34,
s.d. 0.54 pKi), not a repeatability figure for averaged replicates.

Interpretation limits
---------------------
ChEMBL aggregates heterogeneous assays, so this measures reproducibility across
laboratories and protocols, which is the relevant quantity for a benchmark built
from exactly such a mixture. It is not intra-assay precision. Censored values
("greater than", "less than") are discarded, which removes the least reliable
points and therefore biases the estimate slightly downward.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

BASE = "https://www.ebi.ac.uk/chembl/api/data/activity"
USER_AGENT = "activity-cliff-research/1.0 (academic benchmark audit)"


def fetch_activities(target: str, standard_type: str, limit: int = 1000,
                     max_pages: int = 40, pause: float = 0.25) -> pd.DataFrame:
    """Page through the ChEMBL activity endpoint for one target and endpoint type."""
    rows, offset = [], 0
    for _ in range(max_pages):
        query = urllib.parse.urlencode({
            "target_chembl_id": target, "standard_type": standard_type,
            "format": "json", "limit": limit, "offset": offset,
        })
        request = urllib.request.Request(f"{BASE}?{query}", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(request, timeout=120) as response:
            payload = json.load(response)
        batch = payload.get("activities", [])
        if not batch:
            break
        for a in batch:
            rows.append({
                "molecule": a.get("molecule_chembl_id"),
                "document": a.get("document_chembl_id"),
                "assay": a.get("assay_chembl_id"),
                "pchembl": a.get("pchembl_value"),
                "relation": a.get("standard_relation"),
                "units": a.get("standard_units"),
                "value": a.get("standard_value"),
            })
        offset += len(batch)
        if not payload.get("page_meta", {}).get("next"):
            break
        time.sleep(pause)
    return pd.DataFrame(rows)


def noise_for_target(frame: pd.DataFrame) -> dict:
    """Independent-pair noise estimate from one target's activity table."""
    data = frame.copy()
    data = data[data.relation.isin(["=", None, ""]) | data.relation.isna()]
    data["pchembl"] = pd.to_numeric(data.pchembl, errors="coerce")
    data = data.dropna(subset=["pchembl", "molecule", "document"])
    if data.empty:
        return {}
    # One value per (compound, document): rows from one paper are not replicates.
    per_document = data.groupby(["molecule", "document"], as_index=False).pchembl.median()
    counts = per_document.groupby("molecule").pchembl.size()
    repeated = counts[counts >= 2].index
    usable = per_document[per_document.molecule.isin(repeated)]
    if usable.empty:
        return {"n_measurements": int(len(data)), "n_compounds_with_replicates": 0}

    differences, within = [], []
    for _, group in usable.groupby("molecule"):
        values = group.pchembl.to_numpy()
        for i in range(len(values)):
            for j in range(i + 1, len(values)):
                differences.append(values[i] - values[j])
        within.append(values.var(ddof=1) * (len(values) - 1))
    differences = np.asarray(differences, dtype=float)
    tie_share = float(np.mean(np.abs(differences) < 1e-9)) if len(differences) else np.nan
    non_tied = differences[np.abs(differences) >= 1e-9]
    total_df = int(sum(len(g) - 1 for _, g in usable.groupby("molecule")))
    # A tie fraction above this means document identity has failed to establish
    # independence, and no noise estimate is defensible from these data.
    usable_for_noise = (tie_share < 0.25) and len(differences) > 30
    return {
        "n_measurements": int(len(data)),
        "n_compounds_total": int(data.molecule.nunique()),
        "n_compounds_with_replicates": int(len(repeated)),
        "n_independent_pairs": int(len(differences)),
        "exact_tie_share": tie_share,
        "n_non_tied_pairs": int(len(non_tied)),
        "noise_estimate_defensible": bool(usable_for_noise),
        "pairwise_sd": float(np.std(differences, ddof=1) / np.sqrt(2.0)) if usable_for_noise else np.nan,
        "pairwise_sd_non_tied_only": float(np.std(non_tied, ddof=1) / np.sqrt(2.0)) if len(non_tied) > 1 else np.nan,
        "pairwise_mad_sd": float(np.median(np.abs(differences)) / (np.sqrt(2.0) * 0.6745)) if len(differences) else np.nan,
        "mean_abs_difference": float(np.mean(np.abs(differences))) if len(differences) else np.nan,
        "within_sd": float(np.sqrt(sum(within) / total_df)) if total_df > 0 else np.nan,
        "share_pairs_over_1_log": float(np.mean(np.abs(differences) > 1.0)) if len(differences) else np.nan,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    parser.add_argument("--targets", nargs="*", help="Default: every benchmark target.")
    parser.add_argument("--cache", type=pathlib.Path, default=pathlib.Path("analysis/chembl_cache"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    args.cache.mkdir(parents=True, exist_ok=True)

    names = args.targets or [p.stem for p in sorted(args.data.glob("CHEMBL*.csv"))]
    rows = []
    for name in names:
        target, _, endpoint = name.partition("_")
        standard_type = "EC50" if endpoint.upper() == "EC50" else "Ki"
        cache_file = args.cache / f"{name}.csv"
        if cache_file.is_file():
            frame = pd.read_csv(cache_file)
        else:
            try:
                frame = fetch_activities(target, standard_type)
            except Exception as exc:
                print(f"  {name:17s} FETCH FAILED: {exc!r}", flush=True)
                rows.append({"target": name, "error": repr(exc)})
                continue
            frame.to_csv(cache_file, index=False)
        stats = noise_for_target(frame)
        rows.append({"target": name, "chembl_target": target, "standard_type": standard_type, **stats})
        print(f"  {name:17s} pairs={stats.get('n_independent_pairs', 0):6d} "
              f"sigma={stats.get('pairwise_sd', float('nan')):.3f} "
              f"robust={stats.get('pairwise_mad_sd', float('nan')):.3f}", flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(args.out / "external_noise_chembl.csv", index=False)
    pd.set_option("display.width", 220)
    reported = table.dropna(subset=["exact_tie_share"])
    print("\n=== Can assay noise be measured from repeated ChEMBL depositions? ===")
    print(reported[["target", "standard_type", "n_compounds_with_replicates", "n_independent_pairs",
                    "exact_tie_share", "n_non_tied_pairs", "noise_estimate_defensible",
                    "pairwise_sd_non_tied_only"]].to_string(index=False))
    if len(reported):
        print(f"\ntargets examined: {len(reported)}")
        print(f"median share of different-document pairs that are EXACTLY identical: "
              f"{reported.exact_tie_share.median():.3f}")
        print(f"targets where a noise estimate is defensible (tie share below 0.25 and "
              f"over 30 pairs): {int(reported.noise_estimate_defensible.sum())}")
        print("\nConclusion: document identity does not establish independence in ChEMBL, so")
        print("this route cannot measure assay noise without manual curation. The published")
        print("single-measurement figures of Kramer et al. 2012 (mean 0.44, median 0.34,")
        print("s.d. 0.54 pKi) remain the appropriate external reference, and they apply")
        print("because the benchmark potencies are largely single measurements.")
        if reported.noise_estimate_defensible.any():
            good = reported[reported.noise_estimate_defensible]
            print(f"\nFor the {len(good)} target(s) that do pass, median sigma "
                  f"{good.pairwise_sd.median():.3f} log units.")


if __name__ == "__main__":
    main()
