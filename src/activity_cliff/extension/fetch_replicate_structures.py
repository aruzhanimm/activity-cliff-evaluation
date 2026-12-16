"""Fetch canonical structures for the ChEMBL identifiers that carry repeated measurements.

`analysis/chembl_cache/` holds activity records keyed by ChEMBL molecule identifier but no
structures, and Stage 2 needs structures to match those molecules onto the benchmark. Only
the identifiers that reach the primary independence level are fetched -- measurements from
two or more distinct documents and two or more distinct assays -- so the request set is a
few thousand identifiers rather than the full seventy-six thousand.

Nothing but ChEMBL identifiers leaves this machine. The endpoint is the public ChEMBL web
service; the cached result is written once and reused.

Run:
  python -m activity_cliff.extension.fetch_replicate_structures \
      --cache analysis/chembl_cache --out $REPLICATES
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time
import urllib.parse
import urllib.request

import pandas as pd

BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule"
USER_AGENT = "activity-cliff-research/1.0 (academic benchmark audit)"
CHUNK = 50


def eligible_identifiers(cache: pathlib.Path) -> dict[str, set[str]]:
    """Molecules with >= 2 distinct documents and >= 2 distinct assays, per target."""
    per_target = {}
    for path in sorted(cache.glob("CHEMBL*.csv")):
        d = pd.read_csv(path)
        d = d[d.relation.isin(["=", None, ""]) | d.relation.isna()]
        d["pchembl"] = pd.to_numeric(d.pchembl, errors="coerce")
        d = d.dropna(subset=["pchembl", "molecule", "document", "assay"])
        grp = d.groupby("molecule")
        keep = grp.document.nunique().ge(2) & grp.assay.nunique().ge(2)
        per_target[path.stem] = set(keep[keep].index)
    return per_target


def fetch_batch(batch: list[str], attempts: int = 5) -> list[dict]:
    """One request, retried with backoff. The service returns a 500 now and then."""
    query = urllib.parse.urlencode({
        "molecule_chembl_id__in": ",".join(batch), "format": "json", "limit": CHUNK,
    })
    request = urllib.request.Request(f"{BASE}?{query}", headers={"User-Agent": USER_AGENT})
    for attempt in range(attempts):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                payload = json.load(response)
            break
        except Exception as exc:  # transient server errors and timeouts alike
            if attempt == attempts - 1:
                print(f"  batch failed after {attempts} attempts: {type(exc).__name__}", flush=True)
                return []
            time.sleep(2 ** attempt)
    rows = []
    for m in payload.get("molecules", []):
        structures = m.get("molecule_structures") or {}
        rows.append({
            "molecule": m.get("molecule_chembl_id"),
            "canonical_smiles": structures.get("canonical_smiles"),
            "molecule_type": m.get("molecule_type"),
            "max_phase": m.get("max_phase"),
        })
    return rows


def fetch_structures(ids: list[str], known: pd.DataFrame, path: pathlib.Path,
                     pause: float = 0.2, checkpoint_every: int = 10) -> pd.DataFrame:
    """Fetch in batches, writing the cache as it goes so a server error loses nothing."""
    rows, batches = [], 0
    for start in range(0, len(ids), CHUNK):
        rows.extend(fetch_batch(ids[start:start + CHUNK]))
        batches += 1
        if batches % checkpoint_every == 0:
            merged = pd.concat([known, pd.DataFrame(rows)], ignore_index=True).drop_duplicates("molecule")
            merged.to_csv(path, index=False)
            print(f"  fetched {min(start + CHUNK, len(ids))}/{len(ids)} "
                  f"({len(merged)} cached)", flush=True)
        time.sleep(pause)
    return pd.concat([known, pd.DataFrame(rows)], ignore_index=True).drop_duplicates("molecule")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    per_target = eligible_identifiers(args.cache)
    pd.DataFrame([{"target": t, "n_eligible": len(ids)} for t, ids in per_target.items()]
                 ).to_csv(args.out / "eligible_per_target.csv", index=False)
    all_ids = sorted(set().union(*per_target.values()))
    print(f"{len(all_ids)} distinct identifiers over {len(per_target)} targets", flush=True)

    structures_path = args.out / "replicate_structures.csv"
    known = pd.read_csv(structures_path) if structures_path.exists() else pd.DataFrame(
        columns=["molecule", "canonical_smiles", "molecule_type", "max_phase"])
    todo = [i for i in all_ids if i not in set(known.molecule)]
    print(f"{len(known)} already cached, {len(todo)} to fetch", flush=True)
    if todo:
        known = fetch_structures(todo, known, structures_path)
        known.to_csv(structures_path, index=False)
    print(f"{len(known)} structures cached; "
          f"{int(known.canonical_smiles.isna().sum())} without a structure")

    mapping = pd.concat([pd.DataFrame({"target": t, "molecule": sorted(ids)})
                         for t, ids in per_target.items() if ids], ignore_index=True)
    mapping.to_csv(args.out / "eligible_molecules.csv", index=False)
    print(f"wrote {len(mapping)} target-molecule pairs")


if __name__ == "__main__":
    main()
