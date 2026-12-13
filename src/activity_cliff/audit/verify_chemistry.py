"""Rebuild the reference floor, graph degree distribution and external overlap from raw structures."""
import hashlib
import json
from collections import defaultdict, Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from rapidfuzz.distance import Levenshtein
from rapidfuzz import process
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from activity_cliff.data.audit_data import generic_framework
from sklearn.model_selection import train_test_split

OUT = Path("audit/independent")
EXT = Path("external/casp16")
MORGAN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)


@lru_cache(maxsize=65536)
def parent(s):
    m = rdMolStandardize.FragmentParent(Chem.MolFromSmiles(s))
    return Chem.MolToSmiles(rdMolStandardize.Uncharger().uncharge(m), isomericSmiles=False)


def similarity_graph(smiles, mols, potency=None):
    """Yield one row of the consensus graph at a time. Preserve input SMILES for edit distance."""
    fp = [CLIFF.GetFingerprint(m) for m in mols]
    # MakeScaffoldGeneric recolours every atom to carbon, which raises a valence
    # error on sulfones and quaternary nitrogens. Upstream MoleculeACE catches that
    # and falls back to the plain Murcko scaffold, so the faithful reproduction of
    # the official rule must do the same; generic_framework() is the already
    # verified implementation that reproduces the published labels at 0.9999.
    generic = [CLIFF.GetFingerprint(generic_framework(m)) for m in mols]
    for i, s in enumerate(smiles):
        edit = process.cdist([s], smiles, scorer=Levenshtein.distance, dtype=np.int32)[0]
        lengths = np.maximum(len(s), [len(t) for t in smiles])
        close = (10 * edit <= lengths)
        for fps in (fp, generic):
            close |= np.asarray(DataStructs.BulkTanimotoSimilarity(fps[i], fps)) >= .9
        close[i] = False
        yield int(close.sum()) if potency is None else np.any(close & (np.abs(potency - potency[i]) > 1))


def floor(keys, y):
    groups = defaultdict(list)
    for k, v in zip(keys, y):
        groups[k].append(v)
    sse = sum(np.sum((a-np.mean(a))**2) for a in groups.values() if len(a)>1)
    return np.sqrt(sse/len(y))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    original = pd.read_csv("audit/representation_floors_per_target.csv")
    original = original.query("representation=='ecfp_binary_r2_b2048'").set_index("target")
    files = sorted(Path("data").glob("CHEMBL*.csv"))
    manifest = json.loads(Path("data/manifest.json").read_text())
    assert len(files) == 30
    union = set()
    rows, degrees = [], []
    for path in files:
        assert hashlib.sha256(path.read_bytes()).hexdigest()==manifest["files"][path.name]
        d = pd.read_csv(path)
        mols = [Chem.MolFromSmiles(s) for s in d.smiles]
        smiles = [Chem.MolToSmiles(m) for m in mols]
        union.update(parent(s) for s in smiles)
        keys = np.array([MORGAN.GetFingerprint(m).ToBitString() for m in mols])
        y = -np.log10(d["exp_mean [nM]"].values)+9
        test, cliff = d.split.eq("test").values, d.cliff_mol.astype(bool).values
        row = {"target":path.stem, "n":len(y)}
        for part, pick in [("train",~test),("test",test)]:
            for suffix, mask in [("",pick),("_cliff",pick & cliff)]:
                col = "rmse_floor_"+part+suffix
                row[col] = floor(keys[mask], y[mask])
                if part=="test":
                    np.testing.assert_allclose(row[col], original.loc[path.stem,col], atol=1e-12)
        rows.append(row)
        degree = list(similarity_graph(d.smiles.tolist(), mols))
        degrees.extend(zip([path.stem]*len(d),smiles,degree))
    pd.DataFrame(rows).to_csv(OUT/"reference_floor.csv",index=False)
    pd.DataFrame(degrees,columns=["target","smiles","degree"]).to_csv(OUT/"degrees.csv.gz",index=False)

    atx = EXT/"atxSI-2.txt"
    assert hashlib.md5(atx.read_bytes()).hexdigest()=="04f5cfb7d6f690a5923d16fbc152a34b"
    metadata = pd.read_csv("data/datasets_metadata.csv")
    assert not metadata["Target name"].str.contains("autotaxin|ENPP2|lysophospholipase D",case=False).any()
    d = pd.read_csv(atx, sep=";")
    vals = pd.to_numeric(d["ATX  IC50 (uM)"],errors="coerce")
    keep = np.isfinite(vals) & (vals>0) & d.smiles.notna()
    measured = d.loc[keep,["smiles"]].copy()
    measured["y"] = 6-np.log10(vals[keep])
    measured["canonical"] = measured.smiles.map(lambda s: Chem.MolToSmiles(Chem.MolFromSmiles(s)))
    overlap = measured.canonical.map(parent).isin(union)
    cleaned = measured[~overlap].groupby("canonical").y.median().reset_index().rename(columns={"canonical":"smiles"})
    cleaned["exp_mean [nM]"] = 10**(9-cleaned.y)
    ix = train_test_split(np.arange(len(cleaned)),test_size=.20,random_state=42)[1]
    cleaned["split"] = "train"
    cleaned.loc[ix,"split"] = "test"
    cleaned["cliff_mol"] = list(similarity_graph(cleaned.smiles.tolist(), [Chem.MolFromSmiles(s) for s in cleaned.smiles],cleaned.y.to_numpy()))
    cleaned.to_csv(EXT/"ATX.csv",index=False)
    (EXT/"overlap.json").write_text(json.dumps({"source_rows":len(d),"finite_positive_with_structure":len(measured),
        "overlapping_rows":int(overlap.sum()),"distinct_benchmark_parents":len(union),"eligible_unique":len(cleaned),
        "target":"ENPP2","source_doi":"10.5281/zenodo.16762332","source_sha256":hashlib.sha256(atx.read_bytes()).hexdigest()},indent=2))


if __name__=="__main__":
    main()
