#!/usr/bin/env python3
"""Fast check that the installation works end to end, on synthetic molecules only.

Runs in a few seconds and touches no benchmark data. It verifies that every module imports,
that featurisation and partitioning behave, that a complete fingerprint-family cell can be
produced and validated, and that the published result tables are readable and have the
expected shape.

    python scripts/smoke_test.py

Exit status 0 means the environment is ready to reproduce the analysis. A failure here is an
installation problem, not a scientific result.
"""
from __future__ import annotations

import importlib
import pkgutil
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

OPTIONAL = {"activity_cliff.experiments.graph_models",
    "activity_cliff.extension.graphcliff_bridge",
    "activity_cliff.extension.run_extension_graph",
}  # needs the 'graph' extra (PyTorch)


def check(label: str, fn) -> bool:
    try:
        detail = fn()
    except Exception as exc:  # noqa: BLE001 - a smoke test reports, it does not raise
        print(f"  FAIL  {label}: {type(exc).__name__}: {exc}")
        return False
    print(f"  ok    {label}{f' - {detail}' if detail else ''}")
    return True


def imports() -> str:
    import activity_cliff

    skipped = []
    for module in pkgutil.walk_packages(activity_cliff.__path__, "activity_cliff."):
        if module.name in OPTIONAL:
            try:
                importlib.import_module(module.name)
            except ImportError:
                skipped.append(module.name.rsplit(".", 1)[1])
            continue
        importlib.import_module(module.name)
    note = f"; skipped without the 'graph' extra: {', '.join(skipped)}" if skipped else ""
    return f"all modules import{note}"


def write_toy(path: Path) -> None:
    """A 100-molecule synthetic target. Artificial potencies: never scientific evidence."""
    import pandas as pd

    rows = []
    for i in range(1, 11):
        for j in range(1, 11):
            rows.append({"smiles": "C" * i + "c1ccc(O" + "C" * j + ")cc1",
                         "exp_mean [nM]": 10 ** (1 + (i + j) / 10),
                         "split": "test" if (i + j) % 4 == 0 else "train",
                         "cliff_mol": (i + j) % 3 == 0})
    pd.DataFrame(rows).to_csv(path, index=False)


def featurisation() -> str:
    import numpy as np
    from rdkit import Chem

    from activity_cliff.common import FP, similarity

    smiles = ["CCO", "CCOC", "c1ccccc1", "Oc1ccccc1", "CC(=O)Nc1ccccc1"]
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    assert all(m is not None for m in mols), "RDKit failed to parse a test molecule"
    fingerprints = np.stack([FP.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    sim = similarity(fingerprints, fingerprints)
    assert fingerprints.shape == (5, 2048), fingerprints.shape
    assert abs(sim[0, 0] - 1.0) < 1e-12, "a molecule must be identical to itself"
    assert (sim >= -1e-12).all() and (sim <= 1 + 1e-12).all(), "Tanimoto outside [0, 1]"
    return f"{fingerprints.shape[1]}-bit Morgan, Tanimoto in [0, 1]"


def partitions() -> str:
    from activity_cliff.common import load_target, split_indices

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "toy.csv"
        write_toy(path)
        data, _ = load_target(path)
        fit, val, cal, test = split_indices(data, 42, "official")
    roles = {"fit": set(fit), "validation": set(val), "calibration": set(cal), "test": set(test)}
    for a in roles:
        for b in roles:
            if a < b:
                assert not roles[a] & roles[b], f"{a} overlaps {b}"
    assert sum(len(r) for r in roles.values()) == len(data), "partitions do not cover the target"
    return f"fit {len(fit)}, validation {len(val)}, calibration {len(cal)}, test {len(test)}"


def one_cell() -> str:
    import pandas as pd

    from activity_cliff.experiments.experiment import run_target

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        path = root / "toy.csv"
        write_toy(path)
        run_target(path, root / "out", 42, "official", 1, True)
        metrics = pd.read_csv(root / "out" / "toy" / "official" / "42" / "metrics.csv")
    assert len(metrics) == 22, f"expected 22 method-interval rows, got {len(metrics)}"
    assert metrics.rmse.notna().all(), "a method reported no error"
    return f"{len(metrics)} method-interval rows, no missing error"


def published_tables() -> str:
    import pandas as pd

    expected = {
        "results/frozen_test/table_frozen_ratios.csv": 44,
        "results/frozen_test/ndse_signal_comparison.csv": 102,
        "results/frozen_test/ndse_sizing_sensitivity.csv": 14,
        "results/frozen_test/table_ndse_matched.csv": 26,
        "results/descriptive/dev_degree_null.csv": None,
    }
    for rel, n_rows in expected.items():
        frame = pd.read_csv(REPO / rel)
        assert not frame.empty, f"{rel} is empty"
        if n_rows is not None:
            assert len(frame) == n_rows, f"{rel}: {len(frame)} rows, expected {n_rows}"
    return f"{len(expected)} published tables readable with the expected shape"


def main() -> None:
    print("activity-cliff-evaluation smoke test")
    print(f"  python {sys.version.split()[0]}")
    checks = [
        ("module imports", imports),
        ("featurisation and similarity", featurisation),
        ("partition roles are disjoint", partitions),
        ("one complete fingerprint cell", one_cell),
        ("published result tables", published_tables),
    ]
    results = [check(label, fn) for label, fn in checks]
    passed = sum(results)
    print(f"\n{passed}/{len(results)} checks passed")
    sys.exit(0 if passed == len(results) else 1)


if __name__ == "__main__":
    main()
