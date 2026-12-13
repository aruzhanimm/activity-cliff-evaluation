"""Graph neural network baselines (GIN, GINE, MPNN) on the same partitions.

Implemented directly in PyTorch rather than through PyTorch Geometric, so the
only dependency is torch itself. This avoids compiled scatter extensions that
must match the CUDA build, which matters because the fingerprint experiments and
these models are run on different machines.

Protocol parity with the fingerprint models
-------------------------------------------
* identical fit/validation/calibration/test partitions, taken from
  ``common.split_indices``;
* hyperparameters and the number of training epochs are chosen on the validation
  partition only, never on calibration or test;
* the conformal quantile comes from the calibration partition only;
* predictions are scored by the same ``common.evaluate``;
* three independent initialisation seeds per configuration, reported
  individually and as a mean ensemble.

Nothing here reads the activity-cliff labels.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import platform
import time

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from rdkit import Chem, RDLogger

from activity_cliff.common import (conformal_q, evaluate, load_target, local_features, rmse,
                    scale_local, split_indices)

RDLogger.DisableLog("rdApp.*")

# --------------------------------------------------------------------------- #
# Featurisation
# --------------------------------------------------------------------------- #
ELEMENTS = [5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53]  # B C N O F Si P S Cl Se Br I
HYBRIDISATIONS = [
    Chem.rdchem.HybridizationType.SP, Chem.rdchem.HybridizationType.SP2,
    Chem.rdchem.HybridizationType.SP3, Chem.rdchem.HybridizationType.SP3D,
    Chem.rdchem.HybridizationType.SP3D2,
]
CHIRAL_TAGS = [
    Chem.rdchem.ChiralType.CHI_UNSPECIFIED, Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CW,
    Chem.rdchem.ChiralType.CHI_TETRAHEDRAL_CCW, Chem.rdchem.ChiralType.CHI_OTHER,
]
BOND_TYPES = [
    Chem.rdchem.BondType.SINGLE, Chem.rdchem.BondType.DOUBLE,
    Chem.rdchem.BondType.TRIPLE, Chem.rdchem.BondType.AROMATIC,
]
BOND_STEREO = [
    Chem.rdchem.BondStereo.STEREONONE, Chem.rdchem.BondStereo.STEREOANY,
    Chem.rdchem.BondStereo.STEREOZ, Chem.rdchem.BondStereo.STEREOE,
    Chem.rdchem.BondStereo.STEREOCIS, Chem.rdchem.BondStereo.STEREOTRANS,
]


def _onehot(value, choices):
    vec = [0.0] * (len(choices) + 1)
    vec[choices.index(value) if value in choices else len(choices)] = 1.0
    return vec


def atom_features(atom) -> list[float]:
    return (
        _onehot(atom.GetAtomicNum(), ELEMENTS)
        + _onehot(atom.GetTotalDegree(), [0, 1, 2, 3, 4, 5])
        + _onehot(atom.GetFormalCharge(), [-2, -1, 0, 1, 2])
        + _onehot(atom.GetTotalNumHs(), [0, 1, 2, 3, 4])
        + _onehot(atom.GetHybridization(), HYBRIDISATIONS)
        + _onehot(atom.GetChiralTag(), CHIRAL_TAGS)
        + [float(atom.GetIsAromatic()), float(atom.IsInRing()), atom.GetMass() * 0.01]
    )


def bond_features(bond) -> list[float]:
    return (
        _onehot(bond.GetBondType(), BOND_TYPES)
        + _onehot(bond.GetStereo(), BOND_STEREO)
        + [float(bond.GetIsConjugated()), float(bond.IsInRing())]
    )


ATOM_DIM = len(atom_features(Chem.MolFromSmiles("CC").GetAtomWithIdx(0)))
BOND_DIM = len(bond_features(Chem.MolFromSmiles("CC").GetBondWithIdx(0)))


def featurise(smiles: str) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"unparsable SMILES: {smiles}")
    x = np.array([atom_features(a) for a in mol.GetAtoms()], dtype=np.float32)
    src, dst, edge = [], [], []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        feats = bond_features(bond)
        src += [i, j]           # both directions
        dst += [j, i]
        edge += [feats, feats]
    if not src:                 # single-atom molecule: keep a self loop so pooling works
        src, dst, edge = [0], [0], [[0.0] * BOND_DIM]
    return {"x": x,
            "src": np.array(src, dtype=np.int64),
            "dst": np.array(dst, dtype=np.int64),
            "edge": np.array(edge, dtype=np.float32)}


def collate(graphs: list[dict], device) -> dict:
    offsets, n = [], 0
    for g in graphs:
        offsets.append(n)
        n += len(g["x"])
    x = torch.from_numpy(np.concatenate([g["x"] for g in graphs])).to(device)
    src = torch.from_numpy(np.concatenate([g["src"] + o for g, o in zip(graphs, offsets)])).to(device)
    dst = torch.from_numpy(np.concatenate([g["dst"] + o for g, o in zip(graphs, offsets)])).to(device)
    edge = torch.from_numpy(np.concatenate([g["edge"] for g in graphs])).to(device)
    batch = torch.from_numpy(np.concatenate([np.full(len(g["x"]), i, dtype=np.int64)
                                             for i, g in enumerate(graphs)])).to(device)
    return {"x": x, "src": src, "dst": dst, "edge": edge, "batch": batch, "n_graphs": len(graphs)}


# --------------------------------------------------------------------------- #
# Layers
# --------------------------------------------------------------------------- #
def scatter_sum(values: torch.Tensor, index: torch.Tensor, size: int) -> torch.Tensor:
    out = values.new_zeros((size,) + values.shape[1:])
    return out.index_add_(0, index, values)


class GINLayer(nn.Module):
    """h'_v = MLP((1 + eps) h_v + sum_{u in N(v)} h_u)."""

    def __init__(self, dim: int, dropout: float):
        super().__init__()
        self.eps = nn.Parameter(torch.zeros(1))
        self.mlp = nn.Sequential(nn.Linear(dim, 2 * dim), nn.BatchNorm1d(2 * dim), nn.ReLU(),
                                 nn.Dropout(dropout), nn.Linear(2 * dim, dim))

    def forward(self, h, src, dst, edge_attr):
        agg = scatter_sum(h[src], dst, h.size(0))
        return self.mlp((1 + self.eps) * h + agg)


class GINELayer(nn.Module):
    """GIN with bond features: h'_v = MLP((1+eps) h_v + sum ReLU(h_u + W e_uv))."""

    def __init__(self, dim: int, dropout: float, bond_dim: int = BOND_DIM):
        super().__init__()
        self.eps = nn.Parameter(torch.zeros(1))
        self.edge = nn.Linear(bond_dim, dim)
        self.mlp = nn.Sequential(nn.Linear(dim, 2 * dim), nn.BatchNorm1d(2 * dim), nn.ReLU(),
                                 nn.Dropout(dropout), nn.Linear(2 * dim, dim))

    def forward(self, h, src, dst, edge_attr):
        messages = torch.relu(h[src] + self.edge(edge_attr))
        agg = scatter_sum(messages, dst, h.size(0))
        return self.mlp((1 + self.eps) * h + agg)


class MPNNLayer(nn.Module):
    """Edge-conditioned message passing with a GRU update (Gilmer-style)."""

    def __init__(self, dim: int, dropout: float, bond_dim: int = BOND_DIM):
        super().__init__()
        self.message = nn.Sequential(nn.Linear(2 * dim + bond_dim, dim), nn.ReLU(),
                                     nn.Dropout(dropout), nn.Linear(dim, dim))
        self.gru = nn.GRUCell(dim, dim)

    def forward(self, h, src, dst, edge_attr):
        messages = self.message(torch.cat([h[src], h[dst], edge_attr], dim=1))
        agg = scatter_sum(messages, dst, h.size(0))
        return self.gru(agg, h)


LAYERS = {"GIN": GINLayer, "GINE": GINELayer, "MPNN": MPNNLayer}


class GraphRegressor(nn.Module):
    def __init__(self, kind: str, dim: int = 128, layers: int = 4, dropout: float = 0.1):
        super().__init__()
        self.embed = nn.Linear(ATOM_DIM, dim)
        self.convs = nn.ModuleList([LAYERS[kind](dim, dropout) for _ in range(layers)])
        self.norms = nn.ModuleList([nn.BatchNorm1d(dim) for _ in range(layers)])
        self.head = nn.Sequential(nn.Linear(2 * dim, dim), nn.ReLU(), nn.Dropout(dropout), nn.Linear(dim, 1))

    def forward(self, b):
        h = self.embed(b["x"])
        for conv, norm in zip(self.convs, self.norms):
            h = h + torch.relu(norm(conv(h, b["src"], b["dst"], b["edge"])))  # residual
        size = b["n_graphs"]
        counts = scatter_sum(torch.ones_like(h[:, :1]), b["batch"], size).clamp(min=1)
        mean = scatter_sum(h, b["batch"], size) / counts
        maximum = h.new_full((size, h.size(1)), float("-inf")).index_reduce_(
            0, b["batch"], h, "amax", include_self=False)
        return self.head(torch.cat([mean, maximum], dim=1)).squeeze(-1)


# --------------------------------------------------------------------------- #
# Training
# --------------------------------------------------------------------------- #
def iterate(graphs, targets, indices, batch_size, device, shuffle, generator=None):
    order = indices[torch.randperm(len(indices), generator=generator).numpy()] if shuffle else indices
    for start in range(0, len(order), batch_size):
        chunk = order[start:start + batch_size]
        yield collate([graphs[i] for i in chunk], device), torch.from_numpy(np.ascontiguousarray(targets[chunk], dtype=np.float32)).to(device)


def train_once(graphs, y, fit, val, predict_on, kind, params, seed, device, max_epochs=300, patience=40):
    """Fit one model; select the epoch by validation RMSE only.

    Returns (predictions dict keyed like predict_on, best validation RMSE,
    chosen epoch, seconds).
    """
    t0 = time.perf_counter()
    torch.manual_seed(seed)
    np.random.seed(seed)
    generator = torch.Generator().manual_seed(seed)
    model = GraphRegressor(kind, params["dim"], params["layers"], params["dropout"]).to(device)
    optimiser = torch.optim.AdamW(model.parameters(), lr=params["lr"], weight_decay=params["weight_decay"])
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(optimiser, factor=0.5, patience=15)
    loss_fn = nn.MSELoss()

    def predict(indices):
        model.eval()
        out = np.empty(len(indices), dtype=np.float64)
        with torch.no_grad():
            for start in range(0, len(indices), 256):
                chunk = indices[start:start + 256]
                out[start:start + len(chunk)] = model(collate([graphs[i] for i in chunk], device)).float().cpu().numpy()
        return out

    best_rmse, best_epoch, best_state, stale = float("inf"), -1, None, 0
    for epoch in range(max_epochs):
        model.train()
        for batch, target in iterate(graphs, y, fit, params["batch_size"], device, True, generator):
            if batch["x"].size(0) < 2:      # batch normalisation needs >1 row
                continue
            optimiser.zero_grad(set_to_none=True)
            loss = loss_fn(model(batch), target)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            optimiser.step()
        current = rmse(y[val], predict(val))
        scheduler.step(current)
        if current < best_rmse - 1e-5:
            best_rmse, best_epoch, stale = current, epoch, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            stale += 1
            if stale >= patience:
                break
    model.load_state_dict(best_state)
    return ({name: predict(idx) for name, idx in predict_on.items()},
            best_rmse, best_epoch, round(time.perf_counter() - t0, 1))


GRID = [
    {"dim": 128, "layers": 4, "dropout": 0.1, "lr": 1e-3, "weight_decay": 1e-6, "batch_size": 64},
    {"dim": 128, "layers": 3, "dropout": 0.0, "lr": 1e-3, "weight_decay": 1e-6, "batch_size": 64},
    {"dim": 256, "layers": 4, "dropout": 0.2, "lr": 5e-4, "weight_decay": 1e-5, "batch_size": 64},
    {"dim": 64, "layers": 5, "dropout": 0.1, "lr": 1e-3, "weight_decay": 1e-6, "batch_size": 32},
]
SEEDS = [0, 1, 2]


def run_target_graph(path, out, seed, protocol, kinds, device, development=False,
                     max_epochs=300, patience=40, fast=False):
    t_start = time.perf_counter()
    data, X = load_target(path)
    y = data.y_p.to_numpy()
    cliff = data.cliff.to_numpy(bool)
    fit, val, cal, te = split_indices(data, seed, protocol)
    folder = out / path.stem / protocol / str(seed)
    folder.mkdir(parents=True, exist_ok=True)

    graphs = [featurise(s) for s in data.canonical]
    roles = {"val": val, "cal": cal} if development else {"val": val, "cal": cal, "test": te}

    # Local reference features serve the shared metric suite: the nearest
    # fingerprint reference defines directional agreement, and similarity feeds
    # the adaptive interval scale. A zero residual vector is passed, so for these
    # baselines the local scale reduces to 0.15 + (1 - similarity) and carries no
    # residual information. This is a deliberate limitation: unlike the
    # fingerprint methods, the graph models get no residual-informed interval
    # scale, and their only model-specific uncertainty signal is seed ensemble
    # disagreement, reported separately.
    feat = {name: local_features(X[idx], X[fit], y[fit], np.zeros(len(fit))) for name, idx in roles.items()}

    grid = GRID[:1] if fast else GRID
    audit = {"target": path.stem, "seed": seed, "protocol": protocol, "development": development,
             "device": str(device), "torch": torch.__version__, "python": platform.python_version(),
             "n_fit": len(fit), "n_val": len(val), "n_cal": len(cal), "n_test": len(te),
             "atom_dim": ATOM_DIM, "bond_dim": BOND_DIM, "max_epochs": max_epochs,
             "patience": patience, "grid": grid, "seeds": SEEDS, "models": {}}

    records = []
    rows, timings = [], {}
    for kind in kinds:
        # ---- configuration search on validation only ----
        search = []
        for params in grid:
            _, score, epoch, secs = train_once(graphs, y, fit, val, {}, kind, params, SEEDS[0],
                                               device, max_epochs, patience)
            search.append({"params": params, "validation_rmse": score, "best_epoch": epoch, "seconds": secs})
        best = min(search, key=lambda r: r["validation_rmse"])

        # ---- three initialisation seeds at the selected configuration ----
        per_seed, preds_by_seed = [], []
        for s in SEEDS:
            preds, score, epoch, secs = train_once(graphs, y, fit, val, roles, kind, best["params"],
                                                   s, device, max_epochs, patience)
            preds_by_seed.append(preds)
            per_seed.append({"seed": s, "validation_rmse": score, "best_epoch": epoch, "seconds": secs})
        audit["models"][kind] = {"search": search, "selected": best["params"], "per_seed": per_seed}

        named = {f"{kind}-s{p['seed']}": pred for p, pred in zip(per_seed, preds_by_seed)}
        named[f"{kind}-ens3"] = {r: np.mean([p[r] for p in preds_by_seed], axis=0) for r in roles}

        role = "val" if development else "test"
        for name, pred in named.items():
            for interval in ["constant", "local"]:
                sc = scale_local(feat["cal"]) if interval == "local" else np.ones(len(cal))
                sq = scale_local(feat[role]) if interval == "local" else np.ones(len(roles[role]))
                q = conformal_q(np.abs(y[cal] - pred["cal"]) / sc)
                lo, hi = pred[role] - q * sq, pred[role] + q * sq
                if not development:
                    records.append(pd.DataFrame({"smiles": data.canonical.iloc[roles[role]].to_numpy(),
                                                 "truth": y[roles[role]], "pred": pred[role], "method": name,
                                                 "interval": interval, "lo": lo, "hi": hi}))
                rows.append({"target": path.stem, "seed": seed, "protocol": protocol, "method": name,
                             "interval": interval, "partition": "validation" if development else "test",
                             **evaluate(y[roles[role]], pred[role], cliff[roles[role]], feat[role], lo, hi)})
        timings[kind] = round(sum(r["seconds"] for r in search) + sum(r["seconds"] for r in per_seed), 1)
        print(f"  {path.stem} {protocol} seed{seed} {kind}: val RMSE "
              f"{best['validation_rmse']:.4f} dim={best['params']['dim']} "
              f"layers={best['params']['layers']} ({timings[kind]}s)", flush=True)

    audit["timings_seconds"] = {**timings, "total": round(time.perf_counter() - t_start, 1)}
    (folder / "graph_audit.json").write_text(json.dumps(audit, indent=2, default=str))
    if records:
        pd.concat(records, ignore_index=True).to_csv(folder / "predictions.csv.gz", index=False)
    name = "graph_validation_metrics.csv" if development else "graph_metrics.csv"
    pd.DataFrame(rows).to_csv(folder / name, index=False)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results_graph"))
    parser.add_argument("--targets", nargs="*")
    parser.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    parser.add_argument("--protocols", nargs="+", choices=["official", "scaffold"], default=["official", "scaffold"])
    parser.add_argument("--models", nargs="+", default=["GIN", "GINE", "MPNN"], choices=list(LAYERS))
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--fast", action="store_true", help="One configuration only; for smoke tests and timing.")
    parser.add_argument("--max-epochs", type=int, default=300)
    parser.add_argument("--patience", type=int, default=40)
    parser.add_argument("--threads", type=int, default=0, help="torch CPU threads; 0 leaves the default.")
    args = parser.parse_args()

    if args.threads:
        torch.set_num_threads(args.threads)
    files = sorted(args.data.glob("CHEMBL*.csv"))
    if args.targets:
        files = [f for f in files if f.stem in args.targets]
    if not files:
        raise SystemExit("No benchmark CSVs found.")
    device = torch.device(args.device)
    failures = []
    for path in files:
        for protocol in args.protocols:
            for seed in args.seeds:
                try:
                    run_target_graph(path, args.out, seed, protocol, args.models, device,
                                     args.development, args.max_epochs, args.patience, args.fast)
                except Exception as exc:  # recorded, never silently dropped
                    failures.append({"target": path.stem, "protocol": protocol, "seed": seed, "error": repr(exc)})
                    print("FAILED", failures[-1], flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "graph_failures.json").write_text(json.dumps(failures, indent=2))
    if failures:
        raise SystemExit(f"{len(failures)} failed graph runs; see graph_failures.json")


if __name__ == "__main__":
    main()
