"""Run the GraphCliff architecture on this project's partitions, through this project's metrics.

Stage 3 asks whether the diagnostic survives a change of model family. GINE and MPNN answer that
for ordinary message passing; this file answers it for an architecture built specifically for
activity cliffs, and it does so without the two confounds that make published comparisons
unusable as evidence here:

* **the partitions are ours.** `GraphDataset` carves its own 10 % validation split out of the
  training partition, stratified on `cliff_mol`. This project never lets the cliff label choose a
  partition. Here the fit / validation / calibration / test indices come from
  `common.split_indices`, exactly as for every other model in the study.
* **the fitting data are equal.** GraphCliff is trained on the same 70 % of the training
  partition the kernel model gets, not on 90–100 % of it. An absolute error measured on more data
  is not a fair comparison, and `docs/protocols/EXTENSION_PROTOCOL.md` §4.2 forbids presenting one.

Everything else is the authors' own code, vendored unmodified under its MIT licence in
`../vendor/graphcliff/` — the featurisation, the collation, the architecture, the training step
with its MSE loss and gradient clipping. Only the warm-up cosine schedule is transcribed, from
`main.py`, with its parameters unchanged, because importing that module would pull in the
experiment driver.

The output is byte-compatible with `graph_models.run_target_graph`, so `run_extension_graph.py`
drives it with the same locking, validation and resumability, and `stage3_readout.py` reads it
with no special case: three seeds plus a three-seed ensemble, two interval rules, scored by
`common.evaluate`, with the conformal quantile taken from the calibration partition only.

Not a reimplementation, and not a reproduction of the published numbers either: those come from
90–100 % of the training partition under the authors' own split and are quoted as such.
"""
from __future__ import annotations

import json
import math
import os
import pathlib
import platform
import sys
import time

import numpy as np
import pandas as pd
import torch
from torch.optim import AdamW
from torch.utils.data import DataLoader

# The authors' own modules are vendored unmodified under MIT and are imported from that
# directory rather than installed, so the licence and the file hashes travel together. The
# location can be overridden for a checkout that keeps the vendor tree elsewhere.
VENDOR = pathlib.Path(os.environ.get(
    "GRAPHCLIFF_VENDOR",
    pathlib.Path(__file__).resolve().parents[3] / "vendor" / "graphcliff"))
if str(VENDOR) not in sys.path:
    sys.path.insert(0, str(VENDOR))

from activity_cliff.common import (conformal_q, evaluate as score_predictions, load_target,
                    local_features, rmse, scale_local, split_indices)

# vendored, unmodified
from dataset import collate_graphs
from dataset_utils import smiles_to_graph
from model import GraphCliffRegressor
from train import evaluate as predict_loader, train_one_epoch

KIND = "GraphCliff"
SEEDS = [0, 1, 2]

# The authors' defaults, from `main.py`'s argument parser, first; the two variants exist only so
# that the configuration is chosen on the validation partition rather than asserted, which is the
# rule every other model family in this study follows. Nothing here is tuned on test.
GRID = [
    {"hidden_size": 256, "num_layers": 3, "groups": 4, "mid_K": 3, "dropout": 0.0,
     "lr": 1e-4, "weight_decay": 1e-5, "batch_size": 128},
    {"hidden_size": 128, "num_layers": 3, "groups": 4, "mid_K": 3, "dropout": 0.1,
     "lr": 3e-4, "weight_decay": 1e-5, "batch_size": 128},
    {"hidden_size": 256, "num_layers": 2, "groups": 4, "mid_K": 5, "dropout": 0.0,
     "lr": 1e-4, "weight_decay": 1e-5, "batch_size": 64},
]
WARMUP_EPOCHS = 10
MIN_LR = 1e-6
MIN_DELTA = 1e-4


class WarmupCosineScheduler:
    """Transcribed from GraphCliff's `main.py`, parameters unchanged."""

    def __init__(self, optimizer, warmup_epochs, max_epochs, base_lr, min_lr=MIN_LR):
        self.optimizer = optimizer
        self.warmup_epochs = warmup_epochs
        self.max_epochs = max_epochs
        self.base_lr = base_lr
        self.min_lr = min_lr

    def step(self, epoch):
        if epoch < self.warmup_epochs:
            lr = self.base_lr * (epoch + 1) / self.warmup_epochs
        else:
            span = max(self.max_epochs - self.warmup_epochs, 1)
            progress = (epoch - self.warmup_epochs) / span
            lr = self.min_lr + 0.5 * (self.base_lr - self.min_lr) * (
                1 + math.cos(math.pi * min(progress, 1.0)))
        for group in self.optimizer.param_groups:
            group["lr"] = lr
        return lr


def standardise(y, fit):
    """Centre and scale the target using the fitting partition only.

    GraphCliff's own driver trains on MoleculeACE's `y` column, which is -log10(Ki/nM) and sits
    near -1.5; this project's convention is pKi, which sits near 7.5. The regression head is
    initialised near zero, so the same optimiser, learning rate and epoch budget that converge on
    their convention spend most of their steps walking the bias up on ours. Standardising removes
    an artefact of the convention without touching the architecture, the loss or the schedule, and
    the statistics come from the fitting partition alone.
    """
    centre = float(np.mean(y[fit]))
    scale = float(np.std(y[fit]))
    if not np.isfinite(scale) or scale < 1e-8:
        scale = 1.0
    return centre, scale


def _loader(graphs, indices, batch_size, shuffle, generator=None):
    subset = [graphs[i] for i in indices]
    return DataLoader(subset, batch_size=batch_size, shuffle=shuffle,
                      collate_fn=collate_graphs, num_workers=0, generator=generator)


def train_once(graphs, y, fit, val, roles, params, seed, device, max_epochs, patience,
               scale=1.0):
    """One fit on the fitting partition, early-stopped on validation only.

    `graphs` already carry the standardised target; `scale` converts a standardised RMSE back
    into log units so the audit and the configuration search are reported on the measured scale.
    """
    t0 = time.perf_counter()
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    np.random.seed(seed)
    generator = torch.Generator()
    generator.manual_seed(seed)

    model = GraphCliffRegressor(
        atom_in_dim=graphs[0].x.size(1), edge_dim=graphs[0].edge_attr.size(1),
        hidden_size=params["hidden_size"], num_layers=params["num_layers"],
        groups=params["groups"], mid_K=params["mid_K"], dropout=params["dropout"],
    ).to(device)
    optimizer = AdamW(model.parameters(), lr=params["lr"],
                      weight_decay=params["weight_decay"], betas=(0.9, 0.95))
    scheduler = WarmupCosineScheduler(optimizer, WARMUP_EPOCHS, max_epochs, params["lr"])

    train_loader = _loader(graphs, fit, params["batch_size"], True, generator)
    valid_loader = _loader(graphs, val, params["batch_size"], False)

    best_score, best_epoch, waited = float("inf"), 0, 0
    best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
    for epoch in range(max_epochs):
        scheduler.step(epoch)
        train_one_epoch(model, train_loader, optimizer, device)
        labels, preds = predict_loader(model, valid_loader, device)
        score = rmse(np.asarray(labels), np.asarray(preds)) * scale
        if score < best_score - MIN_DELTA:
            best_score, best_epoch, waited = score, epoch + 1, 0
            best_state = {k: v.detach().clone() for k, v in model.state_dict().items()}
        else:
            waited += 1
            if waited >= patience:
                break
    model.load_state_dict(best_state)

    out = {}
    for name, index in roles.items():
        _, preds = predict_loader(model, _loader(graphs, index, params["batch_size"], False), device)
        out[name] = np.asarray(preds, dtype=float)
    del model
    if device.type == "cuda":
        torch.cuda.empty_cache()
    return out, best_score, best_epoch, round(time.perf_counter() - t0, 1)


def run_target_graphcliff(path, out, seed, protocol, kinds, device, development=False,
                          max_epochs=100, patience=15, fast=False):
    """Signature-compatible with `graph_models.run_target_graph`.

    `kinds` is accepted for compatibility and must be `["GraphCliff"]`; the architecture is
    fixed. `max_epochs` and `patience` default to the authors' own 100 and 15.
    """
    if list(kinds) != [KIND]:
        raise ValueError(f"this bridge runs {KIND} only, asked for {kinds}")
    t_start = time.perf_counter()
    data, X = load_target(path)
    y = data.y_p.to_numpy()
    cliff = data.cliff.to_numpy(bool)
    fit, val, cal, test = split_indices(data, seed, protocol)
    folder = out / path.stem / protocol / str(seed)
    folder.mkdir(parents=True, exist_ok=True)

    centre, scale = standardise(y, fit)
    graphs = [smiles_to_graph(s, float((value - centre) / scale))
              for s, value in zip(data.canonical, y)]
    roles = {"val": val, "cal": cal} if development else {"val": val, "cal": cal, "test": test}

    # The shared metric suite needs the same local reference features every other family gets.
    # A zero residual vector is passed, exactly as `graph_models` does, so the adaptive interval
    # scale reduces to 0.15 + (1 - similarity) and carries no residual information.
    feat = {name: local_features(X[index], X[fit], y[fit], np.zeros(len(fit)))
            for name, index in roles.items()}

    grid = GRID[:1] if fast else GRID
    audit = {"target": path.stem, "seed": seed, "protocol": protocol,
             "development": development, "device": str(device), "torch": torch.__version__,
             "python": platform.python_version(), "architecture": KIND,
             "vendored_from": "vendor/graphcliff (MIT, unmodified)",
             "n_fit": len(fit), "n_val": len(val), "n_cal": len(cal), "n_test": len(test),
             "atom_dim": graphs[0].x.size(1), "bond_dim": graphs[0].edge_attr.size(1),
             "max_epochs": max_epochs, "patience": patience, "grid": grid, "seeds": SEEDS,
             "target_centre": centre, "target_scale": scale, "models": {}}

    search = []
    for params in grid:
        _, score, epoch, seconds = train_once(graphs, y, fit, val, {}, params, SEEDS[0],
                                              device, max_epochs, patience, scale)
        search.append({"params": params, "validation_rmse": score, "best_epoch": epoch,
                       "seconds": seconds})
    best = min(search, key=lambda r: r["validation_rmse"])

    per_seed, preds_by_seed = [], []
    for s in SEEDS:
        preds, score, epoch, seconds = train_once(graphs, y, fit, val, roles, best["params"],
                                                  s, device, max_epochs, patience, scale)
        # back to log units, so everything downstream sees the measured scale
        preds = {role: value * scale + centre for role, value in preds.items()}
        preds_by_seed.append(preds)
        per_seed.append({"seed": s, "validation_rmse": score, "best_epoch": epoch,
                         "seconds": seconds})
    audit["models"][KIND] = {"search": search, "selected": best["params"], "per_seed": per_seed}

    named = {f"{KIND}-s{record['seed']}": pred for record, pred in zip(per_seed, preds_by_seed)}
    named[f"{KIND}-ens3"] = {r: np.mean([p[r] for p in preds_by_seed], axis=0) for r in roles}

    role = "val" if development else "test"
    rows, records = [], []
    for name, pred in named.items():
        for interval in ("constant", "local"):
            sc = scale_local(feat["cal"]) if interval == "local" else np.ones(len(cal))
            sq = scale_local(feat[role]) if interval == "local" else np.ones(len(roles[role]))
            q = conformal_q(np.abs(y[cal] - pred["cal"]) / sc)
            lo, hi = pred[role] - q * sq, pred[role] + q * sq
            if not development:
                records.append(pd.DataFrame({
                    "smiles": data.canonical.iloc[roles[role]].to_numpy(),
                    "truth": y[roles[role]], "pred": pred[role], "method": name,
                    "interval": interval, "lo": lo, "hi": hi}))
            rows.append({"target": path.stem, "seed": seed, "protocol": protocol,
                         "method": name, "interval": interval,
                         "partition": "validation" if development else "test",
                         **score_predictions(y[roles[role]], pred[role], cliff[roles[role]],
                                             feat[role], lo, hi)})
        print(f"  {path.stem} {protocol} seed{seed} {name}: "
              f"RMSE {rows[-1]['rmse']:.4f} cliff {rows[-1]['cliff_rmse']:.4f}", flush=True)

    audit["timings_seconds"] = {
        KIND: round(sum(r["seconds"] for r in search) + sum(r["seconds"] for r in per_seed), 1),
        "total": round(time.perf_counter() - t_start, 1)}
    (folder / "graph_audit.json").write_text(json.dumps(audit, indent=2, default=str))
    if records:
        pd.concat(records, ignore_index=True).to_csv(folder / "predictions.csv.gz", index=False)
    name = "graph_validation_metrics.csv" if development else "graph_metrics.csv"
    pd.DataFrame(rows).to_csv(folder / name, index=False)
    return rows
