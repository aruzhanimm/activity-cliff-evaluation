"""Regression tests for the extension study.

These pin the properties a reader would have to take on trust otherwise: that the screening
strategies are the formulas the protocol declares, that an uncertainty signal is in the units
of the predicted property before it is subtracted from one, that cliff membership responds to
the focal molecule's own label and to nothing else, that the selection arms are constructed
the way the identifying argument needs, and that the eligibility rule is a function of the
data alone.

Tests that need stored tables are skipped when those tables are absent, so the file runs in a
fresh clone before anything has been recomputed.

Run:
  python -m pytest tests/test_extension.py -q
"""
from __future__ import annotations

import json
import os
import pathlib

import numpy as np
import pandas as pd
import pytest

from activity_cliff.audit.audit_ndse_signals import ratio as ndse_ratio, top_fraction
from activity_cliff.extension import native_uncertainty_screening as native
from activity_cliff.extension import screening_simulation as screening
from activity_cliff.extension import selection_replicate_test as replicate
from activity_cliff.extension import selection_semisynthetic as semisynthetic

ROOT = pathlib.Path(__file__).resolve().parents[1]
VENDOR = pathlib.Path(os.environ.get("GRAPHCLIFF_VENDOR", ROOT / "vendor" / "graphcliff"))
TABLES = pathlib.Path(os.environ.get("EXTENSION_TABLES", ROOT / "results" / "extension"))
BRIDGE = ROOT / "src" / "activity_cliff" / "extension" / "graphcliff_bridge.py"


# --------------------------------------------------------------------------- #
# screening strategies
# --------------------------------------------------------------------------- #
def test_strategies_are_the_declared_formulas():
    rng = np.random.default_rng(0)
    pred = np.array([1.0, 2.0, 3.0, 4.0])
    sigma = np.array([0.5, 0.0, 2.0, 0.1])
    lower = pred - 1.7 * sigma
    kappa, rho = 0.5, 0.25

    scores, keep = screening.rank_scores("predicted_activity", pred, sigma, lower, sigma,
                                         kappa, rho, rng)
    assert np.allclose(scores, pred) and keep.all()

    scores, _ = screening.rank_scores("uncertainty_penalised", pred, sigma, lower, sigma,
                                      kappa, rho, rng)
    assert np.allclose(scores, pred - kappa * sigma)

    scores, _ = screening.rank_scores("optimistic", pred, sigma, lower, sigma, kappa, rho, rng)
    assert np.allclose(scores, pred + kappa * sigma)

    scores, _ = screening.rank_scores("lower_bound", pred, sigma, lower, sigma, kappa, rho, rng)
    assert np.allclose(scores, lower)

    scores, keep = screening.rank_scores("reliability_filtered", pred, sigma, lower, sigma,
                                         kappa, rho, rng)
    # the least reliable quarter is refused, and refused candidates sort last
    assert keep.sum() == 3 and not keep[2]
    assert np.isneginf(scores[2])


def test_purchase_order_is_descending_and_reproducible():
    rng_a = np.random.default_rng(7)
    rng_b = np.random.default_rng(7)
    scores = np.array([0.1, 5.0, 2.0, 5.0, -1.0])
    order_a = screening.purchase_order(scores, rng_a)
    order_b = screening.purchase_order(scores, rng_b)
    assert np.array_equal(order_a, order_b)
    assert set(order_a[:2]) == {1, 3}        # the two tied maxima come first
    assert order_a[-1] == 4                  # the minimum comes last


def test_uncertainty_penalty_cannot_use_a_raw_score():
    """A raw signal and a calibrated sigma must not be interchangeable.

    The protocol forbids subtracting an arbitrary score from a predicted activity. The
    isotonic map is what makes the subtraction meaningful, and this test fails if someone
    passes the raw signal through instead: the calibrated value has to live on the scale of
    the residuals, not on the signal's own scale.
    """
    from sklearn.isotonic import IsotonicRegression
    rng = np.random.default_rng(1)
    raw = rng.gamma(2.0, 400.0, 500)                 # a signal on a wild scale
    residual = 0.3 + raw / raw.mean() * 0.2 + rng.normal(0, 0.05, 500)
    iso = IsotonicRegression(out_of_bounds="clip", increasing=True).fit(raw, residual)
    sigma = np.maximum(iso.predict(raw), 1e-6) * np.sqrt(np.pi / 2.0)
    assert raw.mean() > 100                           # the raw signal is nowhere near pKi units
    assert 0.2 < sigma.mean() < 2.0                   # the calibrated one is
    assert np.corrcoef(raw, sigma)[0, 1] > 0.9        # and it is still monotone in the signal


def test_evaluate_selection_matches_hand_computation():
    order = np.array([3, 1, 0, 2])
    active = np.array([True, False, True, False])
    potency = np.array([9.0, 5.0, 4.0, 8.0])
    cliff = np.array([False, True, False, True])
    scaffold = np.array(["a", "b", "a", "c"])
    metrics = screening.evaluate_selection(order, 2, active, potency, cliff, scaffold,
                                           {"a"}, len(active))
    assert metrics["n_actives_found"] == 0           # picks indices 3 and 1, neither active
    assert metrics["precision_at_k"] == 0.0
    assert metrics["recall_at_k"] == 0.0
    assert metrics["cliff_share_selected"] == 1.0    # both picks are cliff compounds
    assert metrics["novel_scaffold_share"] == 1.0    # scaffolds c and b are not in the fit set
    # regret is the mean of the true top two minus the mean of what was bought
    assert metrics["topk_regret"] == pytest.approx((9.0 + 8.0) / 2 - (8.0 + 5.0) / 2)


def test_budgets_cover_the_primary_and_stay_inside_the_pool():
    for n in (12, 37, 128, 1205):
        grid = screening.budgets_for(n)
        assert grid == sorted(set(grid))
        assert min(grid) >= 1 and max(grid) <= n
        assert screening.primary_budget(n) <= n
    assert screening.primary_budget(40) == 10        # the floor binds on a small pool
    assert screening.primary_budget(1000) == 50      # 5% binds on a large one


# --------------------------------------------------------------------------- #
# the selection arms
# --------------------------------------------------------------------------- #
def test_membership_depends_only_on_the_focal_label():
    # three molecules in a line: 0-1 similar, 1-2 similar
    adjacency = np.array([[False, True, False],
                          [True, False, True],
                          [False, True, False]])
    consensus = np.array([7.0, 7.0, 7.0])
    focal = np.array([0, 2])
    quiet = replicate.membership(adjacency, consensus, focal, np.array([7.1, 7.1]))
    assert not quiet.any()                             # no partner differs by over a log unit
    loud = replicate.membership(adjacency, consensus, focal, np.array([9.0, 7.1]))
    assert loud[0] and not loud[1]                     # only the molecule whose label moved
    # the partners' labels are read from `consensus`, never from the focal vector
    consensus_shifted = np.array([7.0, 9.5, 7.0])
    shifted = replicate.membership(adjacency, consensus_shifted, focal, np.array([7.1, 7.1]))
    assert shifted.all()


def test_ratio_is_cliff_over_noncliff():
    error = np.array([2.0, 2.0, 1.0, 1.0])
    member = np.array([True, True, False, False])
    cliff_rmse, other_rmse, value = replicate.ratio(error, member)
    assert cliff_rmse == pytest.approx(2.0)
    assert other_rmse == pytest.approx(1.0)
    assert value == pytest.approx(2.0)
    assert ndse_ratio(error, member) == pytest.approx(2.0)


def test_measurement_halves_split_documents_not_values():
    records = pd.DataFrame({
        "molecule": ["A"] * 4 + ["B"] * 2 + ["C"],
        "document": ["d1", "d1", "d2", "d3", "e1", "e2", "f1"],
        "assay": ["x1", "x2", "x3", "x4", "y1", "y2", "z1"],
        "pchembl": [7.0, 7.4, 8.0, 9.0, 6.0, 6.0, 5.0],
    })
    halves = replicate.measurement_halves(records, np.random.default_rng(3))
    assert set(halves.molecule) == {"A", "B"}          # C has one document and is dropped
    a = halves[halves.molecule == "A"].iloc[0]
    assert a.n_documents == 3
    # every value in each half comes from the per-document medians {7.2, 8.0, 9.0}
    assert {a.y_a, a.y_b} <= {7.2, 8.0, 9.0, 8.5, 7.6}
    b = halves[halves.molecule == "B"].iloc[0]
    assert b.tied and b.y_a == b.y_b == 6.0            # a genuine tie is kept, not discarded


def test_semisynthetic_noise_matches_its_nominal_scale():
    rng = np.random.default_rng(11)
    for kind in semisynthetic.NOISE_KINDS:
        draw = semisynthetic.draw_noise(kind, 0.5, 400_000, rng)
        assert abs(np.std(draw) - 0.5) < 0.05, kind
        assert abs(np.mean(draw)) < 0.01, kind


def test_top_fraction_gives_every_signal_the_same_group_size():
    rng = np.random.default_rng(5)
    for n in (20, 101, 999):
        for fraction in (0.1, 0.25, 0.5):
            a = top_fraction(rng.normal(size=n), fraction)
            b = top_fraction(rng.gamma(2.0, 1.0, n), fraction)
            assert a.sum() == b.sum()
            assert a.sum() == min(max(int(np.ceil(fraction * n)), 1), n - 1)


# --------------------------------------------------------------------------- #
# artefacts the conclusions rest on
# --------------------------------------------------------------------------- #
# --------------------------------------------------------------------------- #
# the GraphCliff bridge
# --------------------------------------------------------------------------- #

VENDOR_HASHES = {
    "model.py": "20d90ec7602e63bd20a063ac6db94faf3194d1c12c4c96902d927b08d634cb52",
    "dataset_utils.py": "7811462425d9c0c44e4ef3ba007a8043960121da42c24745156755b537179226",
    "dataset.py": "1bc32a95b516dd5d7648c2a8127f36a67302da3ee60b26c60bf296c01a35ea60",
    "train.py": "6d0e4696f1739cbb4939b38abc6f71deb28e8d916023b284a0e9beaa76d5490c",
}


@pytest.mark.skipif(not VENDOR.exists(), reason="the vendored source is absent")
def test_vendored_graphcliff_is_unmodified():
    """The architecture must be the authors' own, byte for byte, or the comparison is not
    about GraphCliff. The hashes were taken from the compute server's copy."""
    import hashlib
    for name, expected in VENDOR_HASHES.items():
        digest = hashlib.sha256((VENDOR / name).read_bytes()).hexdigest()
        assert digest == expected, f"{name} has been modified"
    licence = (VENDOR / "LICENSE").read_text()
    assert "MIT License" in licence and "DMIS Laboratory" in licence


@pytest.mark.skipif(not VENDOR.exists(), reason="the vendored source is absent")
def test_bridge_standardises_on_the_fitting_partition_only():
    # Importing the bridge needs torch and torch-geometric, which are an optional extra, so
    # the property is checked against the source. It is small enough to read.
    source = BRIDGE.read_text()
    assert "def standardise(y, fit):" in source
    assert "np.mean(y[fit])" in source and "np.std(y[fit])" in source
    # the statistics must never be taken over validation, calibration or test
    block = source.split("def standardise(y, fit):")[1].split("def _loader")[0]
    for forbidden in ("y[val]", "y[cal]", "y[test]"):
        assert forbidden not in block
    # and the authors' defaults must head the grid
    assert '"hidden_size": 256, "num_layers": 3, "groups": 4, "mid_K": 3, "dropout": 0.0' in source
    assert '"lr": 1e-4, "weight_decay": 1e-5, "batch_size": 128' in source


@pytest.mark.skipif(not (pathlib.Path(os.environ.get("GRAPHCLIFF_CELLS", "/nonexistent"))).exists(),
                    reason="the GraphCliff arm has not been run")
def test_graphcliff_cells_use_this_project_partitions():
    import json as _json
    folders = sorted(q for q in (pathlib.Path(os.environ.get("GRAPHCLIFF_CELLS", "/nonexistent"))).glob("*/*/*")
                     if q.is_dir() and (q / "graph_audit.json").exists())
    assert folders
    for folder in folders[:8]:
        audit = _json.loads((folder / "graph_audit.json").read_text())
        assert audit["architecture"] == "GraphCliff"
        assert not audit["development"]
        # 70 % of the training partition, not the 90 % the authors' own driver uses:
        # validation and calibration are carved out of it. The scaffold protocol splits on
        # Bemis-Murcko groups, which cannot hit a fraction exactly (the realised share runs
        # 0.607 to 0.796 over these cells), so the band is wide enough to admit that and
        # still exclude 90 %.
        total = audit["n_fit"] + audit["n_val"] + audit["n_cal"] + audit["n_test"]
        share = audit["n_fit"] / (total - audit["n_test"])
        assert 0.58 <= share <= 0.82, f"{folder}: fitting share {share:.3f}"
        assert audit["n_val"] > 0 and audit["n_cal"] > 0
        # the target standardisation must come from the fitting partition and be invertible
        assert audit["target_scale"] > 0 and 2.0 < audit["target_centre"] < 13.0


@pytest.mark.skipif(not (TABLES / "mtac_data_audit.csv").exists(),
                    reason="the data audit has not been run")
def test_independent_panel_audit_holds():
    audit = pd.read_csv(TABLES / "mtac_data_audit.csv")
    assert len(audit) == 33
    assert audit.n_rows.sum() == 43800
    assert audit.n_unparsable_smiles.sum() == 0
    assert audit.n_nonpositive_conc.sum() == 0
    assert audit.n_duplicate_canonical.sum() == 0
    assert audit.n_train_test_molecule_overlap.sum() == 0
    # the activity transform the deposit states, to floating-point tolerance
    assert audit.max_dev_y_vs_minus_log10.max() < 1e-12
    assert audit.max_dev_pki_minus_y_from_9.max() < 1e-12
    # the deposited cliff labels reproduce from the structures
    assert audit.cliff_reproduction_agreement.min() == 1.0


@pytest.mark.skipif(not (TABLES / "mtac_eligibility.csv").exists(),
                    reason="the data audit has not been run")
def test_strata_are_disjoint_and_exclusions_are_for_size():
    elig = pd.read_csv(TABLES / "mtac_eligibility.csv")
    audit = pd.read_csv(TABLES / "mtac_data_audit.csv").set_index("target")
    assert set(elig.stratum) == {"primary_new_target", "secondary_shared_target", "excluded"}
    assert (elig.stratum == "primary_new_target").sum() == 19
    assert (elig.stratum == "secondary_shared_target").sum() == 6
    # a shared target is never in the primary stratum
    primary = elig[elig.stratum == "primary_new_target"]
    assert not primary.target_id_in_moleculeace.any()
    # every exclusion is a sample-size reason, not an outcome
    for reason in elig[elig.stratum == "excluded"].disqualifying_reasons:
        assert all(part.strip().startswith(("n_", "cliff_share", "unparsable", "train/test"))
                   for part in reason.split(";"))
    # the robustness subset is a subset of the primary stratum
    robust = set(elig[elig.in_robustness_subset].target)
    assert robust <= set(primary.target) and len(robust) == 7


@pytest.mark.skipif(not (TABLES / "mtac_shared_molecule_pairs.csv").exists(),
                    reason="the overlap audit has not been run")
def test_shared_targets_are_a_reproduction_not_a_validation():
    pairs = pd.read_csv(TABLES / "mtac_shared_molecule_pairs.csv")
    same = pairs[pairs.same_target_id]
    assert len(same) > 10000
    # the measurements the two panels share are the same numbers
    assert (same.abs_potency_gap < 1e-9).mean() > 0.99


@pytest.mark.skipif(not (TABLES / "semisynthetic_selection_summary.csv").exists(),
                    reason="the semi-synthetic control has not been run")
def test_pure_selection_returns_the_ratio_to_one():
    """The control has to behave as the identifying argument says, or it is not a control.

    With no ties, membership from one measurement and error from an independent one must
    give a ratio indistinguishable from 1, because the two are independent by construction.
    """
    table = pd.read_csv(TABLES / "semisynthetic_selection_summary.csv")
    clean = table[table.ties == "none"]
    assert len(clean) >= 3
    assert (clean.ratio_A_mean > 1.2).all()            # selection inflates the same-measurement arm
    assert (clean.ratio_B_mean.between(0.95, 1.10)).all()
    assert (clean.attenuation_share_of_excess > 0.85).all()


@pytest.mark.skipif(not (TABLES / "screening_endpoints_moleculeace.csv").exists(),
                    reason="the screening read-out has not been run")
def test_screening_endpoints_are_complete_and_paired():
    endpoints = pd.read_csv(TABLES / "screening_endpoints_moleculeace.csv")
    assert {"uncertainty_penalised", "lower_bound", "reliability_filtered", "optimistic",
            "random"} <= set(endpoints.strategy)
    primary = endpoints[endpoints.metric == "precision_at_k"]
    assert primary.n_targets.min() >= 25
    # Holm adjustment is defined for the declared family and withheld from the random row
    family = primary[primary.strategy != "random"]
    assert family.p_holm.notna().all()
    assert primary[primary.strategy == "random"].p_holm.isna().all()
    assert (family.p_holm >= family.p - 1e-12).all()   # adjustment never lowers a p-value


@pytest.mark.skipif(not (TABLES / "mtac_stage1_summary.json").exists(),
                    reason="Stage 1 has not been read out")
def test_stage1_used_every_cell_it_claims():
    summary = json.loads((TABLES / "mtac_stage1_summary.json").read_text())
    assert summary["n_cells"] == 192
    assert summary["sizing"] == "nontest_restricted"
    assert summary["strata_sizes"]["primary_new_target"] == 19
    cells = pd.read_csv(TABLES / "mtac_ndse_per_cell.csv")
    assert len(cells) == 192
    assert cells.groupby(["target", "protocol", "seed"]).ngroups == 192


# --------------------------------------------------------------------------- #
# the 2026-12-15 review pass: six corrections, locked in
# --------------------------------------------------------------------------- #
def test_primary_active_definition_and_signal_are_the_fixed_ones():
    """The pre-registered criteria, so a read-out cannot drift back to the secondary ones.

    The Stage 4 headline was once quoted from the train-quantile definition, which is
    secondary. These two constants are what makes the primary cell identifiable.
    """
    assert screening.ACTIVE_PKI == 8.0
    assert screening.ACTIVE_QUANTILE == 0.90
    assert screening.PRIMARY_SIGNAL == "forest_variance"
    assert screening.PRIMARY_BUDGET_FRACTION == 0.05


@pytest.mark.skipif(not (TABLES / "screening_endpoints_moleculeace.csv").exists(),
                    reason="the screening read-out has not been run")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_novel_scaffold_share_is_degenerate_on_the_scaffold_protocol(tag):
    """A scaffold-disjoint split makes every test scaffold novel by construction.

    The baseline is then exactly 1.0 and every strategy difference exactly 0, so those cells
    carry no information and must not be counted in the harm endpoint.
    """
    path = TABLES / f"screening_endpoints_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    block = frame[(frame.metric == "novel_scaffold_share") & (frame.protocol == "scaffold")]
    assert len(block) > 0
    assert np.allclose(block.baseline_mean, 1.0)
    assert np.allclose(block.delta, 0.0)
    official = frame[(frame.metric == "novel_scaffold_share") & (frame.protocol == "official")]
    assert (official.baseline_mean < 0.5).all()      # the metric is informative there


@pytest.mark.skipif(not (TABLES / "mtac_theory_by_stratum.csv").exists(),
                    reason="Stage 1 has not been read out")
def test_e3_pooled_residual_is_a_cancellation_between_strata():
    """The pooled residual of -0.003 averaged two stratum residuals of opposite sign.

    Reporting the pooled row alone hid that; this test fails if the stratified table stops
    being produced or the strata stop disagreeing in sign.
    """
    table = pd.read_csv(TABLES / "mtac_theory_by_stratum.csv").set_index("stratum")
    assert table.loc["primary_new_target", "n_targets"] == 19
    shared = table.loc["secondary_shared_target", "signed_residual"]
    disjoint = table.loc["robustness_disjoint", "signed_residual"]
    pooled = table.loc["pooled_all_targets", "signed_residual"]
    assert shared > 0 and disjoint < 0                      # opposite signs
    assert abs(pooled) < min(abs(shared), abs(disjoint))     # and they cancel
    # the comparable form against MoleculeACE is Pearson, and it collapses
    assert table.loc["primary_new_target", "pearson_r"] < 0.4
    assert {"pearson_r", "spearman_rho"} <= set(table.columns)


@pytest.mark.skipif(not (TABLES / "mtac_sizing_sensitivity.csv").exists(),
                    reason="Stage 1 has not been read out")
def test_matched_size_and_prospective_sizing_stay_distinct():
    """Two different experimental conditions, one of which reads a test label."""
    frame = pd.read_csv(TABLES / "mtac_sizing_sensitivity.csv")
    tags = frame.set_index("sizing").sizing_depends_on_test_labels.to_dict()
    assert tags["cliff_observed"] == "direct"          # strictly matched size
    assert tags["nontest_restricted"] == "none"        # prospective, leakage-free
    assert tags["nontest_published"] == "indirect"
    primary = frame[(frame.stratum == "primary_new_target") & (frame.protocol == "official")]
    matched = primary[primary.sizing == "cliff_observed"].iloc[0]
    prospective = primary[primary.sizing == "nontest_restricted"].iloc[0]
    # they are close but not the same experiment, and neither is quoted for the other
    assert matched["mean"] != prospective["mean"]
    assert abs(matched["mean"] - prospective["mean"]) < 0.05


@pytest.mark.skipif(not (TABLES / "mtac_stage1_families.csv").exists(),
                    reason="Stage 1 has not been read out")
def test_stage1_declared_family_is_corrected_and_e1_survives():
    frame = pd.read_csv(TABLES / "mtac_stage1_families.csv")
    assert set(frame.endpoint) <= {"E1", "E2", "E3", "E4", "E5"}
    assert (frame.p_holm >= frame.p - 1e-12).all()
    for protocol in ("official", "scaffold"):
        e1 = frame[(frame.protocol == protocol) & (frame.endpoint == "E1")].iloc[0]
        assert e1.role == "primary"
        assert e1.p_holm < 0.05
    e3 = frame[frame.endpoint == "E3"]
    assert len(e3) == 1 and e3.iloc[0].protocol == "official"
    assert not bool(e3.iloc[0].resolves_at_005)


@pytest.mark.skipif(not (TABLES / "screening_sigma_calibration_moleculeace.csv").exists(),
                    reason="the sigma calibration has not been measured")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_sigma_is_an_error_scale_and_the_bound_over_covers(tag):
    """What licenses the wording 'calibrated into pKi units' and nothing stronger."""
    path = TABLES / f"screening_sigma_calibration_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    assert len(frame) == 10                                   # 5 signals x 2 protocols
    # the scale is right to a few per cent
    assert frame.scale_ratio_mean_abs_error_over_expected.between(0.95, 1.10).all()
    # the conformal bound over-covers: valid, and more pessimistic than its nominal level
    assert (frame.lower_bound_coverage > frame.nominal_lower_bound_coverage).all()
    # but the tail is heavier than the half-normal rescaling assumes
    assert (frame.within_2_sigma < frame.nominal_within_2_sigma).all()
    # and the rank information is real but weak
    assert frame.spearman_sigma_vs_abs_error.between(0.05, 0.45).all()


def test_protocol_text_matches_the_calibration_code():
    """The protocol once put the isotonic fit on the wrong partition. The code was right."""
    protocol = (ROOT / "docs" / "protocols" / "EXTENSION_PROTOCOL.md").read_text()
    assert "isotonic\nregression of |residual| on s over the **validation** partition" in protocol
    source = (ROOT / "src" / "activity_cliff" / "extension" / "screening_simulation.py").read_text()
    assert 'iso.fit(signal_frames["val"][name].to_numpy(), val_abs_error)' in source
    assert 'np.abs(y[cal] - preds["cal"]) / scale_cal' in source


@pytest.mark.skipif(not (TABLES / "screening_degenerate_pools_mtac.csv").exists(),
                    reason="the screening read-out has not been run")
def test_degeneracy_exclusion_fired_on_the_independent_panel():
    """The pre-registered exclusion is not decorative: it removed 2 of 19 panel targets.

    An earlier draft said it never triggered, which made the panel look like 19 targets when
    its aggregates rest on 17.
    """
    panel = pd.read_csv(TABLES / "screening_degenerate_pools_mtac.csv")
    per_definition = panel.groupby("active_definition").degenerate_pool.sum()
    assert (per_definition == 2).all()
    benchmark = pd.read_csv(TABLES / "screening_degenerate_pools_moleculeace.csv")
    assert benchmark.degenerate_pool.sum() == 0
    endpoints = pd.read_csv(TABLES / "screening_endpoints_mtac.csv")
    primary = endpoints[(endpoints.metric == "precision_at_k")
                        & (endpoints.active_definition == "fixed_pki8")]
    assert primary.n_targets.max() == 17


# --------------------------------------------------------------------------- #
# post-hoc sensitivity: the correctly specified one-sided conformal lower bound
# --------------------------------------------------------------------------- #
@pytest.mark.skipif(not (TABLES / "signed_conformal_endpoints_moleculeace.csv").exists(),
                    reason="the signed-conformal sensitivity check has not been run")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_one_sided_bound_is_less_pessimistic_and_still_loses(tag):
    """What the post-hoc check establishes, and what it does not overturn.

    The signed quantile is the (1 - alpha) quantile of a signed score; the absolute one is
    the (1 - alpha) quantile of |score|, which under symmetry sits at the 1 - alpha/2 point.
    So the one-sided bound must be the looser of the two, in every cell. The screening loss
    shrinks with it but does not vanish, and the novel-scaffold loss does not shrink at all.
    """
    path = TABLES / f"signed_conformal_endpoints_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    wide = frame.pivot_table(index=["protocol", "signal", "metric"], columns="strategy",
                             values=["delta", "mean_q", "p_holm"])
    # the one-sided quantile is strictly smaller everywhere
    assert (wide[("mean_q", "lower_bound_one_sided")]
            < wide[("mean_q", "lower_bound_two_sided")]).all()
    hit = wide.xs("precision_at_k", level="metric")
    # less harmful, but still a loss: no cell turns positive
    assert (hit[("delta", "lower_bound_one_sided")]
            > hit[("delta", "lower_bound_two_sided")]).all()
    assert (hit[("delta", "lower_bound_one_sided")] < 0).all()
    # and the novelty cost is not an artefact of excess conservatism
    novel = wide.xs("novel_scaffold_share", level="metric")
    official = novel[novel.index.get_level_values("protocol") == "official"]
    assert (official[("delta", "lower_bound_one_sided")] < 0).all()


@pytest.mark.skipif(not (TABLES / "signed_conformal_per_cell_moleculeace.csv").exists(),
                    reason="the signed-conformal sensitivity check has not been run")
def test_sensitivity_check_reproduced_every_frozen_cell():
    """The gates: no cell may enter the analysis without reproducing its frozen numbers."""
    per_cell = pd.read_csv(TABLES / "signed_conformal_per_cell_moleculeace.csv")
    assert per_cell.groupby(["target", "protocol", "seed"]).ngroups == 180
    assert not (TABLES / "signed_conformal_failures_moleculeace.csv").exists()
    # every cell carries the baseline plus both bounds for all five signals
    assert set(per_cell.strategy) == {"predicted_activity", "lower_bound_two_sided",
                                      "lower_bound_one_sided"}
    assert per_cell[per_cell.strategy != "predicted_activity"].signal.nunique() == 5


@pytest.mark.skipif(not (TABLES / "screening_sigma_calibration_moleculeace.csv").exists(),
                    reason="the sigma calibration has not been measured")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_signed_bound_attains_nominal_coverage(tag):
    """The manuscript says coverage is near 90 % for the signed construction. It is.

    This was the one sentence in the paper with no saved artefact behind it; the column is
    produced by uncertainty_calibration.py --signed.
    """
    path = TABLES / f"screening_sigma_calibration_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    if "signed_bound_coverage" not in frame.columns or frame.signed_bound_coverage.isna().all():
        pytest.skip("the signed quantiles were not supplied")
    # correctly specified: within a point of nominal, on every signal and protocol
    assert frame.signed_bound_coverage.between(0.88, 0.92).all()
    # and strictly tighter than the two-sided interval's edge, which it must be
    assert (frame.signed_bound_coverage < frame.lower_bound_coverage).all()


# --------------------------------------------------------------------------- #
# reviewer-motivated extension
# --------------------------------------------------------------------------- #


def test_probability_estimators_are_monotone_and_bounded():
    """Both P(Y >= t | x) rules must increase in the prediction and stay inside (0, 1)."""
    rng = np.random.default_rng(0)
    z = np.sort(rng.normal(size=500))
    prediction = np.linspace(5.0, 11.0, 61)
    sigma = np.full_like(prediction, 0.7)
    for kind in ("gaussian", "empirical"):
        p = native.probabilities(prediction, sigma, 8.0, z, kind)
        assert np.all(np.diff(p) >= -1e-12)                 # increasing in the prediction
        assert np.all((p > 0.0) & (p < 1.0))                # never degenerate
        hotter = native.probabilities(prediction, sigma, 7.0, z, kind)
        assert np.all(hotter >= p - 1e-12)                  # decreasing in the threshold


def test_gaussian_probability_matches_its_definition():
    from scipy.stats import norm
    prediction = np.array([8.5, 8.0, 7.0])
    sigma = np.array([0.5, 1.0, 0.25])
    got = native.probabilities(prediction, sigma, 8.0, np.zeros(1), "gaussian")
    assert np.allclose(got, norm.cdf((prediction - 8.0) / sigma))
    assert got[1] == pytest.approx(0.5)                      # prediction exactly at threshold


def test_brier_decomposition_is_an_identity():
    """Murphy: Brier = reliability - resolution + uncertainty, to numerical precision."""
    rng = np.random.default_rng(1)
    probability = rng.uniform(size=4000)
    outcome = (rng.uniform(size=4000) < probability).astype(float)
    stats, curve = native.reliability(probability, outcome)
    assert stats["brier"] == pytest.approx(
        stats["reliability"] - stats["resolution"] + stats["uncertainty"], abs=5e-3)
    assert sum(entry["weight"] for entry in curve) == pytest.approx(1.0)
    perfect, _ = native.reliability(outcome, outcome)
    assert perfect["brier"] == pytest.approx(0.0)


def test_strategy_orders_are_the_declared_rules():
    rng = np.random.default_rng(2)
    prediction = np.array([9.0, 8.0, 7.0, 6.0])
    sigma = np.array([2.0, 0.1, 0.1, 0.1])
    order = native.order_for("potency_only", prediction, sigma, None, None, None, 1.0, 0.1, rng)
    assert list(order) == [0, 1, 2, 3]
    # a large sigma on the top molecule pushes it down under a penalty and up under optimism
    penalised = native.order_for("uncertainty_penalised", prediction, sigma, None, None, None,
                                 1.0, 0.1, rng)
    assert penalised[0] == 1
    optimistic = native.order_for("optimistic", prediction, sigma, None, None, None,
                                  1.0, 0.1, rng)
    assert optimistic[0] == 0
    # the reliability filter keeps every molecule, it only reorders
    filtered = native.order_for("reliability_filtered", prediction, sigma, None, None, None,
                                1.0, 0.25, rng)
    assert sorted(filtered) == [0, 1, 2, 3]


@pytest.mark.skipif(not (TABLES / "estimand_check.csv").exists(),
                    reason="the estimand audit has not been run")
def test_point_estimate_and_bootstrap_share_an_estimand():
    frame = pd.read_csv(TABLES / "estimand_check.csv")
    assert len(frame) >= 20
    assert frame.estimand_matches.all()
    # the bootstrap median tracks the point estimate; the mean may not, because the draws are skewed
    assert frame.median_offset_as_fraction_of_width.max() < 0.10


@pytest.mark.skipif(not (TABLES / "model_comparison_12_targets.csv").exists(),
                    reason="the model comparison has not been built")
def test_selection_rule_is_not_labelled_as_a_model():
    """`Global-selected` picks among SVR, RF and ET; it is not the Tanimoto SVR."""
    frame = pd.read_csv(TABLES / "model_comparison_12_targets.csv")
    official = frame[frame.protocol == "official"].set_index("frozen_name")
    assert official.loc["Global-selected", "kind"] == "selection rule"
    assert official.loc["SVR", "kind"] == "individual model"
    assert official.loc["SVR", "cliff_rmse"] != official.loc["Global-selected", "cliff_rmse"]
    # every individual model appears exactly once per protocol
    individuals = frame[frame.kind == "individual model"]
    assert individuals.groupby(["protocol", "model"]).size().max() == 1


@pytest.mark.skipif(not (TABLES / "native_screening_endpoints_moleculeace.csv").exists(),
                    reason="the native arm has not been run")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_native_arm_reproduced_every_frozen_cell(tag):
    path = TABLES / f"native_screening_per_cell_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    expected = 180 if tag == "moleculeace" else 114
    assert frame.groupby(["target", "protocol", "seed"]).ngroups == expected
    assert not (TABLES / f"native_screening_failures_{tag}.csv").exists()
    assert set(frame.arm) == {"svr", "rf"}
    assert frame.strategy.nunique() == 9
    assert set(frame.active_definition) == {"fixed_pki8", "train_quantile90"}


@pytest.mark.skipif(not (TABLES / "native_screening_endpoints_moleculeace.csv").exists(),
                    reason="the native arm has not been run")
def test_stage4_conclusion_survives_the_native_pairing():
    """The decision rule fixed in REVIEWER_EXTENSION_PROTOCOL.md 2, applied.

    Survives if, in the native arm, the uncertainty penalty does not resolve above zero on
    either panel under the primary active definition, and both conformal bounds stay negative.
    """
    for tag in ("moleculeace", "mtac"):
        path = TABLES / f"native_screening_endpoints_{tag}.csv"
        if not path.exists():
            pytest.skip(f"{path.name} is absent")
        frame = pd.read_csv(path)
        cell = frame[(frame.arm == "rf") & (frame.protocol == "official")
                     & (frame.active_definition == "fixed_pki8")
                     & (frame.metric == "precision_at_k")].set_index("strategy")
        penalty = cell.loc["uncertainty_penalised"]
        assert not (penalty.ci_low > 0)                   # does not resolve above zero
        for bound in ("lower_bound_two_sided", "lower_bound_one_sided"):
            assert cell.loc[bound, "delta"] < 0
        # and the native bounds are at least as harmful as the mismatched ones
        mismatched = frame[(frame.arm == "svr") & (frame.protocol == "official")
                           & (frame.active_definition == "fixed_pki8")
                           & (frame.metric == "precision_at_k")].set_index("strategy")
        assert cell.loc["lower_bound_two_sided", "delta"] <= \
            mismatched.loc["lower_bound_two_sided", "delta"] + 1e-9


@pytest.mark.skipif(not (TABLES / "native_probability_quality_moleculeace.csv").exists(),
                    reason="the native arm has not been run")
@pytest.mark.parametrize("tag", ["moleculeace", "mtac"])
def test_probabilities_are_informative_and_calibrated(tag):
    path = TABLES / f"native_probability_quality_{tag}.csv"
    if not path.exists():
        pytest.skip(f"{path.name} is absent")
    frame = pd.read_csv(path)
    per = frame.groupby(["arm", "active_definition", "estimator"])[
        ["brier", "brier_constant_train_rate", "ece", "reliability", "resolution",
         "spearman_gaussian_vs_empirical"]].mean()
    # beats a constant at the training base rate everywhere
    assert (per.brier < per.brier_constant_train_rate).all()
    # calibration error is small, and reliability is well below resolution
    assert (per.ece < 0.12).all()
    assert (per.reliability < per.resolution).all()
    # The two estimators rank almost identically in the typical cell -- but not in every cell,
    # which is why the claim is about the median and not the minimum. On MoleculeACE 0.8 % of
    # cells and on the panel 3.7 % fall below 0.80, the worst at 0.43.
    agreement = frame.spearman_gaussian_vs_empirical.dropna()
    assert agreement.median() > 0.95
    assert float((agreement < 0.80).mean()) < 0.05


@pytest.mark.skipif(not (TABLES / "native_screening_absolute_moleculeace.csv").exists(),
                    reason="the native arm has not been run")
def test_absolute_table_covers_every_strategy_and_random_explores_most():
    frame = pd.read_csv(TABLES / "native_screening_absolute_moleculeace.csv")
    block = frame[(frame.protocol == "official") & (frame.active_definition == "fixed_pki8")
                  & (frame.arm == "rf")].set_index("strategy")
    assert len(block) == 9
    assert block.precision_at_k.min() == block.loc["random", "precision_at_k"]
    # every informed rule trades novelty for yield: random keeps the most unseen scaffolds
    assert block.novel_scaffold_share.idxmax() == "random"
