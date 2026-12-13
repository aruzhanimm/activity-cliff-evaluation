"""Regression tests for the provenance gate on reused frozen cells (H21).

An earlier version of ``run_frozen.py`` reused a stored pilot cell after checking only the
benchmark data hash and the split table. Eight cells computed under scikit-learn 1.10.0
were therefore folded into a run pinned to 1.9.0 without complaint. These tests pin the
behaviour that replaced it: a cell is reusable only when every provenance field --
including the library versions -- agrees with the environment now running, and an artefact
that simply lacks a field must not pass by omission.

They also pin the end-to-end gate in ``experiment.run_target``, which refuses a development
audit whose environment differs, so both reuse routes are covered.
"""
import json
import platform
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pytest
import sklearn
from rdkit import rdBase

from activity_cliff.experiments.run_frozen import ENVIRONMENT_FIELDS, check_reuse_provenance, current_environment


@pytest.fixture
def data_file(tmp_path):
    path = tmp_path / "CHEMBL_toy.csv"
    path.write_text("smiles,exp_mean [nM],cliff_mol,split\nCCO,10,0,train\n")
    return path


def good_audit(data_file):
    import hashlib
    return {"target": "CHEMBL_toy", "protocol": "official", "seed": 42,
            "data_sha256": hashlib.sha256(data_file.read_bytes()).hexdigest(),
            "development": False, "fast": False, **current_environment()}


def test_current_environment_reports_live_versions():
    env = current_environment()
    assert env["sklearn"] == sklearn.__version__
    assert env["rdkit"] == rdBase.rdkitVersion
    assert env["python"] == platform.python_version()
    assert set(env) == set(ENVIRONMENT_FIELDS)


def test_matching_cell_is_accepted(data_file):
    check_reuse_provenance(good_audit(data_file), data_file, "CHEMBL_toy", "official", 42)


@pytest.mark.parametrize("field", ENVIRONMENT_FIELDS)
def test_library_version_mismatch_is_refused(data_file, field):
    """The exact defect of H21: a cell built by a different library version."""
    audit = good_audit(data_file)
    audit[field] = "0.0.0-not-this-environment"
    with pytest.raises(ValueError, match="provenance mismatch"):
        check_reuse_provenance(audit, data_file, "CHEMBL_toy", "official", 42)


@pytest.mark.parametrize("field", ENVIRONMENT_FIELDS + ("data_sha256", "development", "fast"))
def test_missing_provenance_field_is_refused(data_file, field):
    """An artefact predating the field must fail loudly rather than pass by omission."""
    audit = good_audit(data_file)
    del audit[field]
    with pytest.raises(ValueError, match="lacks provenance fields"):
        check_reuse_provenance(audit, data_file, "CHEMBL_toy", "official", 42)


def test_data_hash_mismatch_is_refused(data_file):
    audit = good_audit(data_file)
    audit["data_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="provenance mismatch"):
        check_reuse_provenance(audit, data_file, "CHEMBL_toy", "official", 42)


@pytest.mark.parametrize("field,value", [("development", True), ("fast", True)])
def test_development_or_fast_cell_is_refused(data_file, field, value):
    audit = good_audit(data_file)
    audit[field] = value
    with pytest.raises(ValueError, match="provenance mismatch"):
        check_reuse_provenance(audit, data_file, "CHEMBL_toy", "official", 42)


@pytest.mark.parametrize("target,protocol,seed", [
    ("CHEMBL_other", "official", 42), ("CHEMBL_toy", "scaffold", 42), ("CHEMBL_toy", "official", 43)])
def test_cell_identity_mismatch_is_refused(data_file, target, protocol, seed):
    with pytest.raises(ValueError, match="provenance mismatch"):
        check_reuse_provenance(good_audit(data_file), data_file, target, protocol, seed)


def toy(path):
    """Same artificial file the experiment tests use; potencies are not scientific data."""
    import pandas as pd
    rows = []
    for i in range(1, 11):
        for j in range(1, 11):
            rows.append({"smiles": "C" * i + "c1ccc(O" + "C" * j + ")cc1",
                         "exp_mean [nM]": 10 ** (1 + (i + j) / 10),
                         "split": "test" if (i + j) % 4 == 0 else "train",
                         "cliff_mol": (i + j) % 3 == 0})
    pd.DataFrame(rows).to_csv(path, index=False)


def test_validation_audit_gate_rejects_foreign_environment(tmp_path):
    """experiment.run_target refuses a development audit from another library version."""
    from activity_cliff.experiments.experiment import run_target
    path = tmp_path / "toy.csv"
    toy(path)
    run_target(path, tmp_path / "dev", 42, "official", 1, fast=True, development=True)
    audit_path = tmp_path / "dev" / "toy" / "official" / "42" / "audit.json"
    audit = json.loads(audit_path.read_text())
    assert audit["sklearn"] == sklearn.__version__  # the field the gate compares
    audit["sklearn"] = "0.0.0-not-this-environment"
    audit_path.write_text(json.dumps(audit))
    with pytest.raises(ValueError, match="provenance mismatch"):
        run_target(path, tmp_path / "out", 42, "official", 1, fast=True,
                   validation_audit=audit_path)
