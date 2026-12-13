"""Regression tests for the data audit and the data fetcher."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import pytest
from rdkit import Chem

from activity_cliff.data import fetch_data
from activity_cliff.data.audit_data import tanimoto_matrix, fold_change_exceeds, levenshtein_similarity, generic_framework


def test_tanimoto_matrix_matches_rdkit():
    from rdkit.Chem import DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024)
    smiles = ['CCO', 'CCOC', 'c1ccccc1', 'c1ccccc1O', 'CC(=O)Nc1ccccc1']
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    bits = np.stack([gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    ours = tanimoto_matrix(bits)
    fps = [gen.GetFingerprint(m) for m in mols]
    for i in range(len(mols)):
        for j in range(len(mols)):
            expected = DataStructs.TanimotoSimilarity(fps[i], fps[j])
            assert ours[i, j] == pytest.approx(expected, abs=1e-6)


def test_fold_change_uses_strict_ten_fold_on_concentrations():
    # Exactly ten-fold must NOT count; just above must.
    conc = np.array([1.0, 10.0, 10.0000001, 0.1])
    out = fold_change_exceeds(conc, 10.0)
    assert out[0, 1] == False          # exactly 10-fold
    assert out[0, 2] == True           # marginally more than 10-fold
    assert out[0, 3] == False          # exactly 10-fold the other way
    assert out[1, 3] == True           # 100-fold
    assert np.array_equal(out, out.T)


def test_fold_change_chunking_is_consistent():
    rng = np.random.default_rng(0)
    conc = 10 ** rng.uniform(-2, 5, 300)
    assert np.array_equal(fold_change_exceeds(conc, 10.0, chunk=7), fold_change_exceeds(conc, 10.0, chunk=1000))


def test_levenshtein_similarity_is_length_normalised():
    sim = levenshtein_similarity(['CCO', 'CCC'])
    assert sim is not None
    assert sim[0, 1] == pytest.approx(1 - 1 / 3)
    assert sim[0, 0] == pytest.approx(1.0)


def test_generic_framework_applies_to_whole_molecule():
    """Upstream uses MakeScaffoldGeneric on the molecule, keeping side chains."""
    mol = Chem.MolFromSmiles('CCCCc1ccccc1')
    generic = Chem.MolToSmiles(generic_framework(mol))
    assert generic.count('C') >= 10, generic  # side chain retained, all atoms carbon
    assert 'N' not in generic and 'O' not in generic


def test_revision_must_be_full_sha(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, 'argv', ['fetch_data.py', '--revision', 'main', '--data', str(tmp_path)])
    with pytest.raises(SystemExit, match='40-character'):
        fetch_data.main()


def test_archive_hash_mismatch_is_rejected(monkeypatch, tmp_path):
    revision = next(iter(fetch_data.KNOWN_ARCHIVE_SHA256))
    target = tmp_path / 'a.tar.gz'

    class FakeResponse:
        def read(self, *a):
            return b''
        def __enter__(self):
            return self
        def __exit__(self, *a):
            return False

    def fake_urlopen(url, timeout=None):
        return FakeResponse()

    monkeypatch.setattr(fetch_data.urllib.request, 'urlopen', fake_urlopen)
    monkeypatch.setattr(fetch_data.shutil, 'copyfileobj', lambda src, dst: dst.write(b'not the real archive'))
    with pytest.raises(RuntimeError, match='Archive hash mismatch'):
        fetch_data.download_archive(revision, target)


def test_locate_benchmark_dir_requires_thirty_files(tmp_path):
    (tmp_path / 'empty').mkdir()
    with pytest.raises(RuntimeError, match='Could not locate 30'):
        fetch_data.locate_benchmark_dir(tmp_path / 'empty')
