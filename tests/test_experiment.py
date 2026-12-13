import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from activity_cliff.experiments.experiment import similarity,neighbors,weighted,conformal_q,correction,load_target,split_indices,run_target

def test_tanimoto():
    a=np.array([[1,1,0],[0,0,1]],np.float32)
    b=np.array([[1,0,1]],np.float32)
    np.testing.assert_allclose(similarity(a,b).ravel(),[1/3,1/2]); assert neighbors(b,a,1)[0][0,0]==1

def test_conformal():
    assert conformal_q(np.arange(1,20),.1)==18
    assert np.isinf(conformal_q(np.array([1.,2.]),.1))

def test_correction():
    p=np.array([1.,2.]); f={'sim':np.array([.5,1]),'res':np.array([2.,-1])}
    np.testing.assert_allclose(correction(p,f,0,2),p)
    np.testing.assert_allclose(correction(p,f,1,2),[1.5,1])

def toy(path):
    # Artificial potency numbers ONLY for code tests; never scientific evidence.
    rows=[]
    for i in range(1,11):
        for j in range(1,11):
            s='C'*i+'c1ccc(O'+'C'*j+')cc1'
            rows.append({'smiles':s,'exp_mean [nM]':10**(1+(i+j)/10),'split':'test' if (i+j)%4==0 else 'train','cliff_mol':(i+j)%3==0})
    pd.DataFrame(rows).to_csv(path,index=False)

def test_load_split_and_no_overlap(tmp_path):
    p=tmp_path/'toy.csv'; toy(p); d,x=load_target(p); f,v,c,t=split_indices(d,42,'official'); assert len(set(f)&set(t))==0
    assert len(f)+len(v)+len(c)+len(t)==100
    assert np.allclose(d.y_p,9-np.log10(d['exp_mean [nM]']))

def test_duplicate_rejected(tmp_path):
    p=tmp_path/'toy.csv'; toy(p); d=pd.read_csv(p); d.loc[1,'smiles']=d.loc[0,'smiles']; d.to_csv(p,index=False)
    with pytest.raises(ValueError,match='Duplicate'):load_target(p)

def test_end_to_end(tmp_path):
    p=tmp_path/'toy.csv';toy(p);run_target(p,tmp_path/'out',42,'official',1,True)
    d=pd.read_csv(tmp_path/'out'/'toy'/'official'/'42'/'metrics.csv'); assert len(d)==22; assert d.rmse.notna().all()
    assert (d.coverage.between(0,1)).all()


def test_development_mode_never_writes_test_artifacts(tmp_path):
    """Development runs must report validation only and leave no test artefacts."""
    p = tmp_path / 'toy.csv'; toy(p)
    run_target(p, tmp_path / 'dev', 42, 'official', 1, True, True)
    folder = tmp_path / 'dev' / 'toy' / 'official' / '42'
    assert (folder / 'validation_metrics.csv').exists()
    assert not (folder / 'metrics.csv').exists()
    assert not (folder / 'predictions.csv').exists()
    m = pd.read_csv(folder / 'validation_metrics.csv')
    assert set(m.partition) == {'validation'}
    assert len(m) == 22
    import json
    audit = json.loads((folder / 'audit.json').read_text())
    assert audit['reported_partition'] == 'validation'
    assert audit['development'] is True
    assert 'total' in audit['timings_seconds']


def test_production_mode_records_timings_and_partition(tmp_path):
    p = tmp_path / 'toy.csv'; toy(p)
    run_target(p, tmp_path / 'out', 42, 'official', 1, True, False)
    folder = tmp_path / 'out' / 'toy' / 'official' / '42'
    import json
    audit = json.loads((folder / 'audit.json').read_text())
    assert audit['reported_partition'] == 'test'
    timings = audit['timings_seconds']
    for stage in ['load', 'hyperparameter_search', 'out_of_fold_residuals', 'local_features', 'base_predictions', 'total']:
        assert stage in timings and timings[stage] >= 0
    m = pd.read_csv(folder / 'metrics.csv')
    assert set(m.partition) == {'test'}
