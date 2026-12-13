"""Shared primitives for the activity-cliff benchmark: featurisation, splitting,
local reference features, conformal calibration and the metric suite.

These functions are imported unchanged by every experiment script so that all
model families are evaluated on identical partitions with identical metrics. The
behaviour here is covered by the regression tests in tests/.
"""
from pathlib import Path
import argparse, hashlib, json, math, platform, time
import numpy as np
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor
from sklearn.svm import SVR
from sklearn.model_selection import KFold, train_test_split, GroupShuffleSplit, GroupKFold
import sklearn
from scipy.stats import spearmanr

FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)

def load_target(path):
    d=pd.read_csv(path)
    required={'smiles','split','exp_mean [nM]','cliff_mol'}
    if not required <= set(d): raise ValueError(f'{path}: missing {required-set(d)}')
    d['split']=d['split'].astype(str).str.strip().str.lower()
    if set(d.split)!={'train','test'}: raise ValueError(f'Unknown split: {set(d.split)}')
    d['y_p']=9-np.log10(pd.to_numeric(d['exp_mean [nM]'],errors='raise'))
    if not np.isfinite(d.y_p).all(): raise ValueError('Non-positive or invalid potency')
    mols=[Chem.MolFromSmiles(s) for s in d.smiles]
    if any(m is None for m in mols): raise ValueError('Invalid SMILES; audit required')
    d['canonical']=[Chem.MolToSmiles(m,isomericSmiles=True) for m in mols]
    if d.canonical.duplicated().any(): raise ValueError('Duplicate canonical molecules; investigate, do not silently discard')
    d['scaffold']=[MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or '__ACYCLIC__' for m in mols]
    d['cliff']=d.cliff_mol.astype(str).str.lower().map({'1':True,'0':False,'1.0':True,'0.0':False,'true':True,'false':False})
    if d.cliff.isna().any(): raise ValueError('Invalid cliff label')
    X=np.stack([FP.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    return d,X

def similarity(A,B):
    inter=A@B.T
    den=A.sum(1)[:,None]+B.sum(1)[None,:]-inter
    return np.divide(inter,den,out=np.zeros_like(inter),where=den>0)

def neighbors(A,B,k=16):
    k=min(k,len(B)); sims=[]; ids=[]
    for i in range(0,len(A),256):
        s=similarity(A[i:i+256],B)
        # stable sort resolves exact ties reproducibly
        ix=np.argsort(-s,axis=1,kind='stable')[:,:k]
        ids.append(ix); sims.append(np.take_along_axis(s,ix,axis=1))
    return np.concatenate(ids),np.concatenate(sims)

def weighted(values,s,power=4):
    w=np.maximum(s,1e-8)**power; w=w/w.sum(1,keepdims=True)
    return (w*values).sum(1)

def local_features(x,ref,yref,residual,k=16):
    ix,s=neighbors(x,ref,k)
    return {'nearest':ix[:,0], 'sim':s[:,0], 'knn':weighted(yref[ix],s),
            'res':weighted(residual[ix],s),'absres':weighted(np.abs(residual[ix]),s),
            'spread':np.sqrt(np.maximum(0,weighted(yref[ix]**2,s)-weighted(yref[ix],s)**2)),
            'anchor':yref[ix[:,0]]}

def correction(pred,feat,lam,power,eta=0):
    return pred+lam*feat['sim']**power*np.exp(-eta*feat.get('spread',0))*feat['res']

def rmse(y,p): return float(np.sqrt(np.mean((y-p)**2))) if len(y) else float('nan')
def conformal_q(errors,alpha=.1):
    n=len(errors); rank=math.ceil((n+1)*(1-alpha))
    return float(np.sort(errors)[rank-1]) if rank<=n else float('inf')

def split_indices(d,seed,protocol):
    allix=np.arange(len(d)); groups=d.scaffold.to_numpy()
    if protocol=='official':
        tr=allix[d.split=='train']; te=allix[d.split=='test']
        # No activity-cliff labels used for selection of fitting/calibration partitions.
        fit,tmp=train_test_split(tr,test_size=.30,random_state=seed)
        val,cal=train_test_split(tmp,test_size=.50,random_state=seed+1)
    else:
        def split(ix,fraction,s):
            a,b=next(GroupShuffleSplit(n_splits=1,test_size=fraction,random_state=s).split(ix,groups=groups[ix])); return ix[a],ix[b]
        tr,te=split(allix,.20,seed); fit,tmp=split(tr,.30,seed+1); val,cal=split(tmp,.50,seed+2)
        assert not set(groups[fit])&set(groups[te])
        assert len(set(groups[fit])|set(groups[val])|set(groups[cal])|set(groups[te]))==sum(len(set(groups[i])) for i in [fit,val,cal,te])
    if min(map(len,[fit,val,cal,te]))<10: raise ValueError('Split too small; report rather than silently changing split')
    assert len(set(np.concatenate([fit,val,cal,te])))==len(d)
    return fit,val,cal,te

def model_factory(name,seed,jobs,params):
    if name=='RF': return RandomForestRegressor(n_estimators=params['n'],min_samples_leaf=params['leaf'],max_features=params['features'],random_state=seed,n_jobs=jobs)
    if name=='ET': return ExtraTreesRegressor(n_estimators=params['n'],min_samples_leaf=params['leaf'],max_features=params['features'],random_state=seed,n_jobs=jobs)
    if name=='SVR': return SVR(kernel='precomputed',C=params['C'],epsilon=.1)
    raise ValueError(name)

def fit_predict(name,params,X,y,train,queries,seed,jobs):
    m=model_factory(name,seed,jobs,params)
    if name=='SVR':
        m.fit(similarity(X[train],X[train]),y[train]); return [m.predict(similarity(X[q],X[train])) for q in queries]
    m.fit(X[train],y[train]); return [m.predict(X[q]) for q in queries]

def scale_local(feat): return .15+feat['absres']+(1-feat['sim'])

def evaluate(y,p,cliff,feat,lo,hi):
    error=np.abs(y-p); covered=(y>=lo)&(y<=hi); width=hi-lo
    high=feat['sim']>=.8; delta=y-feat['anchor']; dp=p-feat['anchor']; direction=high&(np.abs(delta)>=.5); paircliff=high&(np.abs(delta)>=1)
    conf=np.argsort(width,kind='stable'); covgrid=np.arange(1,len(y)+1)
    # Expected risk under random ordering within equal-width ties.
    ordered=error[conf].copy(); sorted_width=width[conf]
    starts=np.r_[0,np.flatnonzero(sorted_width[1:]!=sorted_width[:-1])+1,len(y)]
    for a,b in zip(starts[:-1],starts[1:]): ordered[a:b]=ordered[a:b].mean()
    risk=np.cumsum(ordered)/covgrid
    return dict(n=len(y),n_cliff=int(cliff.sum()),rmse=rmse(y,p),mae=float(error.mean()),cliff_rmse=rmse(y[cliff],p[cliff]),noncliff_rmse=rmse(y[~cliff],p[~cliff]),coverage=float(covered.mean()),cliff_coverage=float(covered[cliff].mean()) if cliff.any() else np.nan,width=float(width.mean()),n_high_sim=int(high.sum()),high_sim_rmse=rmse(y[high],p[high]),n_direction=int(direction.sum()),direction_acc=float((np.sign(delta[direction])==np.sign(dp[direction])).mean()) if direction.any() else np.nan,n_anchor_cliff=int(paircliff.sum()),anchor_cliff_rmse=rmse(delta[paircliff],dp[paircliff]),aurc_mae=float(risk.mean()),uncertainty_error_spearman=float(spearmanr(width,error).statistic) if np.ptp(width)>0 and np.ptp(error)>0 else np.nan)
