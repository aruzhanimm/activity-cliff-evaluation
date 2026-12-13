"""Leakage-controlled retrospective molecular potency benchmark: the original
fingerprint protocol (random forest, extra trees, Tanimoto-kernel SVR, nearest
reference, weighted k-NN, ensemble, global/local blend and the residual
corrections).

No test labels are used for model selection, fitting, reference retrieval, or
calibration. Shared primitives live in common.py.
"""
from pathlib import Path
import argparse, hashlib, json, math, platform, time
import numpy as np
import pandas as pd
from rdkit import rdBase
import sklearn

from activity_cliff.common import (FP, load_target, similarity, neighbors, weighted, local_features,
                    correction, rmse, conformal_q, split_indices, model_factory,
                    fit_predict, scale_local, evaluate)
from sklearn.model_selection import KFold, GroupKFold


def run_target(path,out,seed,protocol,jobs,fast=False,development=False,validation_audit=None):
    t_start=time.perf_counter(); timings={}
    d,X=load_target(path); timings['load']=round(time.perf_counter()-t_start,2); y=d.y_p.to_numpy(); cliff=d.cliff.to_numpy(bool); fit,val,cal,te=split_indices(d,seed,protocol)
    folder=out/path.stem/protocol/str(seed); folder.mkdir(parents=True,exist_ok=True)
    splitdf=d[['canonical','scaffold','split']].copy(); splitdf['role']='';
    for role,ix in [('fit',fit),('validation',val),('calibration',cal),('test',te)]: splitdf.loc[ix,'role']=role
    splitdf.to_csv(folder/'split.csv',index=False)
    if set(d.canonical.iloc[fit])&set(d.canonical.iloc[te]): raise AssertionError('leakage')
    # Check duplicate fingerprint representations (not necessarily duplicate molecules).
    fingerprint_overlap=len(set(map(bytes,X[fit]))&set(map(bytes,X[te])))
    audit={'target':path.stem,'data_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'seed':seed,'protocol':protocol,'rdkit':rdBase.rdkitVersion,'sklearn':sklearn.__version__,'python':platform.python_version(),'n_fit':len(fit),'n_val':len(val),'n_cal':len(cal),'n_test':len(te),'fit_test_fp_overlap':fingerprint_overlap,'fit_test_scaffold_overlap':len(set(d.scaffold.iloc[fit])&set(d.scaffold.iloc[te])),'fast':fast,'development':development}
    grid={'RF':[{'n':100 if fast else 400,'leaf':l,'features':f} for l in ([1] if fast else [1,2]) for f in ([.5] if fast else [.3,.7])], 'ET':[{'n':100 if fast else 400,'leaf':l,'features':f} for l in ([1] if fast else [1,2]) for f in ([.5] if fast else [.3,.7])], 'SVR':[{'C':c} for c in ([10] if fast else [.3,1,3,10,30])]}
    # Select all base hyperparameters on validation only.
    selected={}; scores={}; t_grid=time.perf_counter()
    if validation_audit is not None:
        cached = json.loads(Path(validation_audit).read_text())
        keys = ("target", "seed", "protocol", "data_sha256", "fast", "n_fit", "n_val", "n_cal", "n_test", "sklearn", "rdkit")
        if not cached["development"] or any(cached[k] != audit[k] for k in keys):
            raise ValueError("Validation search provenance mismatch")
        selected = cached["selected_params"]
        scores = cached["validation_scores"]
        if set(selected) != set(grid) or any(selected[name] not in grid[name] for name in grid):
            raise ValueError("Validation search grid mismatch")
        audit["validation_audit_sha256"] = hashlib.sha256(Path(validation_audit).read_bytes()).hexdigest()
    else:
        for name,options in grid.items():
            trials=[]
            for params in options:
                pv,=fit_predict(name,params,X,y,fit,[val],seed,jobs)
                trials.append((rmse(y[val],pv),params))
            scores[name],selected[name]=min(trials,key=lambda z:z[0])
    best=min(scores,key=scores.get); timings['hyperparameter_search']=round(time.perf_counter()-t_grid,2)
    audit['validation_scores']=scores; audit['selected_params']=selected; audit['selected_base']=best
    (folder/'audit.json').write_text(json.dumps(audit,indent=2))
    # Out-of-fold residual bank: each reference error is obtained without fitting on that reference.
    if protocol=='scaffold': folds=GroupKFold(n_splits=3).split(fit,groups=d.scaffold.to_numpy()[fit])
    else: folds=KFold(n_splits=3,shuffle=True,random_state=seed).split(fit)
    residual=np.empty(len(fit)); t_oof=time.perf_counter()
    for a,b in folds:
        po,=fit_predict(best,selected[best],X,y,fit[a],[fit[b]],seed,jobs); residual[b]=y[fit[b]]-po
    timings['out_of_fold_residuals']=round(time.perf_counter()-t_oof,2); t_feat=time.perf_counter()
    # In development mode the test partition is not even featurised, so no test
    # prediction exists to be inspected, let alone used for tuning.
    ROLES=['val','cal'] if development else ['val','cal','test']
    role_index={'val':val,'cal':cal,'test':te}
    feat={r:local_features(X[role_index[r]],X[fit],y[fit],residual) for r in ROLES}
    timings['local_features']=round(time.perf_counter()-t_feat,2); t_base=time.perf_counter()
    base={name:dict(zip(ROLES,fit_predict(name,params,X,y,fit,[role_index[r] for r in ROLES],seed,jobs))) for name,params in selected.items()}
    timings['base_predictions']=round(time.perf_counter()-t_base,2)
    f=feat['val']; pv=base[best]['val']; knobs=[(l,p) for l in [0,.25,.5,.75,1,1.5] for p in [0,1,2,4]]
    lam,powr=min(knobs,key=lambda z:rmse(y[val],correction(pv,f,*z)))
    lam_h,pow_h,eta_h=min([(l,p,e) for l,p in knobs for e in [0,.5,1,2]],key=lambda z:rmse(y[val],correction(pv,f,*z)))
    blend=min([0,.25,.5,.75,1],key=lambda l:rmse(y[val],(1-l)*pv+l*f['knn']))
    audit.update({'lambda':lam,'similarity_power':powr,'blend':blend,'heterogeneity_gate':[lam_h,pow_h,eta_h]}); audit['timings_seconds']=timings; (folder/'audit.json').write_text(json.dumps(audit,indent=2))
    preds={name:{r:base[name][r] for r in ROLES} for name in base}
    preds['KNN']={r:feat[r]['knn'] for r in ROLES}
    preds['Nearest']={r:feat[r]['anchor'] for r in ROLES}
    preds['Global-selected']={r:base[best][r] for r in ROLES}
    preds['Global+KNN']={r:(1-blend)*base[best][r]+blend*feat[r]['knn'] for r in ROLES}
    preds['Residual-fixed']={r:correction(base[best][r],feat[r],1,0) for r in ROLES}
    preds['Residual-adaptive']={r:correction(base[best][r],feat[r],lam,powr) for r in ROLES}
    preds['Residual-heterogeneity']={r:correction(base[best][r],feat[r],lam_h,pow_h,eta_h) for r in ROLES}
    preds['Ensemble']={r:np.mean([base[n][r] for n in base],axis=0) for r in ROLES}

    # Development mode reports the validation partition; the frozen final
    # evaluation reports the test partition. Validation numbers are optimistically
    # biased for the correction variants, whose knobs are selected on that same
    # partition, so they are development read-outs and not performance estimates.
    role='val' if development else 'test'
    index=role_index[role]
    rows=[]; details=[]
    for name,p in preds.items():
        for interval in ['constant','local']:
            sc=scale_local(feat['cal']) if interval=='local' else np.ones(len(cal))
            sq=scale_local(feat[role]) if interval=='local' else np.ones(len(index))
            q=conformal_q(np.abs(y[cal]-p['cal'])/sc); lo=p[role]-q*sq; hi=p[role]+q*sq
            rows.append({'target':path.stem,'seed':seed,'protocol':protocol,'method':name,'interval':interval,
                         'partition':'validation' if development else 'test',
                         **evaluate(y[index],p[role],cliff[index],feat[role],lo,hi)})
            if not development:
                details.append(pd.DataFrame({'target':path.stem,'seed':seed,'protocol':protocol,'method':name,'interval':interval,'smiles':d.canonical.iloc[te].to_numpy(),'truth':y[te],'pred':p['test'],'cliff':cliff[te],'lo':lo,'hi':hi,'anchor_y':feat['test']['anchor'],'anchor_smiles':d.canonical.iloc[fit[feat['test']['nearest']]].to_numpy(),'similarity':feat['test']['sim']}))
    timings['total']=round(time.perf_counter()-t_start,2); audit['timings_seconds']=timings
    audit['reported_partition']='validation' if development else 'test'
    (folder/'audit.json').write_text(json.dumps(audit,indent=2))
    if development:
        pd.DataFrame(rows).to_csv(folder/'validation_metrics.csv',index=False)
        print(path.stem,protocol,seed,'base',best,'lambda',lam,
              'VALIDATION global RMSE',round(rmse(y[val],preds['Global-selected']['val']),4),
              'VALIDATION adaptive RMSE',round(rmse(y[val],preds['Residual-adaptive']['val']),4),
              f"({timings['total']}s)",flush=True)
    else:
        pd.DataFrame(rows).to_csv(folder/'metrics.csv',index=False)
        pd.concat(details).to_csv(folder/'predictions.csv',index=False)
        print(path.stem,protocol,seed,'base',best,'lambda',lam,
              'global RMSE',round(rmse(y[te],preds['Global-selected']['test']),4),
              'adaptive RMSE',round(rmse(y[te],preds['Residual-adaptive']['test']),4),
              f"({timings['total']}s)",flush=True)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--data',type=Path,default=Path('data')); p.add_argument('--out',type=Path,default=Path('results')); p.add_argument('--targets',nargs='*'); p.add_argument('--seeds',nargs='+',type=int,default=[42,43,44]); p.add_argument('--protocols',nargs='+',choices=['official','scaffold'],default=['official','scaffold']); p.add_argument('--jobs',type=int,default=4); p.add_argument('--fast',action='store_true'); p.add_argument('--development',action='store_true',help='Evaluate the validation partition only; never touch test. Use for all method development.'); p.add_argument('--tag',default='all',help='Shard label, so parallel shards do not overwrite each others failure reports.'); a=p.parse_args()
    files=sorted(a.data.glob('CHEMBL*.csv'))
    if a.targets: files=[f for f in files if f.stem in a.targets]
    if not files: raise SystemExit('No benchmark CSVs. Run python fetch_data.py or supply official data.')
    if not a.targets and len(files)!=30: raise SystemExit(f'Expected 30 targets, found {len(files)}. Explicitly choose --targets for a pilot.')
    if (a.data/'manifest.json').exists():
        manifest=json.loads((a.data/'manifest.json').read_text());
        for f in files:
            if manifest['files'].get(f.name)!=hashlib.sha256(f.read_bytes()).hexdigest(): raise ValueError(f'Checksum mismatch: {f}')
    if a.fast and a.out==Path('results'): raise SystemExit('Use a separate --out results_pilot with --fast')
    if a.development and a.out==Path('results'): raise SystemExit('Use a separate --out for --development runs; results/ is reserved for the frozen test evaluation')
    failures=[]
    for f in files:
        for protocol in a.protocols:
            for seed in a.seeds:
                try: run_target(f,a.out,seed,protocol,a.jobs,a.fast,a.development)
                except Exception as e: failures.append({'target':f.stem,'protocol':protocol,'seed':seed,'error':repr(e)}); print('FAILED',failures[-1],flush=True)
    a.out.mkdir(parents=True,exist_ok=True); (a.out/f'failures_{a.tag}.json').write_text(json.dumps(failures,indent=2))
    if failures: raise SystemExit(f'{len(failures)} failed runs; inspect failures.json; do not silently omit.')
if __name__=='__main__': main()
