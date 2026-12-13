"""Aggregate per-target results, paired bootstrap across targets, and figures."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    p=argparse.ArgumentParser(); p.add_argument('--results',type=Path,default=Path('results')); p.add_argument('--out',type=Path,default=Path('summary')); p.add_argument('--allow-pilot',action='store_true'); a=p.parse_args()
    fs=sorted(a.results.glob('*/*/*/metrics.csv'))
    if not fs: raise SystemExit('No actual benchmark metrics')
    reported=[]
    for fail in sorted(a.results.glob('failures_*.json'))+sorted(a.results.glob('failures.json')):
        reported+=json.loads(fail.read_text())
    if reported: raise SystemExit(f'{len(reported)} recorded failed runs across shards; resolve or document them before summarising: {reported[:5]}')
    d=pd.concat([pd.read_csv(f) for f in fs],ignore_index=True)
    if d.duplicated(['target','protocol','seed','method','interval']).any():raise ValueError('Duplicate runs')
    expected_methods=11
    counts=d.groupby(['target','protocol','seed']).size()
    if (counts!=expected_methods*2).any():raise ValueError('Incomplete method results')
    if not a.allow_pilot:
        if d.target.nunique()!=30 or set(d.protocol)!={'official','scaffold'} or set(d.seed)!={42,43,44} or len(counts)!=180:raise ValueError('Incomplete full study; --allow-pilot explicitly marks pilot')
    a.out.mkdir(parents=True,exist_ok=True); d.to_csv(a.out/'all_metrics.csv',index=False)
    target=d.groupby(['protocol','target','method','interval'],as_index=False).mean(numeric_only=True)
    cols=['rmse','cliff_rmse','mae','coverage','cliff_coverage','width','direction_acc','aurc_mae','anchor_cliff_rmse']
    agg=target.groupby(['protocol','method','interval'])[cols].agg(['mean','count']); agg.to_csv(a.out/'macro_metrics.csv')
    rng=np.random.default_rng(42); rows=[]
    for proto in sorted(d.protocol.unique()):
        q=target[(target.protocol==proto)&(target.interval=='local')]
        for metric in ['rmse','cliff_rmse','anchor_cliff_rmse','direction_acc','aurc_mae']:
            w=q.pivot(index='target',columns='method',values=metric)
            for method in ['Residual-adaptive','Residual-heterogeneity','Residual-fixed','Global+KNN','Ensemble']:
                delta=(w[method]-w['Global-selected']).dropna().to_numpy()
                if not len(delta):continue
                b=rng.choice(delta,(10000,len(delta)),replace=True).mean(1)
                rows.append({'protocol':proto,'method':method,'metric':metric,'n_targets':len(delta),'mean_delta':delta.mean(),'ci_low':np.quantile(b,.025),'ci_high':np.quantile(b,.975),'note':'exploratory target bootstrap; targets may not be independent'})
        w=q.pivot(index='target',columns='method',values='cliff_rmse').dropna(subset=['Global-selected','Residual-heterogeneity']); delta=w['Residual-heterogeneity']-w['Global-selected']
        if len(delta):
            fig,ax=plt.subplots(figsize=(8,max(3,len(delta)*.24))); delta.sort_values().plot.barh(ax=ax);ax.axvline(0,color='black',lw=.8);ax.set_xlabel('Cliff RMSE difference (heterogeneity − global)');ax.set_ylabel('Target');fig.tight_layout();fig.savefig(a.out/f'cliff_delta_{proto}.png',dpi=200);plt.close(fig)
    pd.DataFrame(rows).to_csv(a.out/'paired_bootstrap.csv',index=False)
    (a.out/'STATUS.txt').write_text('PILOT / INCOMPLETE' if a.allow_pilot else 'FULL CONFIGURATION; verify provenance and failures before reporting')
if __name__=='__main__':main()
