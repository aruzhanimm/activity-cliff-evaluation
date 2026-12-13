"""Independent reconstruction from authors' files and molecule-level development predictions."""
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.special import ndtr, roots_legendre
from scipy.stats import norm
from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap

ROOT = Path("audit/revisions/2026-12-13")
OUT = Path("audit/independent")
NODES, WEIGHTS = roots_legendre(180)
Z = NODES*10
W = WEIGHTS*10*norm.pdf(Z)


def selection_moments(sigma, degrees, probs, model_var=0.):
    """Integrate over the shared focal error; degree may include zero."""
    stay = ndtr(Z+1/sigma)-ndtr(Z-1/sigma)
    p0 = (stay[:, None] ** np.asarray(degrees)) @ probs
    v = (sigma*Z)**2 + model_var
    p, pc = W@(1-p0), W@p0
    return p, np.sqrt(((W@((1-p0)*v))/p) / ((W@(p0*v))/pc))


def noncliff(r, c, f):
    v = (r*r-f*c*c)/(1-f)
    if not 0<f<1 or v<=0:
        raise ValueError("Invalid mixture of subset mean squares")
    return np.sqrt(v)


def authors():
    folder = ROOT/"authors"
    gc_dir = folder/"graphcliff_official/GraphCliff-main"
    aca_dir = next(folder.glob("acanet/data/*/dataset/HSSMS/MoleculeACE_benchmark"))
    files = sorted(folder.glob("acanet/code/**/mae_aca_opt_cliff/*/results.json"))
    assert len(files)==30
    rows = []
    for file in files:
        a = json.loads(file.read_text())
        target = a["dataset"]
        paths = {"ACANet": aca_dir/f"{target}.csv", "GraphCliff": gc_dir/"benchmark_data"/f"{target}.csv"}
        official = pd.read_csv(Path("data")/f"{target}.csv").query("split=='test'")
        for label, path in paths.items():
            d = pd.read_csv(path).query("split=='test'")
            same = set(zip(d.smiles,d.cliff_mol))==set(zip(official.smiles,official.cliff_mol))
            f = d.cliff_mol.mean()
            if label=="ACANet":
                arms = [(label,a["rmse"],a["cliff_rmse"])]
            else:
                arms = []
                for arm, src in [("GraphCliff checkpoint","graphcliff_published_ckpt.csv"),("GraphCliff scratch","graphcliff_results.csv")]:
                    r = pd.read_csv(gc_dir/src).set_index("target").loc[target]
                    arms.append((arm, r.test_rmse,r.cliff_rmse))
            for arm, r, c in arms:
                nc = noncliff(r,c,f)
                rows.append(dict(target=target,method=arm,n=len(d),n_cliff=d.cliff_mol.sum(),f=f,
                                 same_test_smiles_labels=same,rmse=r,cliff_rmse=c,noncliff_rmse=nc,ratio=c/nc))
    result = pd.DataFrame(rows)
    result.to_csv(OUT/"authors_per_target.csv",index=False)
    return result


def run_stats():
    result = authors()
    clusters = build_clusters(Path("audit/cross_target_overlap.csv"),sorted(result.target.unique()))
    def stats(data):
        return cluster_bootstrap(data, pd.Series(data.index.map(clusters), index=data.index))
    difficulties = ROOT/"server/results_difficulty_dev_v2"
    degree_path = OUT/"degrees.csv.gz"
    degrees = pd.read_csv(degree_path).set_index(["target","smiles"]).degree if degree_path.exists() else None
    ranking, moments, controls, coverage = [], [], [], []
    for file in sorted(difficulties.glob("*/*/*/per_molecule_dev.csv")):
        frame = pd.read_csv(file)
        target, protocol, seed = frame.loc[0,["target","protocol","seed"]]
        cliff = frame.cliff_official.to_numpy(bool)
        key = dict(target=target,protocol=protocol,seed=seed)
        err = frame.y-frame.prediction
        e2 = err.to_numpy()**2
        assert np.allclose(np.sqrt(e2),frame.abs_error)
        for name, pred in [("SVR",frame.prediction),("Local mean",frame.local_mean_16)]:
            sq = (frame.y-pred)**2
            c,n = np.sqrt(sq[cliff].mean()),np.sqrt(sq[~cliff].mean())
            controls.append({**key,"method":name,"n":len(frame),"f":cliff.mean(),"rmse":np.sqrt(sq.mean()),
                             "cliff_rmse":c,"noncliff_rmse":n,"ratio":c/n})
        # Conditioning on the model-output signal is label-free. A tie at the cut
        # gets fractional retention, the expectation under random tie-breaking.
        rank = pd.read_csv(file.with_name("difficulty_ranking_dev.csv")).set_index("signal")
        for signal, r in rank.iterrows():
            x = frame["predicted_abs_error" if signal=="learned_error_model" else signal].values * r.orientation
            n = max(1,round(len(x)*.5))
            thresh = np.sort(x)[n-1]
            keep = (x<thresh).astype(float)
            keep[x==thresh] = (n-keep.sum())/(x==thresh).sum()
            ranking.append({**key,"signal":signal,"mae":np.sqrt(e2).mean(),"kept_mae":keep@np.sqrt(e2)/n,
                 "enrichment": (1-keep)@cliff/(len(x)-n)-cliff.mean(),
                 "oriented_rho":r.orientation*r.spearman_vs_abs_error})
        cov = pd.read_csv(file.with_name("conformal_coverage_dev.csv"))
        for _,r in cov.iterrows():
            if r.scale=="constant": scale=np.ones(len(frame))
            elif r.scale=="similarity_only": scale=.15+1-frame.nn_similarity
            elif r.scale=="dispersion_only": scale=.15+frame.local_dispersion_16
            elif r.scale=="residual_only": scale=.15+frame.local_abs_residual_16
            elif r.scale=="similarity_plus_residual": scale=.15+frame.local_abs_residual_16+1-frame.nn_similarity
            else: scale=.15+np.maximum(0,frame.predicted_abs_error)
            half=scale*r["quantile"]
            score=(2*half+20*np.maximum(frame.abs_error-half,0)).mean()
            np.testing.assert_allclose([score,(frame.abs_error<=half).mean(),(frame.abs_error[cliff]<=half[cliff]).mean(),2*half.mean()],
                                     [r.interval_score,r.coverage,r.coverage_official,r.mean_width],atol=3e-6)
            coverage.append({**key,"scale":r.scale,"score":score,"coverage":r.coverage,"cliff_coverage":r.coverage_official,
                             "width":r.mean_width,"tight80":r.coverage_tight80,"tight90":r.coverage_tight90})
        if degrees is None or protocol!="official":
            continue
        m = degrees.loc[target].loc[frame.smiles].values
        d,p = np.unique(m,return_counts=True)
        p = p/p.sum()
        f, v = cliff.mean(), e2.mean()
        if selection_moments(np.sqrt(v),d,p)[0] >= f:
            sig=brentq(lambda s: selection_moments(s,d,p)[0]-f,.05,np.sqrt(v))
            prob,ratio=selection_moments(sig,d,p,v-sig**2)
        else:
            sig=ratio=prob=np.nan
        moments.append({**key,"f":f,"degree_mean":m.mean(),"degree_zero":np.mean(m==0),"sigma":sig,
                        "fraction_reproduced":prob,"ratio_predicted":ratio,
                        "ratio_observed":np.sqrt(e2[cliff].mean()/e2[~cliff].mean())})
    for name, records in [("ratios",controls),("rank",ranking),("interval",coverage),("degree_null",moments)]:
        if records: pd.DataFrame(records).to_csv(OUT/f"dev_{name}.csv",index=False)
    agg = []
    def record(name,protocol,metric,values):
        agg.append(dict(method=name,protocol=protocol,metric=metric,**stats(values)))
    for name,t in result.groupby("method"):
        record(name,"authors_test","ratio",t.set_index("target").ratio)
    for protocol in ("official","scaffold"):
        c = pd.DataFrame(controls).query("protocol==@protocol").groupby(["target","method"]).mean(numeric_only=True)
        for name in ("SVR","Local mean"):
            record(name,protocol,"ratio",c.xs(name,level=1).ratio)
        record("SVR minus local mean",protocol,"ratio",c.xs("SVR",level=1).ratio-c.xs("Local mean",level=1).ratio)
        v = pd.DataFrame(coverage).query("protocol==@protocol").groupby(["target","scale"]).mean(numeric_only=True)
        for scale in v.index.get_level_values(1).unique():
            t = v.xs(scale,level=1)
            for metric in ["coverage","cliff_coverage","width","score","tight80","tight90"]:
                record(scale,protocol,metric,t[metric])
            record(scale,protocol,"paired_score_delta",t.score-v.xs("constant",level=1).score)
        ranks=pd.DataFrame(ranking).query("protocol==@protocol").groupby(["target","signal"]).mean(numeric_only=True)
        for sig in ranks.index.get_level_values(1).unique():
            r=ranks.xs(sig,level=1)
            for metric in ["mae","kept_mae","enrichment","oriented_rho"]:
                record(sig,protocol,metric,r[metric])
    pd.DataFrame(agg).to_csv(OUT/"dev_summary.csv",index=False)


if __name__=="__main__":
    OUT.mkdir(exist_ok=True,parents=True)
    run_stats()
