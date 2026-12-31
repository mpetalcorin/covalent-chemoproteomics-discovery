"""Paired-difference QC, reference-based correction and threshold-aware testing."""
import numpy as np
import pandas as pd
from scipy import stats

MIN_EFFECT = .40
FDR = .05

def bh(p):
    """Benjamini–Hochberg adjustment, excluding missing/ineligible tests."""
    p=np.asarray(p,dtype=float)
    out=np.full(p.shape,np.nan)
    idx=np.flatnonzero(np.isfinite(p))
    if not len(idx): return out
    if ((p[idx]<0)|(p[idx]>1)).any(): raise ValueError("Invalid p-values")
    order=idx[np.argsort(p[idx],kind="stable")]
    adj=p[order]*len(order)/np.arange(1,len(order)+1)
    out[order]=np.minimum(1,np.minimum.accumulate(adj[::-1])[::-1])
    return out

def correct(obs,refs):
    refs=refs.copy()
    refs["reference_delta"]=refs.control_log2-refs.treated_log2
    correction=(refs.groupby(["batch_id","site_id"],as_index=False)
                .reference_delta.agg(offset="median",n_refs="count"))
    if (correction.n_refs<4).any(): raise ValueError("Insufficient independent references")
    data=obs.merge(correction,on=["batch_id","site_id"],how="left",validate="many_to_one")
    if data.offset.isna().any(): raise ValueError("Missing batch-site calibration")
    data["raw_delta"]=data.control_log2-data.treated_log2
    data["corrected_delta"]=data.raw_delta-data.offset
    return data,correction

def infer(data,min_effect=MIN_EFFECT,min_pairs=4,fdr=FDR):
    rows=[]
    for (compound,site),g in data.groupby(["compound_id","site_id"],sort=True):
        x=g.corrected_delta.dropna().to_numpy()
        n=len(x); mean=x.mean() if n else np.nan
        raw=g.raw_delta.mean()
        sd=x.std(ddof=1) if n>1 else np.nan
        se=sd/np.sqrt(n) if n>1 else np.nan
        # Zero-variance samples are not eligible, preventing infinite evidence.
        eligible=n>=min_pairs and np.isfinite(se) and se>1e-10
        p=stats.t.sf((mean-min_effect)/se,n-1) if eligible else np.nan
        width=stats.t.ppf(.975,n-1)*se if eligible else np.nan
        rows.append((compound,site,n,raw,mean,sd,se,mean-width,mean+width,p))
    out=pd.DataFrame(rows,columns=["compound_id","site_id","n_pairs","raw_mean","mean_effect","sd","se","ci_low","ci_high","p_value"])
    out["q_value"]=bh(out.p_value)
    out["hit"]=(out.q_value<=fdr)&(out.mean_effect>min_effect)
    return out

def evaluate_calls(est,oracle,min_effect=MIN_EFFECT):
    m=est.merge(oracle,on=["compound_id","site_id"],validate="one_to_one")
    eligible=m.p_value.notna()
    e=m[eligible]
    positive=e.latent_effect>min_effect
    tp=int((e.hit&positive).sum());fp=int((e.hit&~positive).sum())
    fn=int((~e.hit&positive).sum())
    err=e.mean_effect-e.latent_effect
    raw=e.raw_mean-e.latent_effect
    return {"tests":int(eligible.sum()),"ineligible":int((~eligible).sum()),
            "called_hits":int(e.hit.sum()),"oracle_positive":int(positive.sum()),
            "true_positive":tp,"false_positive":fp,"false_negative":fn,
            "precision":tp/max(tp+fp,1),"recall":tp/max(tp+fn,1),
            "empirical_fdp":fp/max(tp+fp,1),"raw_rmse":float(np.sqrt(np.mean(raw**2))),
            "corrected_rmse":float(np.sqrt(np.mean(err**2)))}

def selectivity(est,sites):
    """Descriptive profile breadth, not a therapeutic selectivity claim."""
    g=est.merge(sites[["site_id","protein_id"]],on="site_id")
    finite=g[g.p_value.notna()].copy()
    scores=[]
    for c,x in finite.groupby("compound_id"):
        by=x.groupby("protein_id").mean_effect.max().sort_values(ascending=False)
        scores.append({"compound_id":c,"eligible_sites":len(x),"hit_sites":int(x.hit.sum()),
                        "hit_proteins":int(x.loc[x.hit,"protein_id"].nunique()),
                        "strongest_protein":str(by.index[0]),
                        "top_mean_effect":float(by.iloc[0]),"top_to_second_gap":float(by.iloc[0]-by.iloc[1])})
    return pd.DataFrame(scores)
