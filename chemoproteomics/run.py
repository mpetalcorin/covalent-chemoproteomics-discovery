"""Generate, analyse, benchmark, and build queryable outputs."""
import argparse,json,platform,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import scipy,sklearn
from .simulate import simulate,split_families,SEED
from .statistics import correct,infer,evaluate_calls,selectivity,MIN_EFFECT,FDR
from .model import features,evaluate,acquisition
from .database import create_database

def dump(path,obj):path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def df_hash(df):return hashlib.sha256(df.to_csv(index=False).encode()).hexdigest()

def plots(out,est,oracle,metrics,al,corr):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"savefig.dpi":125})
    m=est.merge(oracle,on=["compound_id","site_id"])
    fig,axs=plt.subplots(1,2,figsize=(10,4.2),layout="constrained")
    for ax,k,label in [(axs[0],"raw_mean","Uncorrected"),(axs[1],"mean_effect","Reference corrected")]:
        ax.scatter(m.latent_effect,m[k],s=5,alpha=.25,c="#007c83",edgecolors="none")
        ax.plot([-.35,1.8],[-.35,1.8],"--",lw=1,c="#384655")
        ax.set(title=label,xlabel="Synthetic latent response",ylabel="Mean paired log2 difference",xlim=(-.15,1.7),ylim=(-.35,1.8))
    fig.savefig(out/"batch_correction.png");plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.7,4.4),layout="constrained")
    t=metrics[metrics.split=="test"]
    xx=np.arange(len(t)); w=.33
    ax.bar(xx-w/2,t.observed_rmse,w,label="Measured proxy",color="#1b8078")
    ax.bar(xx+w/2,t.oracle_rmse,w,label="Synthetic oracle",color="#627baf")
    ax.set_xticks(xx,t.model.str.replace("_"," "));ax.set(ylabel="RMSE (lower is better)",title="Held-out compound families")
    ax.legend();ax.grid(axis="y",alpha=.2)
    fig.savefig(out/"model_benchmark.png");plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.7,4.4),layout="constrained")
    for strategy,g in al.groupby("strategy"):
        agg=g.groupby("labelled_compounds").test_observed_rmse.agg(["mean","min","max"])
        ax.plot(agg.index,agg["mean"],marker="o",label=strategy)
        ax.fill_between(agg.index,agg["min"],agg["max"],alpha=.12)
    ax.set(title="Budget-matched simulated acquisition replay",xlabel="Labelled synthetic compounds",ylabel="Held-out measured RMSE")
    ax.legend();ax.grid(alpha=.2)
    fig.savefig(out/"acquisition.png");plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,5),layout="constrained")
    mat=est.pivot(index="compound_id",columns="site_id",values="mean_effect").iloc[:24]
    im=ax.imshow(mat,aspect="auto",cmap="viridis",vmin=0,vmax=1.5)
    ax.set(title="Predefined subset: synthetic response profiles",xlabel="Anonymous sites",ylabel="First 24 compound identifiers")
    ax.set_xticks(range(0,len(mat.columns),5),mat.columns[::5],rotation=45);ax.set_yticks(range(0,len(mat.index),4),mat.index[::4])
    fig.colorbar(im,ax=ax,label="Corrected mean log2 difference")
    fig.savefig(out/"response_heatmap.png");plt.close(fig)

def main(out="results",repeat=3,seed=SEED):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    ds=simulate(seed);split=split_families(ds.compounds)
    data,corr=correct(ds.measurements,ds.references)
    est=infer(data);profile=selectivity(est,ds.sites)
    calls=evaluate_calls(est,ds.oracle)
    table,x=features(est,ds.compounds,ds.sites,split)
    metrics,pred,params=evaluate(table,x,ds.oracle)
    al,sel=acquisition(table,x,repeat)
    audit={"seed":seed,"compounds":len(ds.compounds),"families":int(ds.compounds.family_id.nunique()),
           "sites":len(ds.sites),"proteins":int(ds.sites.protein_id.nunique()),"paired_rows":len(data),
           "complete_pairs":int(data.corrected_delta.notna().sum()),"reference_pairs":len(ds.references),
           "missing_fraction":float(data.corrected_delta.isna().mean()),
           "split":split.groupby("split").agg(compounds=("compound_id","count"),families=("family_id","nunique")).to_dict("index"),
           "measurement_sha256":df_hash(ds.measurements),"reference_sha256":df_hash(ds.references),
           "threshold_log2":MIN_EFFECT,"fdr":FDR,"data_scope":"artificial proxy; no molecular structures or biological data"}
    assert not set(split.query("split=='train'").family_id)&set(split.query("split=='test'").family_id)
    db=create_database(out/"chemoproteomics.sqlite",ds,data,corr,est,profile,split,pred)
    dump(out/"data_audit.json",audit);dump(out/"hit_metrics.json",calls);dump(out/"database_audit.json",db);dump(out/"model_parameters.json",params)
    dump(out/"environment.json",{"python":platform.python_version(),"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"sklearn":sklearn.__version__,"seed":seed,"acquisition_repeats":repeat})
    metrics.to_csv(out/"model_metrics.csv",index=False);al.to_csv(out/"acquisition_metrics.csv",index=False)
    sel.to_csv(out/"acquisition_log.csv",index=False)
    # Fixed first 12 compound profiles for transparent display, not a best-case sample.
    chosen=sorted(ds.compounds.compound_id.unique())[:12]
    examples=est[est.compound_id.isin(chosen)].merge(ds.oracle,on=["compound_id","site_id"])
    # Full data and prediction tables are available in generated SQLite, not duplicated.
    examples.to_csv(out/"response_examples.csv",index=False)
    profile.to_csv(out/"profile_summary.csv",index=False);split.to_csv(out/"family_split.csv",index=False)
    plots(out,est,ds.oracle,metrics,al,corr)
    print(json.dumps({"audit":audit,"calls":calls,"database":db,"test_metrics":metrics[metrics.split=="test"].to_dict("records")},indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--output",default="results");p.add_argument("--repeat",type=int,default=3);p.add_argument("--seed",type=int,default=SEED)
    args=p.parse_args()
    if args.repeat<1:p.error("repeat must be positive")
    main(args.output,args.repeat,args.seed)
