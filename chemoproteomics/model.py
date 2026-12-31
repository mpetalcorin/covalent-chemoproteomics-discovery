"""Held-out-family response regression and budget-matched simulated acquisition."""
import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_squared_error,mean_absolute_error
from scipy.stats import spearmanr
from .simulate import DESCRIPTORS,BITS,SITE_FEATURES

def features(est,compounds,sites,split):
    table=(est.merge(compounds,on="compound_id",validate="many_to_one")
           .merge(sites,on="site_id",validate="many_to_one")
           .merge(split[["compound_id","split"]],on="compound_id",validate="many_to_one"))
    # Only pre-assay synthetic descriptors enter models, never estimated response,
    # hit status, replicate counts, family IDs, oracle or post-assay metadata.
    d=table[DESCRIPTORS].to_numpy(); s=table[SITE_FEATURES].to_numpy()
    x=np.column_stack([d,table[BITS].to_numpy(),s,d*s,np.sum(d*s,axis=1),np.abs(d-s)])
    return table,x

def rmse(y,p): return float(np.sqrt(mean_squared_error(y,p)))

def make_tree(seed=41,n=80,leaf=4):
    return ExtraTreesRegressor(n_estimators=n,min_samples_leaf=leaf,max_features=.8,random_state=seed,n_jobs=2)

def evaluate(table,x,oracle):
    valid=table.p_value.notna().to_numpy()
    y=table.mean_effect.to_numpy()
    train=(table.split=="train").to_numpy()&valid
    val=(table.split=="validation").to_numpy()&valid
    test=(table.split=="test").to_numpy()&valid
    # Tune only on validation; final fits use train only to keep roles distinct.
    candidates=[]
    for a in [.1,1,10,100]:
        m=make_pipeline(StandardScaler(),Ridge(alpha=a)).fit(x[train],y[train])
        candidates.append((rmse(y[val],m.predict(x[val])),a,m))
    _,alpha,ridge=min(candidates,key=lambda t:t[0])
    candidates=[]
    for leaf in [2,4,8]:
        m=make_tree(41,100,leaf).fit(x[train],y[train])
        candidates.append((rmse(y[val],m.predict(x[val])),leaf,m))
    _,leaf,tree=min(candidates,key=lambda t:t[0])
    constant=float(y[train].mean())
    models={"mean":None,"ridge":ridge,"extra_trees":tree}
    metrics=[]; predictions=[]
    for name,m in models.items():
        for regime,mask in [("validation",val),("test",test)]:
            pred=np.full(mask.sum(),constant) if m is None else m.predict(x[mask])
            frame=table.loc[mask,["compound_id","site_id","family_id","mean_effect"]].copy()
            frame["prediction"]=pred
            frame=frame.merge(oracle,on=["compound_id","site_id"],validate="one_to_one")
            groups=frame.family_id.unique()
            # Family cluster bootstrap: only 3 distinct groups; conditional and exploratory.
            rng=np.random.default_rng(120)
            by=np.array([(np.sum((g.prediction-g.mean_effect)**2),len(g)) for _,g in frame.groupby("family_id")])
            ix=rng.integers(0,len(by),(500,len(by)));sample=by[ix].sum(axis=1)
            ci=np.quantile(np.sqrt(sample[:,0]/sample[:,1]),[.025,.975])
            corr=spearmanr(frame.mean_effect,frame.prediction).statistic if name!="mean" else None
            metrics.append({"model":name,"split":regime,"rows":len(frame),"families":len(groups),
                            "observed_rmse":rmse(frame.mean_effect,frame.prediction),
                            "oracle_rmse":rmse(frame.latent_effect,frame.prediction),
                            "mae":float(mean_absolute_error(frame.mean_effect,frame.prediction)),
                            "spearman":float(corr) if corr is not None and np.isfinite(corr) else None,
                            "rmse_ci_low":float(ci[0]),"rmse_ci_high":float(ci[1])})
            if regime=="test":
                frame["model"]=name;predictions.append(frame)
    return pd.DataFrame(metrics),pd.concat(predictions,ignore_index=True),{"ridge_alpha":alpha,"tree_leaf":leaf}

def acquisition(table,x,repeats=3):
    """Replay a finite synthetic pool; no real compounds, molecules or proposals."""
    valid=table.p_value.notna().to_numpy()
    y=table.mean_effect.to_numpy()
    train=(table.split=="train").to_numpy()&valid
    test=(table.split=="test").to_numpy()&valid
    train_scope=(table.split=="train").to_numpy()
    ids=np.array(sorted(table.loc[train_scope,"compound_id"].unique()))
    compound=table.compound_id.to_numpy()
    rows=[]; selections=[]
    for seed in range(repeats):
        init=np.random.default_rng(700+seed).choice(ids,12,replace=False)
        for strategy in ["random","uncertainty"]:
            chosen=set(init.tolist())
            rng=np.random.default_rng(900+seed)
            for step in range(4):
                mask=train&np.isin(compound,sorted(chosen))
                model=make_tree(seed=100+seed,n=35,leaf=4).fit(x[mask],y[mask])
                pred=model.predict(x[test])
                rows.append({"seed":seed,"strategy":strategy,"round":step,"labelled_compounds":len(chosen),
                             "test_observed_rmse":rmse(y[test],pred)})
                if step==3:break
                pool=sorted(set(ids)-chosen)
                if strategy=="random":
                    added=rng.choice(pool,6,replace=False).tolist()
                else:
                    pm=train_scope&np.isin(compound,pool)
                    # Pool labels are never used for acquisition; average disagreement only.
                    arr=np.stack([t.predict(x[pm]) for t in model.estimators_])
                    sd=arr.std(axis=0)
                    utility=pd.DataFrame({"compound_id":compound[pm],"spread":sd}).groupby("compound_id").spread.mean()
                    added=utility.sort_values(ascending=False,kind="stable").head(6).index.tolist()
                assert not (set(added)&chosen)
                for c in added:selections.append({"seed":seed,"strategy":strategy,"round":step+1,"compound_id":c})
                chosen.update(added)
    return pd.DataFrame(rows),pd.DataFrame(selections)
