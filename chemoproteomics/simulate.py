"""Artificial paired log-intensity measurements; no molecular structures or sequences."""
from dataclasses import dataclass
import numpy as np
import pandas as pd

SEED = 2026
DESCRIPTORS = [f"d{i:02d}" for i in range(8)]
BITS = [f"f{i:02d}" for i in range(32)]
SITE_FEATURES = [f"s{i:02d}" for i in range(8)]

@dataclass
class Dataset:
    compounds: pd.DataFrame
    sites: pd.DataFrame
    measurements: pd.DataFrame
    references: pd.DataFrame
    oracle: pd.DataFrame

def simulate(seed=SEED):
    rng = np.random.default_rng(seed)
    n_families, members, n_sites, reps = 15, 8, 36, 6
    family = np.repeat(np.arange(n_families), members)
    centers = rng.normal(0, .85, (n_families, 8))
    d = centers[family] + rng.normal(0, .40, (len(family), 8))
    bits = (d @ rng.normal(0, 1, (8, 32)) + rng.normal(0, .6, (len(d), 32)) > 0).astype(int)
    # These are abstract attributes, not real molecular descriptors or fingerprints.
    compounds = pd.DataFrame({"compound_id": [f"C{i:03d}" for i in range(len(d))],
                              "family_id": [f"F{i:02d}" for i in family]})
    for i,k in enumerate(DESCRIPTORS): compounds[k] = d[:,i]
    for i,k in enumerate(BITS): compounds[k] = bits[:,i]
    s = rng.normal(0, .8, (n_sites, 8))
    s[:,0] += np.linspace(-.6,.6,n_sites)
    sites = pd.DataFrame({"site_id":[f"S{i:03d}" for i in range(n_sites)],
                          "protein_id":[f"P{i//2:03d}" for i in range(n_sites)]})
    for i,k in enumerate(SITE_FEATURES): sites[k]=s[:,i]
    # A deliberately learnable hidden interaction function, not a chemical model.
    score = (d @ s.T)/np.sqrt(8)
    linear = .18*d[:,0,None] + .12*s[None,:,1]
    effect = 1.15/(1+np.exp(-2.0*(score-.55))) + linear
    effect = np.clip(effect, 0, 1.6)
    # Batch/site differential offset is estimable from blinded reference pairs.
    batch_bias = rng.normal(0,.18,(3,n_sites)) + np.array([-.16,0,.22])[:,None]
    base = rng.normal(20,1.2,n_sites)
    refs=[]
    for b in range(3):
        for w in range(8):
            for j in range(n_sites):
                v=base[j]+rng.normal(0,.3)
                refs.append((f"B{b}",f"R{b}-{w}",f"S{j:03d}",v,v-batch_bias[b,j]+rng.normal(0,.075)))
    ref=pd.DataFrame(refs,columns=["batch_id","reference_id","site_id","control_log2","treated_log2"])
    rows=[]
    truth=[]
    for i in range(len(d)):
        for j in range(n_sites):
            truth.append((f"C{i:03d}",f"S{j:03d}",effect[i,j]))
            for r in range(reps):
                b=r//2
                baseline=base[j]+rng.normal(0,.35)
                treated=baseline-effect[i,j]-batch_bias[b,j]+rng.normal(0,.20+.035*abs(d[i,2]))
                control=baseline+rng.normal(0,.08)
                miss=.025+.035*(base[j]<19)+.045*(treated<18.3)
                if rng.random()<miss: treated=np.nan
                if rng.random()<.015: control=np.nan
                rows.append((f"C{i:03d}",f"S{j:03d}",r,f"B{b}",control,treated))
    obs=pd.DataFrame(rows,columns=["compound_id","site_id","replicate","batch_id","control_log2","treated_log2"])
    oracle=pd.DataFrame(truth,columns=["compound_id","site_id","latent_effect"])
    return Dataset(compounds,sites,obs,ref,oracle)

def split_families(compounds, seed=91):
    ids=np.array(sorted(compounds.family_id.unique()))
    ids=np.random.default_rng(seed).permutation(ids)
    mapping={k:split for split,a in [("train",ids[:9]),("validation",ids[9:12]),("test",ids[12:])] for k in a}
    out=compounds[["compound_id","family_id"]].copy()
    out["split"]=out.family_id.map(mapping)
    assert out.groupby("family_id").split.nunique().max()==1
    return out
