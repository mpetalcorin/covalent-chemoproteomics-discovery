"""A normalized, queryable SQLite research artifact with integrity checks."""
import sqlite3
from pathlib import Path
import pandas as pd
from .simulate import DESCRIPTORS,BITS,SITE_FEATURES

def create_database(path,dataset,corrected,correction,est,selectivity,split,predictions):
    path=Path(path)
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():path.unlink()
    con=sqlite3.connect(path)
    con.execute("PRAGMA foreign_keys=ON")
    try:
        con.executescript("""
        CREATE TABLE compound(compound_id TEXT PRIMARY KEY, family_id TEXT NOT NULL, split TEXT NOT NULL CHECK(split IN ('train','validation','test')));
        CREATE TABLE compound_feature(compound_id TEXT REFERENCES compound, feature_name TEXT, value REAL NOT NULL, PRIMARY KEY(compound_id,feature_name));
        CREATE TABLE protein(protein_id TEXT PRIMARY KEY);
        CREATE TABLE site(site_id TEXT PRIMARY KEY, protein_id TEXT NOT NULL REFERENCES protein);
        CREATE TABLE site_feature(site_id TEXT REFERENCES site, feature_name TEXT, value REAL NOT NULL, PRIMARY KEY(site_id,feature_name));
        CREATE TABLE batch(batch_id TEXT PRIMARY KEY);
        CREATE TABLE reference(batch_id TEXT REFERENCES batch, reference_id TEXT, site_id TEXT REFERENCES site, control_log2 REAL, treated_log2 REAL, PRIMARY KEY(batch_id,reference_id,site_id));
        CREATE TABLE correction(batch_id TEXT REFERENCES batch, site_id TEXT REFERENCES site, offset REAL NOT NULL, n_refs INTEGER NOT NULL, PRIMARY KEY(batch_id,site_id));
        CREATE TABLE measurement(compound_id TEXT REFERENCES compound, site_id TEXT REFERENCES site, replicate INTEGER, batch_id TEXT REFERENCES batch, control_log2 REAL, treated_log2 REAL, raw_delta REAL, corrected_delta REAL, PRIMARY KEY(compound_id,site_id,replicate));
        CREATE TABLE engagement(compound_id TEXT REFERENCES compound, site_id TEXT REFERENCES site, n_pairs INTEGER NOT NULL, raw_mean REAL, mean_effect REAL, sd REAL, se REAL, ci_low REAL, ci_high REAL, p_value REAL, q_value REAL, hit INTEGER CHECK(hit IN (0,1)), PRIMARY KEY(compound_id,site_id));
        CREATE TABLE profile(compound_id TEXT PRIMARY KEY REFERENCES compound, eligible_sites INTEGER, hit_sites INTEGER, hit_proteins INTEGER, strongest_protein TEXT REFERENCES protein, top_mean_effect REAL, top_to_second_gap REAL);
        CREATE TABLE prediction(compound_id TEXT, site_id TEXT, model TEXT, prediction REAL NOT NULL, PRIMARY KEY(compound_id,site_id,model), FOREIGN KEY(compound_id,site_id) REFERENCES engagement(compound_id,site_id));
        CREATE INDEX engagement_q ON engagement(q_value);
        CREATE INDEX measurement_batch ON measurement(batch_id,site_id);
        CREATE VIEW hit_overview AS SELECT e.compound_id,c.family_id,c.split,s.protein_id,e.site_id,e.mean_effect,e.q_value,e.n_pairs FROM engagement e JOIN compound c USING(compound_id) JOIN site s USING(site_id) WHERE hit=1;
        """)
        def put(table,df):df.to_sql(table,con,if_exists="append",index=False)
        put("compound",split[["compound_id","family_id","split"]])
        put("compound_feature",dataset.compounds.melt(id_vars="compound_id",value_vars=DESCRIPTORS+BITS,var_name="feature_name"))
        put("protein",dataset.sites[["protein_id"]].drop_duplicates())
        put("site",dataset.sites[["site_id","protein_id"]])
        put("site_feature",dataset.sites.melt(id_vars="site_id",value_vars=SITE_FEATURES,var_name="feature_name"))
        put("batch",pd.DataFrame({"batch_id":sorted(corrected.batch_id.unique())}))
        put("reference",dataset.references)
        put("correction",correction)
        put("measurement",corrected[["compound_id","site_id","replicate","batch_id","control_log2","treated_log2","raw_delta","corrected_delta"]])
        put("engagement",est)
        put("profile",selectivity)
        put("prediction",predictions[["compound_id","site_id","model","prediction"]])
        assert not con.execute("PRAGMA foreign_key_check").fetchall()
        assert con.execute("PRAGMA integrity_check").fetchone()[0]=="ok"
        tables=["compound","compound_feature","protein","site","site_feature","batch","reference","correction","measurement","engagement","profile","prediction"]
        return {"integrity":"ok","counts":{t:con.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in tables},
                "hit_view_count":con.execute("SELECT COUNT(*) FROM hit_overview").fetchone()[0]}
    finally:con.close()
