"""Generate a self-contained interactive HTML report from measured artifacts."""
import json,csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
def js(name):return json.loads((root/"results"/name).read_text())
def rows(name,numeric):
    result=[]
    for r in csv.DictReader((root/"results"/name).open()):
        for k in numeric:r[k]=float(r[k]) if r[k] else None
        result.append(r)
    return result
data={"audit":js("data_audit.json"),"hits":js("hit_metrics.json"),
      "models":rows("model_metrics.csv",["observed_rmse","oracle_rmse","mae","rmse_ci_low","rmse_ci_high"]),
      "acquisition":rows("acquisition_metrics.csv",["seed","round","labelled_compounds","test_observed_rmse"]),
      "examples":rows("response_examples.csv",["mean_effect","latent_effect","q_value","ci_low","ci_high","n_pairs"])}
text=(root/"dashboard"/"template.html").read_text().replace("__DATA__",json.dumps(data,separators=(",",":"),allow_nan=False))
(root/"dashboard"/"index.html").write_text(text)
