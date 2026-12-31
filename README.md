# Covalent Chemoproteomics: Quantitative Discovery Analytics

**Paired-response analysis, statistical hit calling, scientific databases, pre-assay feature modelling and simulated iterative learning**

A reproducible computational study of the data lifecycle connecting quantitative compound–protein response proxies to statistical inference, curated relational data, predictive evaluation and budget-matched learning.

All compounds, site identities, protein identifiers, descriptor values, reference wells and measurements are artificial. This project does not contain real molecular structures, biological sequences, experiments, instrument spectra or therapeutic predictions. It is a methodological demonstration, not validated chemoproteomics.

## Workflow

```mermaid
flowchart LR
  A[Artificial assay and metadata] --> B[Paired QC and independent references]
  B --> C[Threshold tests and multiple testing]
  C --> D[Relational database and response profiles]
  A --> E[Compound-family partition]
  C --> E
  E --> F[Observed-response regression]
  F --> G[Held-out evaluation]
  F --> H[Budget-matched synthetic replay]
  D --> I[Notebook and visual analytics]
  G --> I
  H --> I
```

## Implemented research modules

| Module | Evidence |
|---|---|
| Paired dataset engineering | 120 artificial compounds, 15 families, 36 sites, 18 protein IDs, 25,920 paired rows |
| Reference correction | 864 independent reference pairs across three batches, missingness audit |
| Statistical hit calling | Minimum-effect one-sided tests, Benjamini–Hochberg adjustment, pointwise intervals |
| Response profiles | Site-level hit counts, descriptive protein-level response breadth and top-to-second response gap |
| Artificial feature engineering | Eight continuous, 32 binary and eight site attributes; pairwise interactions and strict outcome exclusion |
| Predictive modelling | Mean baseline, ridge, Extra Trees; family-separated validation and testing |
| Learning replay | Random versus tree-disagreement acquisition, equal budgets and three seeded repeats |
| Scientific database | SQLite with normalized metadata, linked measurements, statistics, predictions, integrity checks and query examples |
| Scientific software | Executable notebook, offline interactive dashboard, tests and container/CI recipes |

## Measured results

All numbers below come from the checked-in CPU execution. Oracle metrics are only possible in simulation.

| Assay and inference diagnostic | Result |
|---|---:|
| Complete paired rows | 24,571 / 25,920 |
| Eligible compound–site tests | 4,304 / 4,320 |
| Raw mean-effect RMSE | 0.14781 |
| Reference-corrected mean-effect RMSE | 0.10109 |
| Eligible hits called (q ≤ 0.05; effect > 0.40) | 878 |
| True-positive / false-positive calls in simulation | 876 / 2 |
| Precision / recall against synthetic oracle | 99.77% / 44.90% |

![Raw and corrected estimate error](results/batch_correction.png)

Reference correction reduced mean-effect RMSE by approximately 31.6% relative to the raw estimates. The hit calls are conservative in this particular run: precision is high but recall is low. Dependence between tests, reference-estimation uncertainty and selective missingness constrain inference. These observations do not establish universal FDR control or actual target engagement.

### Family-held-out benchmark

Labels are corrected mean observed responses, not the simulator oracle. Three entire compound families are held out for validation and three for testing. Sites are known across partitions.

| Model | Test observed RMSE | Test latent-oracle RMSE | Observed MAE |
|---|---:|---:|---:|
| Mean baseline | 0.34064 | 0.32454 | 0.27632 |
| Ridge | 0.14151 | 0.10123 | 0.11197 |
| Extra Trees | **0.12599** | **0.08012** | **0.09898** |

![Held-out-family prediction](results/model_benchmark.png)

The Extra Trees model reduces measured-proxy RMSE by about 11.0% relative to ridge in this simulation. The simulator was deliberately designed around informative abstract features; no inference about actual molecular representation learning is warranted.

### Budget-matched learning replay

Both policies begin with the same 12 labelled artificial compounds in each seed and add six per round. Three held-out families remain fixed and unqueried. Mean final measured-proxy RMSE at 30 labelled compounds is 0.13551 for random acquisition and 0.13406 for disagreement acquisition. Their curves cross and random acquisition is better at intermediate budgets; three runs are insufficient to establish an advantage.

![Acquisition replay](results/acquisition.png)

![Predefined response profiles](results/response_heatmap.png)

## Explore the evidence

- [Executed research notebook](notebooks/covalent_chemoproteomics_discovery.ipynb)
- [Interactive standalone dashboard](dashboard/index.html) — download the HTML file and open locally; comparisons, acquisition curves and a profile viewer.
- [Methods and scientific background](docs/METHODS.md) — assumptions, equations, statistical design, PubMed references and limitations.
- [Model and data card](docs/MODEL_DATA_CARD.md)
- [Engineering verification](docs/VERIFICATION.md)
- [SQL query examples](docs/QUERY_EXAMPLES.sql)
- [Data audit](results/data_audit.json), [hit metrics](results/hit_metrics.json), [model metrics](results/model_metrics.csv), [acquisition metrics](results/acquisition_metrics.csv), [database audit](results/database_audit.json).

## Reproduce locally

Use Python 3.12. From the repository root:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m chemoproteomics.run --output scratch/reproduction
```

The complete SQLite database, metrics, and plots are generated in the specified output directory; the checked-in report is unchanged. To generate the database beside the published outputs for interactive work, run the same command with --output results. The database itself is excluded from source control, so there is no opaque binary dataset to trust or install.

```bash
python -m pip install -r requirements-notebook.txt
jupyter lab notebooks/covalent_chemoproteomics_discovery.ipynb
python dashboard/build_dashboard.py
```

To query the generated database using Python's standard SQLite library:

```python
import sqlite3
with sqlite3.connect("scratch/reproduction/chemoproteomics.sqlite") as db:
    rows = db.execute("SELECT split, COUNT(*) FROM hit_overview GROUP BY split").fetchall()
    print(rows)
```

The example is read-only. More aggregate and integrity-oriented queries are in docs/QUERY_EXAMPLES.sql. The dashboard is completely offline. The notebook first displays the stored evidence and optionally regenerates an isolated experiment.

## Repository layout

```text
chemoproteomics/   Synthetic data, statistics, modelling, database, runner
tests/            Deterministic and integration assertions
notebooks/        Executed analysis narrative
dashboard/        Self-contained interactive report and builder
docs/             Methods, model card, verification, SQL examples
results/          Measured CSV/JSON results, figures and test log
Dockerfile        Reference container build
```

## Scope and next steps

The data have no real biological or chemical significance. The simulator cannot establish causal effects, chemical reactivity, therapeutic selectivity or model performance on real mass-spectrometry experiments. Real-data work would require licensed data, instrument and assay-specific preprocessing, relevant evidence standards, independent confirmatory measurements, valid uncertainty and a separate external evaluation. No production deployment, measured occupancy, docking, actual chemical library design or laboratory integration is claimed.

This repository was developed with AI assistance. The experimental output, local tests and database checks are measured rather than fabricated. Remote CI and container execution are separate from the reported local evidence.

The local unit test log records 13 passing tests. Dashboard generation and script syntax were checked; browser interaction testing was not possible in the reporting environment.
