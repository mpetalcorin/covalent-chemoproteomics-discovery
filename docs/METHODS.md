# Methods and statistical design

## Research question

Can reference-controlled paired response measurements and pre-assay artificial features be used to build a reproducible end-to-end discovery analytics workflow? This is a stylised computational benchmark; it does not model chemistry, bind real proteins, infer molecular mechanisms, identify therapeutic leads, or validate selectivity in cells.

## Synthetic assay and metadata

The simulator creates 120 abstract compound IDs in 15 families of eight, 36 anonymous site IDs nested two per 18 protein IDs, eight continuous compound features, 32 projected binary features, and eight site features. Compound-family centres generate correlated features. These are not chemical fingerprints, physical descriptors, SMILES or biological sequences; no actual molecules, receptors or targets are represented. The latent non-negative response is a bounded sigmoid of a descriptor dot product plus small linear terms. The deliberately informative interaction features used by the regressors match the general mathematical form of the simulator; this is a controlled test of methodology, not evidence of molecular generalisation.

For each compound and site, six paired log2 proxy measurements are assigned two per each of three batches. Independent reference-only wells have latent response zero and the same batch/site differential shift. Missingness is a mix of random omission and lower proxy intensity, so estimation from complete pairs may be selectively biased. Pairwise differences use control minus treated; positive values indicate a larger simulated response. This is an intensity proxy, not a measured occupancy percentage or a validated assay-specific engagement transform.

## Statistical workflow

1. Estimate each batch/site offset as the median independent reference-pair difference from eight reference wells. Require at least four complete reference pairs. Subtract the reference offset from each measured pair.
2. Preserve missing values rather than substituting zero. Require at least four complete pairs, finite nonzero standard error and a unique compound/site/replicate key.
3. For each eligible compound/site, use the one-sided one-sample t statistic (mean corrected difference minus 0.40) divided by its standard error. The null is response at most 0.40 log2 units. Compute a pointwise two-sided 95% t interval separately. The threshold is an assumed synthetic relevance threshold, not an experimental decision rule.
4. Apply the Benjamini–Hochberg procedure across all eligible tests at q ≤ 0.05; require the estimated effect to exceed 0.40. Ineligible tests have missing p/q and are not hits. Report precision, recall and empirical false discovery proportion relative to the simulator oracle, conditional on eligible tests.
5. Summarise response breadth per compound using eligible sites, hit counts, protein aggregation and top-to-second protein response gaps. Protein-level summaries are descriptive maxima rather than independent protein-level tests, causal selectivity measures or rankings for real experimentation.

The paired test assumes approximately independent residuals conditional on reference estimates. Shared reference estimation creates correlations, and the reported standard errors do not propagate its uncertainty. The single simulated realisation cannot establish general FDR control, particularly under dependent tests, abundance-linked missingness or batch shifts. In a real study, use an assay-specific model with variance moderation, batch-aware or hierarchical error models, sample-level dependence, sensitivity analysis and independent confirmation; pre-specify effect and error-control thresholds.

## Predictive benchmark

Assign complete compound families to train (nine families, 72 compounds), validation (three, 24), or test (three, 24). All sites are shared; this is a new-family, known-site test, not a new-target, assay or domain-shift test. Labels are estimated observed proxy responses on eligible pairs. Features are pre-assay artificial continuous and binary descriptors, site attributes, pairwise products, absolute differences and a dot product. No latent oracle, p-value, hit status, family identifier, missingness or post-assay field enters features. Train on train families only. Compare mean, ridge (validation-select alpha from 0.1, 1, 10, 100), and Extra Trees (validation-select leaf size from 2, 4, 8). Report observed RMSE, latent-oracle RMSE, MAE and rank correlation, plus conditional observed RMSE family-cluster bootstrap intervals. The oracle is never used for fitting or tuning. With only three test families, bootstrap intervals are exploratory, not reliable population intervals.

## Simulated acquisition replay

Three independent seeded starting pools contain 12 already-observed compounds in train families. Compare random versus mean tree disagreement averaged over all assay sites of each unlabelled compound. Each adds six labels per round, three rounds, ending at 30. Eligibility and measured labels of pool compounds are hidden from policy ranking until their compounds have been selected. The fixed test families are never queried. Tree disagreement is a heuristic, not calibrated uncertainty. Repeated test scores are retrospective, not used to tune acquisition. The benchmark is an in-memory replay, not a synthesis, experimental feedback, molecular design or prospective clinical workflow. Report all runs, not just winners.

## Database and reproducibility

The normalized SQLite artifact contains compound, feature, protein, site, batch, reference, correction, paired measurement, engagement, descriptive profile and prediction tables with keys and foreign-key checks. The latent oracle is excluded from the database; separately generated synthetic example CSVs include it for auditing. Run the pipeline to generate the complete database and compare its schema and row counts to the audit. A fixed seed, environment record and hashes document the published run; versions may affect numerical details. Database outputs are reproducible locally and excluded from source control to avoid storing duplicate large generated artifacts.

## Scientific background

Mass-spectrometry chemoproteomics provides a broad conceptual motivation for quantitative studies of compound–protein interactions. These PubMed-indexed articles are background reading, not sources of the synthetic data or validation of this model.

1. Backus KM, et al. Proteome-wide covalent ligand discovery in native biological systems. Nature. 2016;534:570–574. [PubMed](https://pubmed.ncbi.nlm.nih.gov/27309814/).
2. Chan WC, Sharifzadeh S, Buhrlage SJ, Marto JA. Chemoproteomic methods for covalent drug discovery. Chem Soc Rev. 2021;50:8361–8381. [PubMed](https://pubmed.ncbi.nlm.nih.gov/34143170/).
3. Punzalan C, Wang L, Bajrami B, Yao X. Measurement and utilization of the proteomic reactivity by mass spectrometry. Mass Spectrom Rev. 2024;43:166–192. [PubMed](https://pubmed.ncbi.nlm.nih.gov/36924435/).
