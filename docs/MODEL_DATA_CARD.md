# Model and data card

## Intended use
Demonstrate reproducible quantitative analysis, transparent uncertainty, scientific data engineering and held-out-family evaluation using an entirely artificial dataset. The code and results were developed with AI assistance and the published metrics were actually executed.

## Data provenance
No experimental measurements, patient data, proprietary libraries, real compound structures, public proteomics databases, biological sequences, real target annotations or laboratory procedures are used. Artificial feature names and identifiers have no physical interpretation. The simulator uses a deliberately learnable mathematical response relation. An oracle is included only in synthetic evaluation.

## Boundaries
The results do not validate chemistry, covalent binding, target occupancy, selectivity, off-target effects, clinical utility, synthesis, molecular docking, real molecular representation learning or therapeutic discovery. The data are neither proteomic spectra nor raw instrument files. The statistical assumptions are simplified; low observed simulation false discovery is not a promise of general FDR control. Model features are not chemical fingerprints. The acquisition experiment selects anonymous labels from a fixed generated pool, not compounds for real-world use.

## Evaluation and governance
Keep compound families separate, freeze pre-assay features, fit from observed complete-pair estimates, use validation only for model selection, report all comparator outcomes, and do not overinterpret the three-family test bootstrap. For real licensed studies, establish a data contract, explicit sample identifiers, assay-aware raw processing, suitable controls and sample dependence, robust missing-data and batch analysis, independent experimental confirmation and review before scientific decisions. The reference implementation includes automated verification but is not production software. Container execution and remote continuous verification are not established by local tests.
