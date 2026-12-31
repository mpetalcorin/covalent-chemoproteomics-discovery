# Engineering verification

| Concern | Evidence |
|---|---|
| Reproducible artificial source | Seed, hashes, deterministic generation test |
| Missing measurement handling | Pairwise complete observations, no zero imputation |
| Calibrated reference offsets | Independent reference rows, missing reference rejection |
| Statistical testing | Threshold-aware t tests, BH check and eligibility tests |
| Split isolation | Family-level partition audit and unit test |
| Feature isolation | Outcome mutation leaves model inputs invariant |
| Data integrity | SQLite primary and foreign keys; integrity and row-count checks |
| Predictive evidence | Measured validation and held-out-family regression metrics |
| Acquisition replay | Fixed budget, paired seeds, immutable test families and selected-ID log |
| Delivery | Executable notebook, offline HTML dashboard, container build recipe, CI workflow |

The checked-in unit-test log and result files are local execution evidence. The container is a reference recipe, not a verified image build. CI is configured to run unit tests and a short complete experiment. The generated SQLite file is intentionally excluded from source control; reproduce it locally from a fixed seed rather than trusting an opaque binary database.

Dashboard generation and JavaScript syntax were checked locally. A browser-render interaction test could not be run because the headless browser executable was unavailable; no browser verification is claimed.
