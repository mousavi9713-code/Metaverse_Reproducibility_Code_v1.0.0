# Changes proposed for 2.0.0

Base tree 5aef9bce11a3126975cc5d6cc6bc431d10d5062e. The repository name retains v1.0.0.

- Added tested cSEM estimation, convergence and orientation logs, raw-precision comparisons, bootstrap validation, a diagnostic trace, Table S12 and Figure S2.
- Added revision bootstrap scripts for calibrated and PE4-exclusion models, item intervals, recalculated tables, both importance–performance maps, group and fold checks.
- Updated the full runner to use 5,000 draws for calibration. Extended group analysis to PU4 retention and additional interval outputs. Updated the Figure 4 renderer to use the reduced model.
- Separated archived S3 results from stochastic reconstructions. Replaced the rounded-value Table 4 workflow with full-precision Holm calculations in build_tables.py.
- Superseded the embedded v1 ZIP, duplicate README, draft response, Colab notebook and old checksum list. Their previous versions remain in Git history if the maintainer adopts the proposed update.
- The package does not assign a new licence, DOI, release date or publication status.
