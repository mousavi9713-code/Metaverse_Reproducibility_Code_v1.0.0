# Metaverse-based learning in medical and paramedical education

**Reproducibility package 2.0.0** for *Behavioral Intention to Use Metaverse-Based Learning Among Medical and Paramedical Students at Mashhad University of Medical Sciences, Iran: A Cross-Sectional Study*. The study uses 185 observations from one institution. Python is the primary workflow. R provides a post hoc software check of the conventional PLS-PM estimator on the same sample.

## Start with the aggregate evidence

No participant data are distributed. Use Bash in the repository root, Python 3.12.16 and an isolated environment. The public checks require no R installation. They recompute differences, Holm adjustments, table panels and agreement decisions from aggregate estimates. They cannot refit the models.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python verify_release.py
python build_tables.py --out outputs/tables
mkdir -p outputs/figure
cp aggregate/validation/*Comparison.csv outputs/figure/
(cd outputs/figure && python ../../validation/figure_s2.py)
```

Open [Table S12](generated/Table_S12.html) locally. Its CSV panels and [Table 4](generated/Table4.csv) retain numerical precision. [Figure S2](generated/Figure_S2.pdf) shows the identity line. Absolute differences were at most 7.77e−16 for the 25-item model and 1.34e−11 for the 17-item model. All 20 Holm classifications agreed, with six of 13 and seven of seven below 0.05, respectively. See [interpretation and limits](docs/validation_scope.md) for the primary PU → BI interval discrepancy and the group reconstruction.

## Data governance and input contract

Participant-level data are withheld because a single institution and small educational groups create a risk of re-identification. Requests for the de-identified analytical dataset should be sent to Khalil Kimiafar (Khalil.kimiafar@gmail.com) with a research purpose and data-protection plan. Access is subject to institutional ethics requirements and confidentiality safeguards (IR.MUMS.FHMPM.REC.1405.101). No access is guaranteed. Store authorized inputs, temporary files, logs, model objects and subgroup plots outside the repository. No synthetic results are used.

| Private file | Required content |
|---|---|
| Metaverse_25Item_Primary_Scored_Data.csv | Original analytical order. Unique local ID, Faculty_EN (Medicine 98, Paramedical sciences 87), Study_Category_EN, Gender_EN, Degree_EN, Entry_Year_Clean and Entry_Semester_EN. All 26 scored items including PU4 must be present. Retain the supplied score summaries for the raw audit. |
| scored_items_only.csv | Validation order. Exactly 185 rows. Columns in order PIIT1–4, PCR1–4, SE1–3, PEU1–4, PU1–3, PE1–4, BI1–3. No extra columns. |
| MedicalMetaverse.csv, Paramedical Metaverse.csv, Metaverse_Cleaned_Scored_Data.csv | Optional original Persian exports and complete scored data for provenance checks. Preserve native headers and ordering. |

The scored files contain the same multiset of 25-item responses in different row orders. Keep both original orders for exact seed-based replication. Do not reverse-score scored inputs. The raw audit separately checks PIIT3 and PCR1/2. Neither imputation nor participant removal is part of the validation.

## Restricted execution

Use new directories outside the working tree. Only run this section with authorized data. The commands below assume a sibling directory named private_data. Omit --skip-raw-audit when all raw files are available. Quick mode is a routing check with 35 pooled and subgroup draws, 25 permutations, 25 calibrated draws and one 10-fold repetition. Never use quick results for publication.

```bash
D=../private_data
python run_all.py --data-dir "$D" --output ../smoke --mode quick --skip-raw-audit
python run_all.py --data-dir "$D" --output ../estimates --mode full --skip-raw-audit
python test_fold_isolation.py "$D/Metaverse_25Item_Primary_Scored_Data.csv"
python trace_subgroup.py "$D/Metaverse_25Item_Primary_Scored_Data.csv"
```

For R use R 4.5.0 with cSEM 0.7.1. Install cSEM and its dependencies from CRAN with a writable R library. If the current version differs, install the 0.7.1 source from the CRAN archive after the dependencies. Only run the archive command when required. For exact restoration compare [recursive dependencies](docs/R_dependencies.csv), [installed packages](docs/packages.csv), [session and function arguments](docs/point.log) and [Python environment](docs/python-lock.txt). The recorded environment was Debian 13, x86-64, BLAS/LAPACK 3.12. R package build versions can differ from the runtime. Numerical libraries may change the last digits. The archive checksum for cSEM_0.7.1.tar.gz is cb1faae049a7601b2f9ef3b360085dd53fe60c304b885edf55eb7448d5577733 (SHA-256).

```r
install.packages("cSEM", repos="https://cloud.r-project.org")
if (packageVersion("cSEM") != "0.7.1") {
  install.packages("https://cran.r-project.org/src/contrib/Archive/cSEM/cSEM_0.7.1.tar.gz", repos=NULL, type="source")
}
stopifnot(packageVersion("cSEM") == "0.7.1")
```

```bash
bash validate.sh "$D" ../csem_run
python compare_runs.py ../estimates ../csem_run ../paired_results
```

The wrapper uses the root Python estimator for the diagnostic trace and copies the restricted validation file to the private run folder. R point estimates precede comparison and bootstrap. Diagnostics then check OLS, loadings and R² from exported weights and reconstruct bootstrap results. Complete RDS fits contain data and construct scores. Do not publish these objects. The last command builds tables from the new fits, retaining the archived S3 source for comparison. Numerical regression tests target these exact study inputs.

## Analysis map and random streams

| Output | Implementation and settings |
|---|---|
| Tables 1–2 and S1, S7, S11 | metaverse_initial_audit.py and audit_PCR_items.py check coding. metaverse_descriptives_and_figures.py computes descriptive summaries, Welch tests, Hedges g and Holm. revision_tables.py counts categories and computes within-faculty Kruskal–Wallis tests. Questionnaire wording and editorial material are outside the code. |
| Tables 3–5, S2, S5–6 | metaverse_full_structural_reanalysis.py fits 25, 26 and 17 items with 5,000 participant draws each (20261029), BI direct, indirect, specific PEU → PE → BI and total effects, R², reliability, AVE and HTMT. Structural f² uses fixed scores. revision_tables.py adds cross-loadings, item diagnostics, Fornell–Larcker and inner VIF. metaverse_common_method_fit.py adds PCA, VIF and approximate SRMR. |
| Tables S5, S6, S8, S10 | fast_boot.py fits 25/17 and their calibrated versions (20261029), 24/16 excluding PE4 (20261212). extra_boot.py produces 25/26 loading intervals and paths (20261029). All use 5,000 draws each. Parallel batches iterate to a common tolerance. Tiny differences from individual stopping are expected. Faculty draws are stratified with weights proportional to 2191/98 and 913/87. |
| Tables S3 and S5 | metaverse_faculty_micom_mga.py runs 5,000 size-preserving permutations per specification (20261029) and a separate 5,000 bootstrap attempts per faculty (20261130). Archived values and current estimates are labelled separately. See docs/validation_scope.md. |
| Table 5, S4–5 | Comment4_fold_safe_PLS_predict.py and metaverse_PU4_predictive_comparison.py use 10 × 10 repeated folds (20261029). Standardization, weights, coefficients, loadings and benchmarks are trained within folds. The 20,000 paired sign-flips use 20261029 + target index + 10 × contrast index, zero-based in code order. |
| S9 | Comment5_power_sensitivity_reproducible.py uses deterministic sensitivity calculations. |
| Table S12 | validation/models.R, point.R, compare.py, bootstrap.R and build_tables.py. R Mersenne-Twister seed 20261214, inversion and rejection sampling. Reuse 5,000 participant index sets for both models. Python uses NumPy default_rng with seed 20261029. The comparison uses full precision. |
| Figures | Descriptive script for 1, 5 and 6. metaverse_figures_from_results.py for 2, 3 and a reduced-map rendition. ipma.py produces the reduced Figure 4 and full exploratory map proposed as S1. validation/figure_s2.py produces S2. Figures are numerical reconstructions. Small-cell graphics remain restricted. |

The full runner is authoritative for the revision. The original model module is retained byte-for-byte, including its legacy standalone defaults. Do not invoke that module directly for revision inference. Its standalone 2,000-draw scenario is superseded. The calibration module supplies weighted estimation functions. The full runner selects the 5,000-draw batch workflow. The public release contains no original workbook or individual predictions.

## File conventions

- aggregate/python holds model-specific bootstrap summaries and IPMA coordinates. aggregate/results contains scalar-model, diagnostic and prediction outputs. aggregate/tables contains measurement and sensitivity panels.
- aggregate/validation holds all point comparisons and cSEM percentile summaries. aggregate/archived is historical evidence. aggregate/groups is the new reconstruction. Neither group directory represents cSEM output.
- generated contains display figures and machine-readable tables. docs contains environment and run evidence. Run `sha256sum -c SHA256SUMS.txt` from the root of an unmodified release on Linux.
- Consult CITATION.cff for citation metadata. This code estimates associations. No independent PLSpredict or empirical validation claim is made.
