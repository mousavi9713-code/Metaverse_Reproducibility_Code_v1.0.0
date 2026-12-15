# Interpretation and audit boundaries

## Point estimates and inference

The reference file is the supplied 71-row table. Python initializes equal L2-normalized weights, uses population z scores, standardizes each proxy, orients weights to a positive mean and stops on the maximum blockwise L2 change. cSEM starts with equal weights, normalizes proxy variance and uses the maximum absolute element change. Both runs use tolerance 1e-9 and 500 iterations at most. Reflective syntax (=~), explicit modeA, Pearson correlation, path weighting, OLS and disabled disattenuation are recorded in the source and summaries. A negative block weight sum reverses its loadings and multiplies each path by the signs of both endpoints. R² is unchanged.

Both implementations used eight iterations in the primary model. In the reduced model cSEM stopped after six and Python after seven. Tracing the supplied Python algorithm showed agreement of the normalized sixth-step weights within 3.34e-16. The largest difference was for PEU4. All 71 differences were below 0.0001, 0.001 and 0.01. These are descriptive checks. No equivalence test was performed.

Each direct-path family uses nominal 95% percentile limits and two-sided p = min(1, 2 × (1 + min(count ≤ 0, count ≥ 0)) / (Bvalid + 1)). Apply Holm to unrounded values, separately within each model. R and Python use different random streams. All 20 Holm classifications agree. For primary PU → BI the Python interval is [0.00239, 0.26097] and the R interval is [−0.00639, 0.25757]. Neither adjusted p is below 0.05. PIIT and PCR estimates need measurement qualification. Post hoc models remain exploratory.

## Group evidence

The archived summaries come from the MICOM 25, MGA 25, Group Paths 25, Sensitivity MICOM and Sensitivity MGA sheets of Metaverse_25Item_Primary_Analysis.xlsx. The workbook records 5,000 permutations and 5,000 bootstrap samples but does not identify the original group RNG seed. The archived tables reproduce the source estimates. They are distinct from the present reconstruction. The original seed and full estimation conventions cannot be inferred from aggregate values.

The reconstruction uses pooled population SDs, re-estimated group weights, group mean differences, sample variance differences and log variance ratios. The original score scale may differ. The two variance metrics are distinct. Step 2 identifies PU and BI for the 25-item model and BI alone for 26 items. Only PU → BI has both endpoints meeting this condition in the primary specification. Its archived permutation p is 0.00219956 (Holm 0.02639472), compared with 0.00199960 (Holm 0.02399520) in the reconstruction. All 13 Holm decisions matched in both specifications. Archived subgroup intervals and permutation limits are not reproduced exactly. The additional 26-item medical subgroup bootstrap had 4,998 valid draws. Draws 318 and 4653 failed convergence and were excluded without replacement. This does not affect the pooled cSEM analysis.

## Interpretation

The study is cross-sectional. These checks do not establish causal effects, psychometric validity, external validity or independent replication of MICOM, MGA, predictive validation, IPMA or fit indices. SRMR is an approximation. Q²CV uses held-out errors relative to training means. No independent PLSpredict verification was performed. Repeated folds do not constitute an external cohort. The paired sign-flip test is exploratory. Performance in the importance–performance plots is the observed item mean rescaled from 1–5 to 0–100. Importance is the standardized total association with BI.
