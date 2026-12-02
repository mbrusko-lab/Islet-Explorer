# Statistics and methods (Panc_Floyd project record)

Sources: chats 822008a3 (2026-03-25), ce96cc38 (2026-04-25) and 872838af (2026-05-18), checked on 2026-11-24 against `app/shiny_app/R/utils_stats.R` (mtime 2026-10-26). Code excerpts below are from the current file.

## 1. The primary test as implemented

The Statistics tab's omnibus test is `lmer_test_donor()` in `utils_stats.R`. It fits a linear mixed model on islet-level rows with disease group as a fixed effect and donor as a random intercept:

```r
rdf$case_id_f <- factor(rdf$`Case ID`)
fit <- tryCatch(
  lmerTest::lmer(value ~ donor_status + (1 | case_id_f), data = rdf),
  error = function(e) e
)
# p-value: lmerTest anova(fit) -> Satterthwaite F-test
# ICC: VarCorr(fit); donor_var = vcov[grp == "case_id_f"], resid_var = vcov[grp == "Residual"]
# lme4::isSingular(fit) -> "Model is singular (zero donor variance)" warning
```

`factor()` turns the donor ID into a categorical grouping variable so that `(1 | case_id_f)` fits one intercept offset per donor; the same name is what `VarCorr()` reports, which is how the ICC lookup finds the donor variance. Pairwise contrasts come from `emmeans::emmeans(fit, pairwise ~ donor_status)` in `mod_statistics_server.R`, so they inherit the donor variance instead of re-fitting per pair. With about 12 denominator degrees of freedom on 15 donors, Satterthwaite is the appropriate small-sample choice; Kenward–Roger can be unstable at this size and Wald z tests would be anti-conservative.

## 2. Pseudoreplication safeguards and the May 2026 assessment

With thousands of islets nested in 15 donors, an islet-level one-way ANOVA treats islets as independent and produces artificially small p-values (the May 2026 review cited a `CLAUDE.md` note of p ≈ 1e-50 under that approach; the note is no longer in the current `CLAUDE.md` files). The May 2026 review found six safeguards working together:

1. the donor random intercept in the primary test;
2. `aggregate_to_donor()` — a donor-mean ANOVA or Kruskal–Wallis on N = 15, presented as a conservative cross-check whose agreement with the mixed model is shown in the pseudoreplication banner;
3. Cohen's d and its 95 % CI computed on donor means (n = 5 per group), deliberately wider than islet-level CIs;
4. donor-aggregated per-bin tests (`per_bin_donor_anova()`, `per_bin_donor_kendall()`, `per_bin_donor_pairwise()`) sharing one coverage rule — a bin is tested only if at least two groups each have at least two donors;
5. covariate models fit on donor-level data, since age and sex are donor attributes;
6. BH-FDR across the three pairwise contrasts, across the six sex-stratified contrasts, and across bins.

The review judged the design statistically sound and listed limitations to disclose rather than errors to fix: no random slope (the status effect is assumed equal across donors), Gaussian residuals applied to bounded proportions and to counts, a two-level structure with no section- or image-level random effect, and limited power with five donors per group — when the ICC exceeds about 0.5 the mixed model's effective sample size approaches the donor count. The UI reports the ICC per feature so users can judge this.

## 3. Added after the project (Oct 2026, present in `utils_stats.R`)

Two companion models now address the first limitation and the long-standing size question without changing the primary test:

- **`size_companion_models()`** mean-centres islet diameter (scaled by `SIZE_COMPANION_DIAM_SCALE = 100` for numerical conditioning) and tests each term against the error term for its own unit of replication, split-plot style: `donor_status` against the donor random intercept (between-donor), and diameter and status × diameter with a per-donor random slope (within-donor). It reports which error term the interaction received, so a fallback to islet-level degrees of freedom is visible. The code comments record why this matters on this cohort: diameter is a strong predictor (p < 2e-16 for most features), the diameter distribution differs by group (ND vs T1D Kolmogorov–Smirnov D = 0.091, p = 2.9e-06), and for some features the slope differs by status (status × diameter p < 2e-16 for prop_Beta cell and Ins_any). When that interaction is significant, the omnibus p is a marginal average over a group-dependent size mix — an estimand issue that must be shown, not left to inference from the per-bin views.
- **`age_group_companion_model()`** fits `value ~ donor_status + age_group + (1 | donor)` with a 13-year cut. Age comes from the H5AD `age` column (donor 112 differs between H5AD, 3.00, and nPOD metadata, 3.72; both are under 13). HbA1c and C-peptide are excluded on purpose because they are consequences of beta-cell loss, so adjusting for them would be mediator adjustment.

## 4. Why the app is more than a convenience (April 2026 analysis)

Asked for concrete, non-convenience reasons to build and use the app, the April 2026 chat separated capabilities that other tools do not readily reproduce from improvements that can be reported as numbers. Counts are April 2026 values (5,214 islets, 15 donors).

Capabilities: (1) one islet identity (Case ID + `islet_key`) resolved simultaneously in the OME-TIFF (Avivator/Viv), the QuPath GeoJSON segmentation, the per-islet single-cell table and the trajectory, so any islet driving a statistical claim can be audited; (2) core, 20 µm band and union quantified in parallel for every marker and phenotype on the same identity key; (3) readers and reviewers can re-run every filter and test choice — for example, whether an immune finding survives excluding islets under 50 µm or GADA-only Aab+ donors — so published claims become testable; (4) five data layers (raw multiplex image, segmentation, single-cell phenotypes, islet aggregates, donor metadata) joined by one composite key.

Quantifiable improvements, each reportable in a manuscript: (1) the gap between naive islet-level p-values and mixed-model or donor-level p-values, with the ICC, measures how much pseudoreplication would have inflated significance; (2) Poisson enrichment z-scores, `(observed − expected) / √expected` with `expected = tissue_proportion × peri_cells`, put peri-islet cell-type enrichment on one scale across donors and cell types (seven enrichment columns: CD8a T cell, CD4 T cell, T cell, B cell, macrophage, APCs, immune); (3) cell-count-weighted LOESS along pseudotime (`log1p(total_cells)` weights compress the 1,902:1 size range to about 11:1; point area `sqrt(total_cells)`), with weighted vs unweighted curves showing the distortion an unweighted fit would cause; (4) five numeric criteria for scVI batch correction from `retrain_scvi_no_covariates.py` (cosine silhouette for imageid vs donor status and their ratio, η² of imageid and status on top PCs, Spearman r of PCs with pseudotime, k-NN donor/status enrichment vs random); (5) size-stratified effects via per-bin tests and Kendall τ with BH across bins; (6) islet-level diffusion pseudotime as a continuous loss-of-insulin axis that is more sensitive to graded change than a three-group contrast; (7) reproducibility of every figure from one versioned data artifact plus public scripts.

## 5. Open methodological items carried forward

- **Model families.** For proportions near 0 or 1, a beta or beta-binomial GLMM (or an arcsine-square-root transform) would be more rigorous than a Gaussian LMM; for counts, Poisson or negative-binomial GLMMs. The zero-exclusion checkbox is only a partial mitigation.
- **Section- or batch-level random effect.** Not modelled; relevant if donors contributed sections imaged in different batches.
- **Systematic screening.** The manuscript plans called for running the model across every feature × region with BH correction across all tests and reporting the count of significant features and a ranked list. The March 2026 screening code in the drafts used `lm(value ~ donor_status + islet_diam_um)` and must not be reused as written; a screen should call `lmer_test_donor()` and `size_companion_models()` so it inherits the donor structure.
- **Manuscript disclosure.** State the random-intercept-only assumption, the Gaussian approximation for proportions, and the per-feature ICC.
