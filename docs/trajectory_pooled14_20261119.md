# Released 14-feature CODEX pseudotime and held-out associations

The accepted CODEX table supplies four core endocrine features (beta, alpha, delta and CHGA-positive hormone-negative), one peri-islet exocrine feature, and nine pooled features (CD8a T, CD4 T, B, stromal, blood-vessel endothelium, neural, lymphatic endothelium, Gal3-positive macrophage and Gal3-negative macrophage). For each pooled class we sum the core and peri raw counts before calculating log1p(count / max(core endocrine count, 1)). The two macrophage features additionally pool older phenotype labels by Gal3 sign. QC and unresolved classes are excluded. The Scanpy and destiny implementations produce the same input matrix on both accepted and revised typing fixtures. The number of available classes can differ in another panel.

The analysis uses the Scanpy 15-neighbor cosine graph at a minimum of ten total core cells. All 1,398 objects from 20 subjects had finite pseudotime. The ND root is 6356_Islet_133. Area, marker intensity and structure-overlap fractions were held out. Counts of structurally typed cells enter the graph, so their associated overlap fractions are biologically related to some inputs. All results below describe associations within subjects in cross-sectional tissue.

For each subject we calculated the Spearman correlation with oriented DPT, then summarized subject correlations by their median. The two-sided exact sign test assesses consistency in direction across subjects. Benjamini–Hochberg adjustment was applied separately across six overlap measurements and across 31 peri-protein measurements for each model and cohort. Each region's overlap endpoint is the mean cell-outline overlap fraction including zeroes. Peri-marker expression is the mean released signal across cells in the outer 20 µm band. Area adjustment residualizes ranked pseudotime and ranked outcome on ranked section area within each subject. A sensitivity analysis applies the same fitted DPT to the subset with at least one typed core beta cell.

| Held-out overlap | Median rho | q | Area-adjusted median rho | Area-adjusted q |
|---|---:|---:|---:|---:|
| Core nerve | 0.132 | 0.024 | 0.118 | 0.015 |
| Peri nerve | 0.050 | 0.316 | 0.013 | 0.824 |
| Core lymphatic | 0.100 | 0.024 | 0.053 | 0.824 |
| Peri lymphatic | 0.140 | 0.173 | 0.099 | 0.395 |
| Core blood vessel | 0.041 | 0.824 | −0.060 | 0.395 |
| Peri blood vessel | 0.088 | 0.024 | 0.033 | 0.395 |

Area increased with DPT in 19/20 subjects (median rho 0.371, p 0.000040). Eight peri proteins had positive unadjusted associations at q < 0.05: LGALS3, CD35, SMA, CD45, CD8a, ColIV, HLADR and VIM. After size adjustment LGALS3 was positive, while INS, BCatenin and NaKATPase were negative at q < 0.05. In the beta-present sensitivity the area association persisted and unadjusted core nerve and lymphatic overlap remained positive. The area-adjusted core nerve association had q = 0.476 in that subset.

The reproducible fit and tests are in scripts/research/trajectory_overlap_20261119/fit14.py and associations.py. Results, per-subject coefficients, object-level values and the figure are in output/trajectory14_20261119. HiPerGator job 52001280 reproduced the same root, median subject correlations and q-values, with a maximum pseudotime difference of 2.39e-7. Historical results computed from the core-only or region-separated graphs describe different orderings.

The Senior and Senior-v3 islet-composition producers apply the same raw-count pooling policy to their measured classes. The Senior 20-subject cohort lacks the resolved CODEX panel, retains its own neighbor metric and root rules, and its 8,669-object fit failed its within-T1D subject-effect gate (eta-squared 0.210, ceiling 0.15). Its separate single-cell marker display therefore continues to use its existing validated data.

Development and production both passed 49 authenticated browser checks and 15 access checks. All 1,398 pseudotimes read from the running production container matched the analysis values exactly. See [deployment receipt](evidence/production_trajectory14_20261119.json) and [all held-out tests](evidence/trajectory14_heldout_20261119.csv).
