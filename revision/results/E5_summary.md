# E5: inferential target and robustness of the ridge intervals

Script: `revision/E5_ridge_inference.R`. Reviewer #2, major comment 7 and minor comment 5. Run time 2.7 min.

## Estimand

The intervals of the paper (main_plosone.tex, Eqs. asympvar, asympbias, cis) target the population ridge projection beta_lambda at the selected lambda: the minimizer of the expected logistic loss plus lambda ||beta_{-1}||^2, on the standardized features retained by the recipe. Each slope is a partial association given the other retained features; it is neither the unpenalized logistic coefficient nor a causal effect. Under misspecification beta_lambda is still well defined, but the information meat is replaced by the empirical meat of the per-aria estimating functions (likelihood scores centred at their share of the penalty gradient 2 lambda (0, beta_{-1}), so that they sum to zero at the ridge solution; aria sandwich); under clustered dependence they are summed within clusters. No covariance accounts for the data-driven lambda or feature set; Steps 3--4 measure how much these move.

## Tuning and safeguards

Bonferroni over the p slopes (z = 3.172/3.180/3.172 for CS1/CS2/CS3); 10-fold y-stratified cv.glmnet with lambda_1se, fold seed 42; composer cluster bootstrap B = 200 (seed 987202226, 1.8 min in all), preprocessing fixed at the full-data prep, lambda re-selected with inner folds that keep the copies of an aria together. Safeguard counts: bootstrap lambda_1se at the null model 0/600; replicates with a zero-sd design column 0; recipe/glmnet warnings 0; negative two-way variances 0; out-of-fold folds at the null model 0. Clusters (CS1/CS2/CS3): composer 123/91/91, production 245/189/192, singer 611/289/327, character 32/31/31. With B = 200, the Bonferroni percentile interval is the sample range, and a sign flip rate below 1/200 cannot be resolved; a Bonferroni-level percentile check needs B > 1360.

## Table 1. Bonferroni-significant slopes at lambda_1se

Cell: number of significant slopes (headline slopes of the paper kept / headline count; median SE ratio to the model-based SE). case_studies.qmd checks its CS1 model-based and composer-clustered intervals against E5_ci_long.csv.

|Method                                                                 |CS1               |CS2               |CS3               |
|:----------------------------------------------------------------------|:-----------------|:-----------------|:-----------------|
|Model-based (paper)                                                    |7 (7/7); SE x1.00 |6 (6/6); SE x1.00 |5 (5/5); SE x1.00 |
|Sandwich, aria (misspecification-robust)                               |7 (7/7); SE x0.97 |7 (6/6); SE x0.97 |7 (5/5); SE x0.98 |
|Cluster: composer                                                      |6 (5/7); SE x0.99 |6 (6/6); SE x1.05 |4 (4/5); SE x1.16 |
|Cluster: production                                                    |7 (7/7); SE x0.97 |7 (6/6); SE x1.01 |5 (5/5); SE x1.08 |
|Cluster: singer                                                        |5 (5/7); SE x1.11 |6 (6/6); SE x1.14 |4 (4/5); SE x1.18 |
|Two-way: composer + singer                                             |6 (5/7); SE x1.03 |6 (6/6); SE x1.10 |2 (2/5); SE x1.20 |
|Cluster: character, z (singular meat)                                  |4 (4/7); SE x1.24 |4 (4/6); SE x1.21 |4 (3/5); SE x1.20 |
|Cluster: character, t(G - 1) (singular meat)                           |4 (4/7); SE x1.24 |3 (3/6); SE x1.21 |4 (3/5); SE x1.20 |
|Composer bootstrap, lambda fixed (normal)                              |6 (6/7); SE x1.00 |5 (5/6); SE x1.05 |4 (4/5); SE x1.17 |
|Composer bootstrap, lambda re-selected (Bonferroni percentile = range) |9 (7/7)           |9 (6/6)           |8 (5/5)           |

## Table 2. lambda sensitivity

Cell: significant slopes (headline kept / headline) [lambda, paper scale].

|lambda     |Covariance  |CS1              |CS2              |CS3             |
|:----------|:-----------|:----------------|:----------------|:---------------|
|lambda_min |Model-based |4 (4/7) [0.0073] |2 (2/6) [0.0069] |2 (1/5) [0.014] |
|lambda_min |Composer    |4 (3/7) [0.0073] |2 (2/6) [0.0069] |1 (1/5) [0.014] |
|half_1se   |Model-based |5 (5/7) [0.034]  |4 (4/6) [0.039]  |4 (3/5) [0.08]  |
|half_1se   |Composer    |6 (5/7) [0.034]  |4 (4/6) [0.039]  |3 (3/5) [0.08]  |
|lambda_1se |Model-based |7 (7/7) [0.068]  |6 (6/6) [0.077]  |5 (5/5) [0.16]  |
|lambda_1se |Composer    |6 (5/7) [0.068]  |6 (6/6) [0.077]  |4 (4/5) [0.16]  |
|double_1se |Model-based |9 (7/7) [0.14]   |8 (6/6) [0.15]   |9 (5/5) [0.32]  |
|double_1se |Composer    |6 (5/7) [0.14]   |7 (6/6) [0.15]   |7 (5/5) [0.32]  |

## Table 3. Headline slopes of CS1 and CS3

x = Bonferroni-significant at lambda_1se; sign stability over the 200 re-selected composer-bootstrap replicates; composer-significant count over the four lambdas; share of replicates whose re-run filter keeps the feature.

|CS |Feature                      |Est.   |Model |Aria |Composer |Production |Singer |2-way |Char. t |Boot fixed |Sign stab. |Composer over lambda grid |Kept by filter |
|:--|:----------------------------|:------|:-----|:----|:--------|:----------|:------|:-----|:-------|:----------|:----------|:-------------------------|:--------------|
|1  |Ambitus                      |0.130  |x     |x    |x        |x          |x      |x     |x       |x          |1.000      |4/4                       |1.00           |
|1  |DescendingIntervallicStd     |0.097  |x     |x    |x        |x          |x      |x     |x       |x          |1.000      |3/4                       |0.93           |
|1  |HighestNoteIndex             |-0.300 |x     |x    |x        |x          |x      |x     |x       |x          |1.000      |4/4                       |1.00           |
|1  |IntervalsDiminishedDesc_Per  |-0.095 |x     |x    |.        |x          |.      |.     |.       |.          |1.000      |0/4                       |0.98           |
|1  |IntervalsMinorAll_Per        |-0.103 |x     |x    |x        |x          |x      |x     |x       |x          |1.000      |4/4                       |0.94           |
|1  |LargestSemitonesAsc          |0.089  |x     |x    |x        |x          |x      |x     |.       |x          |1.000      |3/4                       |0.45           |
|1  |VoicePresence                |0.094  |x     |x    |.        |x          |.      |.     |.       |x          |1.000      |0/4                       |1.00           |
|3  |AbsoluteIntervallicTrimRatio |0.063  |x     |x    |.        |x          |.      |.     |.       |.          |1.000      |1/4                       |1.00           |
|3  |DescendingIntervallicStd     |0.067  |x     |x    |x        |x          |x      |.     |x       |x          |1.000      |2/4                       |0.96           |
|3  |HighestNoteIndex             |-0.139 |x     |x    |x        |x          |x      |.     |x       |x          |1.000      |4/4                       |1.00           |
|3  |LargestSemitonesAsc          |0.069  |x     |x    |x        |x          |x      |x     |x       |x          |1.000      |3/4                       |0.60           |
|3  |LargestSemitonesDesc         |-0.064 |x     |x    |x        |x          |x      |x     |.       |x          |1.000      |3/4                       |1.00           |

## Conclusions

- **Composer clustering and the composer bootstrap.** Clustering by composer (123/91/91 clusters in CS1/CS2/CS3, anonymous arias as singletons) scales the median slope SE by x0.99 (CS1) and x1.16 (CS3); the headline slope whose SE it inflates most is HighestNoteIndex (x1.93) in CS1 and HighestNoteIndex (x1.87) in CS3. CS1 keeps 5 of its 7 Bonferroni-significant slopes (lost: IntervalsDiminishedDesc_Per with |z| = 2.874, VoicePresence with |z| = 3.015, critical 3.172); CS3 keeps 4 of 5 (DescendingIntervallicStd, HighestNoteIndex, LargestSemitonesAsc, LargestSemitonesDesc). The median SE ratio to the model-based SE is x1.00 for the fixed-lambda composer bootstrap vs. x0.99 for the composer sandwich in CS1, and x1.17 vs. x1.16 in CS3; slope by slope, the bootstrap SE is 0.91--1.19 times the sandwich SE in CS1 and CS3 (HighestNoteIndex in CS1: bootstrap x1.90, sandwich x1.93).
- **Singer and character dependence.** Singers are crossed with composers. Clustering by singer (611/289/327 clusters, unknown singers as singletons) scales the median SE by x1.11 (CS1) and x1.18 (CS3), and the two-way composer + singer covariance (Cameron, Gelbach, and Miller, 2011) keeps 5/7 (CS1) and 2/5 (CS3) headline slopes. In CS3, where Sex is a singer attribute, singer clustering drops AbsoluteIntervallicTrimRatio with |z| = 2.882. Production clustering, nested in composer, keeps 7/7 (CS1) and 5/5 (CS3). Character clustering is not usable: 32/31/31 characters vs. 34/35/34 coefficients give cluster-summed scores of rank 32/31/31, a singular covariance (CS1 keeps 4/7 with z, 4/7 with t(31)). Character-level dependence belongs to grouped validation (E1) and within-character contrasts (E2/E3).
- **lambda sensitivity.** Every CS1 and CS3 headline slope keeps its sign over lambda_min, lambda_1se / 2, lambda_1se, and 2 lambda_1se; across the re-selected composer-bootstrap replicates, the minimum sign stability is 1.000 (CS1) and 1.000 (CS3). Composer-clustered Bonferroni significance over the same grid, from lambda_min to 2 lambda_1se, keeps 3/5/5/5 of the 7 CS1 headline slopes; each lambda defines a different estimand with a different variance. Composer-significant at all four: Ambitus, HighestNoteIndex, IntervalsMinorAll_Per (CS1); HighestNoteIndex (CS3). The bootstrap 5--95% range of the selected lambda_1se is 0.050--0.234 (paper scale; full data 0.068) in CS1 and 0.111--0.686 (full data 0.161) in CS3. With lambda re-selected, the bootstrap SD of the largest CS1 headline slope (HighestNoteIndex) is x3.50 its model-based SE, since its shrinkage tracks lambda.
- **Feature filter: claims are about correlated groups, not single descriptors.** Re-running the recipe on the composer-bootstrap replicates, the headline features kept in fewer than 90% of them (share kept; in parentheses, the raw partner with the largest |r| >= 0.7 on all arias, r, and its share kept) are: CS1 LargestSemitonesAsc 44% (LargestAbsoluteSemitonesAll, r = 0.91, 56%); CS3 LargestSemitonesAsc 60% (LargestAbsoluteSemitonesAll, r = 0.91, 40%). 6 of the 33 CS1 design features are retained in fewer than 90% of the replicates. A feature-level statement should name the |r| > 0.8 partners it stands for (E5_corr_pairs.csv).
- **Misspecification (minor comment 5).** Adding the squares and pairwise products of each case study's headline features (28/21/15 terms for 7/6/5 features in CS1/CS2/CS3) changes the 10-fold out-of-fold deviance by -0.0044 to +0.0010 (positive is worse) and the AUC by -0.0039 to +0.0004 (lower deviance in 4--8 of 10 folds); the full quadratic expansion changes the AUC by -0.053 to -0.038. Some expansion lowers the out-of-fold deviance (E5_quadratic_check.csv): the linear summary may miss curvature; the random-forest comparison under grouped validation is E1's.
- **What survives, and what to report.** Significant under every reliable covariance (model, aria, composer, production, singer, two-way, fixed-lambda bootstrap) with sign stability 1: CS1 Ambitus, DescendingIntervallicStd, HighestNoteIndex, IntervalsMinorAll_Per, LargestSemitonesAsc; CS3 LargestSemitonesAsc, LargestSemitonesDesc. Of these, kept by the re-run filter in fewer than 90% of the replicates: CS1 LargestSemitonesAsc 44% (LargestAbsoluteSemitonesAll, r = 0.91, 56%); CS3 LargestSemitonesAsc 60% (LargestAbsoluteSemitonesAll, r = 0.91, 40%). Recommendation: two-way composer + singer Bonferroni intervals as the headline (both crossed sources, enough clusters, and the singer is the unit of the CS3 target); composer-only intervals (the expected choice, compared with the fixed-lambda bootstrap above), the lambda grid, and the filter retention in S3. State the estimand: the lambda_1se ridge projection on the retained standardized features, a partial association conditional on lambda and on the filtered feature set.

