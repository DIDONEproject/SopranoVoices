# E6: sensitivity to the coding of singer sex

Data checks: no singer's coded Sex varies across arias. The source data now record Marianna Lombardi as Female in her 2 arias (Feminine roles). 56 singers sing a single aria (25 female, 31 male; list in E6_single_aria_singers.csv). No SexSource column exists yet; the script holds a commented hook for it.

Scenarios: S0 as coded; S2 = S0 without the single-aria singers. The former S1 (Lombardi recoded Female) is void under the corrected coding.

| Cell (arias) | S0 | S2 |
|---|---|---|
| Feminine / Female | 658 | 642 |
| Feminine / Male | 119 | 115 |
| Masculine / Female | 78 | 69 |
| Masculine / Male | 760 | 733 |

Singer-sex classification: ridge, 10 outer folds grouped by singer (stratified by singer-level sex), inner folds grouped by singer, 3 repeats (seeds 1-3). AUC averaged over folds, then over repeats [range over repeats]; null = folds (of 30) whose selected lambda is the null model, which predicts a constant (AUC 0.5).

| Target | Scen. | n | AUC lambda.min | Bal. acc. lambda.min | Null lambda.min | AUC lambda.1se | Bal. acc. lambda.1se | Null lambda.1se |
|---|---|---|---|---|---|---|---|---|
| sex_in_masc | S0 | 838 (78 F / 760 M; 181 singers) | 0.598 [0.571, 0.623] | 0.500 | 0/30 | 0.500 | 0.500 | 30/30 |
| sex_in_masc | S2 | 802 (69 F / 733 M; 145 singers) | 0.567 [0.549, 0.588] | 0.500 | 1/30 | 0.500 | 0.500 | 30/30 |
| sex_in_fem | S0 | 777 (658 F / 119 M; 170 singers) | 0.563 [0.553, 0.572] | 0.500 | 0/30 | 0.500 | 0.500 | 30/30 |
| sex_in_fem | S2 | 757 (642 F / 115 M; 150 singers) | 0.534 [0.508, 0.553] | 0.500 | 0/30 | 0.500 | 0.500 | 30/30 |
| sex_all | S0 | 1615 (736 F / 879 M; 327 singers) | 0.633 [0.629, 0.638] | 0.586 | 0/30 | 0.630 | 0.536 | 0/30 |
| sex_all | S2 | 1559 (711 F / 848 M; 271 singers) | 0.631 [0.630, 0.634] | 0.583 | 0/30 | 0.628 | 0.542 | 0/30 |

Additive contrasts lm(z ~ Gender + Sex), singer-clustered SEs: Gender estimate (p) / Sex estimate (p), SD units, unadjusted p.

| Feature | S0 | S2 |
|---|---|---|
| HighestNoteIndex | -0.25 (0.059) / -0.08 (0.574) | -0.23 (0.106) / -0.10 (0.466) |
| Ambitus | +0.26 (0.020) / +0.00 (0.989) | +0.29 (0.014) / -0.01 (0.929) |
| LargestSemitonesAsc | +0.23 (0.007) / +0.12 (0.151) | +0.27 (0.002) / +0.10 (0.250) |
| DescendingIntervallicStd | +0.27 (0.017) / +0.14 (0.210) | +0.28 (0.017) / +0.14 (0.224) |
| IntervalsMinorAll_Per | -0.26 (0.008) / +0.01 (0.935) | -0.26 (0.010) / +0.00 (0.994) |
| IntervalsDiminishedDesc_Per | -0.27 (0.001) / +0.19 (0.028) | -0.27 (0.002) / +0.19 (0.033) |
| IntervalsMajorAsc_Per | +0.12 (0.172) / -0.12 (0.213) | +0.11 (0.226) / -0.11 (0.264) |
| AverageDuration | +0.35 (<0.001) / -0.19 (0.017) | +0.32 (<0.001) / -0.18 (0.030) |
| VoicePresence | +0.16 (0.237) / -0.00 (0.999) | +0.18 (0.221) / -0.01 (0.942) |

Conclusions:

* Dropping the 56 single-aria singers removes 56 arias, 9 and 4 of them cross-cast (masculine-role / female-singer cell 78 -> 69; feminine-role / male-singer cell 119 -> 115).
* Singer sex within masculine roles: fold-averaged AUC 0.567-0.598 at lambda.min across scenarios; lambda.1se is the null model in 30 of 30 folds. Within feminine roles: AUC 0.534-0.563 (lambda.1se null in 30 of 30). All known-singer arias: AUC 0.631-0.633 (lambda.1se null in 0 of 30).
* Contrasts: the largest |Sex| effect among the nine key features is +0.19 SD (IntervalsDiminishedDesc_Per, p 0.028) / +0.19 SD (IntervalsDiminishedDesc_Per, p 0.033) under S0 / S2 (features with unadjusted p < 0.05: 2 / 2). The Gender estimates move by at most 0.04 SD across scenarios.
* Against S0, the lambda.min AUCs move by at most 0.031 (sex_all 0.001, sex_in_fem 0.028, sex_in_masc 0.031); the range over repeats reaches 0.052. Balanced accuracy at the 0.5 threshold is 0.5 whenever the minority sex is never predicted (mean balanced accuracy exactly 0.5 in 6 of the 12 target x scenario x lambda rows), so the AUC is the informative metric. The analyses remain conditional on the name-based coding until the historians' SexSource validation replaces it.
