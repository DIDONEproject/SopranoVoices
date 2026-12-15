# E3: per-feature contrasts of character gender and singer sex

Known-singer arias (n = 1615, 327 singers); 34 features (the 33 retained by the Case study 1 recipe plus AverageDuration, forced in). Raw values standardized on the known-singer arias: estimates in SD units. Singer-clustered SEs (sandwich::vcovCL, HC1; t with G - 1 df) throughout; the within-singer contrast also with HC1 SEs, which ignore the dependence among a singer's arias, in the CSV (gender_within_singer). Holm across the 34 features, separately per contrast. Arias with NA dropped per feature (Spe_avg_abs_step_2.0: 1).

Within designs: dual-sex text x character cells (81 cells, 1060 arias, 181 cross-cast; affect varies in 0 cells, rank tier in 0); dual-sex texts alone (84 texts, 1082 arias, 184 cross-cast; 10 of these texts were set for both genders, so text fixed effects alone do not hold the character fixed); dual-gender singers (24 singers, 218 arias).

Key features (fixed: the ones the paper discusses), estimate in SD (Holm p):

| Feature | Gender (add.) | Sex (add.) | Gender x Sex | Sex in fem. roles | Sex in masc. roles | Sex within text x char. | Gender within singer |
|---|---|---|---|---|---|---|---|
| HighestNoteIndex | -0.25 (1.000) | -0.08 (1.000) | -0.07 (1.000) | -0.05 (1.000) | -0.12 (1.000) | -0.03 (1.000) | -0.25 (1.000) |
| Ambitus | +0.26 (0.543) | +0.00 (1.000) | +0.46 (0.825) | -0.19 (1.000) | +0.27 (1.000) | -0.05 (1.000) | +0.14 (1.000) |
| LargestSemitonesAsc | +0.23 (0.206) | +0.12 (1.000) | +0.37 (0.637) | -0.03 (1.000) | +0.34 (0.335) | +0.14 (1.000) | +0.20 (1.000) |
| DescendingIntervallicStd | +0.27 (0.464) | +0.14 (1.000) | -0.31 (1.000) | +0.27 (0.568) | -0.04 (1.000) | +0.14 (1.000) | -0.14 (1.000) |
| IntervalsMinorAll_Per | -0.26 (0.229) | +0.01 (1.000) | +0.14 (1.000) | -0.05 (1.000) | +0.09 (1.000) | +0.03 (1.000) | -0.14 (1.000) |
| IntervalsDiminishedDesc_Per | -0.27 (0.043) | +0.19 (0.853) | +0.16 (1.000) | +0.12 (1.000) | +0.28 (0.376) | +0.17 (1.000) | -0.12 (1.000) |
| IntervalsMajorAsc_Per | +0.12 (1.000) | -0.12 (1.000) | +0.02 (1.000) | -0.12 (1.000) | -0.11 (1.000) | -0.05 (1.000) | -0.06 (1.000) |
| AverageDuration | +0.35 (<0.001) | -0.19 (0.560) | +0.11 (1.000) | -0.23 (0.160) | -0.12 (1.000) | -0.19 (0.639) | +0.11 (1.000) |
| VoicePresence | +0.16 (1.000) | -0.00 (1.000) | +0.57 (0.636) | -0.23 (1.000) | +0.33 (0.541) | -0.09 (1.000) | +0.09 (1.000) |

Sex within gender, estimate in SD (Holm p): key features and every feature with Holm p < 0.05 in one of these columns. Fem. cells: dual-sex text x character cells of feminine roles (45 cells, 681 arias, 112 by men); masc. cells: of masculine roles (36 cells, 379 arias, 69 by women); without Rome: Gender x Sex model on the 1420 known-singer arias outside Rome (31 feminine-role arias by men).

| Feature | Sex in fem. roles | Sex in fem. cells | Sex in fem. roles, without Rome | Sex in masc. roles | Sex in masc. cells |
|---|---|---|---|---|---|
| HighestNoteIndex | -0.05 (1.000) | +0.00 (1.000) | +0.05 (1.000) | -0.12 (1.000) | -0.10 (1.000) |
| Ambitus | -0.19 (1.000) | -0.15 (1.000) | +0.26 (1.000) | +0.27 (1.000) | +0.15 (1.000) |
| LargestSemitonesAsc | -0.03 (1.000) | +0.03 (1.000) | -0.22 (1.000) | +0.34 (0.335) | +0.35 (1.000) |
| DescendingIntervallicStd | +0.27 (0.568) | +0.33 (0.090) | +0.29 (1.000) | -0.04 (1.000) | -0.22 (1.000) |
| IntervalsMinorAll_Per | -0.05 (1.000) | -0.02 (1.000) | +0.09 (1.000) | +0.09 (1.000) | +0.12 (1.000) |
| IntervalsDiminishedDesc_Per | +0.12 (1.000) | +0.16 (1.000) | +0.21 (1.000) | +0.28 (0.376) | +0.19 (1.000) |
| IntervalsMajorAsc_Per | -0.12 (1.000) | -0.11 (1.000) | -0.17 (1.000) | -0.11 (1.000) | +0.07 (1.000) |
| AverageDuration | -0.23 (0.160) | -0.20 (0.654) | -0.29 (1.000) | -0.12 (1.000) | -0.19 (1.000) |
| VoicePresence | -0.23 (1.000) | -0.16 (1.000) | +0.54 (<0.001) | +0.33 (0.541) | +0.06 (1.000) |
| IntervallicKurtosis | -0.14 (1.000) | -0.11 (1.000) | -0.36 (0.005) | +0.39 (0.120) | +0.23 (1.000) |
| LargestSemitonesAll | -0.10 (1.000) | -0.10 (1.000) | -0.49 (0.024) | +0.17 (1.000) | +0.35 (1.000) |
| SyllabicRatio | -0.38 (<0.001) | -0.33 (<0.001) | -0.27 (0.194) | +0.09 (1.000) | +0.12 (1.000) |

Key features, estimate in SD (unadjusted p):

| Feature | Gender (add.) | Sex (add.) | Sex within text x char. |
|---|---|---|---|
| HighestNoteIndex | -0.25 (0.059) | -0.08 (0.574) | -0.03 (0.808) |
| Ambitus | +0.26 (0.020) | +0.00 (0.989) | -0.05 (0.699) |
| LargestSemitonesAsc | +0.23 (0.007) | +0.12 (0.151) | +0.14 (0.108) |
| DescendingIntervallicStd | +0.27 (0.017) | +0.14 (0.210) | +0.14 (0.209) |
| IntervalsMinorAll_Per | -0.26 (0.008) | +0.01 (0.935) | +0.03 (0.775) |
| IntervalsDiminishedDesc_Per | -0.27 (0.001) | +0.19 (0.028) | +0.17 (0.049) |
| IntervalsMajorAsc_Per | +0.12 (0.172) | -0.12 (0.213) | -0.05 (0.659) |
| AverageDuration | +0.35 (<0.001) | -0.19 (0.017) | -0.19 (0.019) |
| VoicePresence | +0.16 (0.237) | -0.00 (0.999) | -0.09 (0.519) |

Features (of 34) with Holm p < 0.05 / unadjusted p < 0.05: gender_add 3/11; sex_add 0/4; gender_add_iid 7/14; sex_add_iid 0/5; gender_int 0/6; gender_int_male 6/11; sex_int 1/7; sex_int_masc 0/4; interaction 1/9; sex_within_text 0/4; sex_within_textchar 0/5; gender_within_singer 0/1; gender_within_singer_cl 0/0; sex_within_textchar_fem 1/6; sex_within_textchar_masc 0/1; sex_int_norome 3/12.

Conclusions:

* Character gender: the additive Gender effect has unadjusted p < 0.05 for 11 of 34 features (key features: |estimate| 0.12-0.35 SD; maximum over all features 0.35 SD); with singer-clustered SEs 3 survive Holm (IntervalsDiminishedDesc_Per -0.27, LargestSemitonesDesc -0.28, AverageDuration +0.35), with conventional OLS SEs 7. Conventional SEs ignore the dependence among a singer's arias (AverageDuration Sex p = 0.014 with them, 0.017 singer-clustered).
* Singer sex: the additive Sex effect has unadjusted p < 0.05 for 4 of 34 features (IntervalsDiminishedDesc_Per +0.19, Spe_avg_abs_step_2.0 +0.20, SyllabicRatio -0.19, AverageDuration -0.19; about 1.7 expected by chance); Holm-significant: none; the largest |Sex| effect over all features is 0.20 SD.
* AverageDuration: Gender +0.35 SD (Holm p <0.001), Sex -0.19 SD (unadjusted p 0.017, Holm p 0.560; within text x character -0.19, unadjusted p 0.019). Masculine roles have longer note values; its |Gender| ranks 1 of 34, so the Discussion's reading of its removal by the correlation filter as "no association" is wrong. VoicePresence: Gender +0.16 (Holm p 1.000), Sex -0.00.
* Interaction: Holm-significant for SyllabicRatio +0.47 (smallest p: SyllabicRatio, Sex effect within feminine roles -0.38 SD, within masculine roles +0.09); elsewhere the Gender x Sex model has little power (78 masculine-role arias by women and 119 feminine-role arias by men), so no interaction is not evidence of additivity.
* Within dual-sex text x character cells (text, character, and affect held fixed), pooled over both genders, Holm-significant Sex effects: none; unadjusted p < 0.05: IntervalsDiminishedDesc_Per +0.17, Spe_avg_abs_step_0.25 +0.20, Spe_avg_abs_step_2.0 +0.21, SyllabicRatio -0.17, AverageDuration -0.19. The pooled contrast averages the two genders. Within the cells of feminine roles, Holm-significant: SyllabicRatio -0.33; within the cells of masculine roles: none; within feminine roles without the Rome productions: IntervallicKurtosis -0.36, LargestSemitonesAll -0.49, VoicePresence +0.54. SyllabicRatio, Sex effect in the feminine cells -0.33 (SE 0.074, p <0.001, Holm p <0.001), in the masculine cells +0.12 (SE 0.142, p 0.412, Holm p 1.000), in feminine roles without Rome -0.27 (SE 0.098, p 0.006, Holm p 0.194), in all feminine roles -0.38 (SE 0.083, p <0.001, Holm p <0.001).
* Within dual-gender singers (singer held fixed; 218 arias), singer-clustered SEs, Holm-significant Gender effects: none. HighestNoteIndex -0.25, Holm p 1.000; with HC1 SEs, which ignore the dependence among a singer's arias, Holm p 0.897. The within-singer estimates share the sign of the additive Gender effect for 22 of 34 features (9 of the 10 with |Gender| >= 0.2 SD).
