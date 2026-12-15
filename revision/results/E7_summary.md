# E7: missing feature values

Of the 73 study features, 3 have missing values (all arias, n = 1899; Case study 2, n = 1615).

| Feature | n NA | % NA | % CS1 | % CS2 | Recipe (CS1) | In final CS1 set |
|---|---|---|---|---|---|---|
| DynMean | 1854 | 97.63 | 97.63 | 97.71 | removed (> 5% missing) | no |
| DynMean_weighted | 1854 | 97.63 | 97.63 | 97.71 | removed (> 5% missing) | no |
| Spe_avg_abs_step_2.0 | 1 | 0.05 | 0.05 | 0.06 | kNN-imputed | yes |

Among all 456 PartSop_ columns of the in-scope data, 19 have missing values, 6 of them more than 5%:

| Family | Columns | Study features | NA per column | Arias with NA |
|---|---|---|---|---|
| windowed chunk descriptors (_win_) | 12 | 0 | 5--60 | 64 |
| dynamics (Dyn*) | 6 | 2 | 1854--1878 | 1878 |
| Spe_avg_abs_step_2.0 | 1 | 1 | 1 | 1 |

Test rule (tuning choice): a test of missingness by group is run only if every cell of its 2 x 2 table holds at least 5 arias. Features with fewer than 5 missing (or observed) arias fail it everywhere and are listed instead (notes: size of the soprano part, with its percentile in the corpus; PartSop_ NA: columns missing in that aria):

| Feature | Minority | Aria | Production | Character | Singer | Notes (pctile) | PartSop_ NA |
|---|---|---|---|---|---|---|---|
| Spe_avg_abs_step_2.0 | missing | 0346 (Did31M) | Gianfrancesco di Majo, 1769, Venice | Didone (Feminine) | Elisabeth Teyber | 133 (2.9) | 19 |

Missingness vs. the targets, features with identical missing sets joined (% missing (n observed); chi-square p; -- = not tested). Last column: observed arias in the cells FemFemale / FemMale / MascFemale / MascMale:

| Feature | n obs. | Fem. / Masc. roles | Female / Male singers | Observed by cell |
|---|---|---|---|---|
| DynMean = DynMean_weighted | 45 | 97.8 (20) / 97.5 (25); 0.786 | 98.9 (8) / 96.7 (29); 0.005 | 7 / 9 / 1 / 20 |

Missingness on the singer's sex within character gender (known-singer arias; 45 dual-sex text x character cells of feminine roles for fem_textchar, with cell fixed effects). Linear probability (difference in points, male minus female) and logistic (log-odds ratio) models, singer-clustered SEs (HC1), t with G - 1 df; -- = not tested (n_min rule); glm() warnings (separated cell effects) in the tested fits: 0.

| Feature | Design | n (men) | Singers | Observed women / men | % NA women / men | LPM pts (SE; p) | Logit (SE; p) |
|---|---|---|---|---|---|---|---|
| DynMean = DynMean_weighted | fem | 777 (119) | 170 | 7 / 9 | 98.9 / 92.4 | -6.5 (4.4; 0.143) | -2.03 (0.73; 0.006) |
| DynMean = DynMean_weighted | fem_norome | 674 (31) | 147 | 7 / 1 | 98.9 / 96.8 | -- (--; --) | -- (--; --) |
| DynMean = DynMean_weighted | fem_textchar | 681 (112) | 166 | 4 / 9 | 99.3 / 92.0 | -- (--; --) | -- (--; --) |
| DynMean = DynMean_weighted | masc | 838 (760) | 181 | 1 / 20 | 98.7 / 97.4 | -- (--; --) | -- (--; --) |
| DynMean = DynMean_weighted | masc_norome | 746 (668) | 168 | 1 / 13 | 98.7 / 98.1 | -- (--; --) | -- (--; --) |

The 5% filter in the recipes of case_studies.qmd (CS1 on all arias and on the training part of the seed-123 split, CS2 on all arias):

| Feature | Sample | n | % NA | Filter |
|---|---|---|---|---|
| DynMean | cs1_full | 1899 | 97.63 | removed |
| DynMean_weighted | cs1_full | 1899 | 97.63 | removed |
| Spe_avg_abs_step_2.0 | cs1_full | 1899 | 0.05 | kept |
| DynMean | cs1_train_seed123 | 1329 | 98.27 | removed |
| DynMean_weighted | cs1_train_seed123 | 1329 | 98.27 | removed |
| Spe_avg_abs_step_2.0 | cs1_train_seed123 | 1329 | 0.08 | kept |
| DynMean | cs2_full | 1615 | 97.71 | removed |
| DynMean_weighted | cs2_full | 1615 | 97.71 | removed |
| Spe_avg_abs_step_2.0 | cs2_full | 1615 | 0.06 | kept |

Conclusions:

* Missingness is confined to 3 of the 73 study features. Removed by the 5% filter: 2 (DynMean, 97.6% missing, observed in 45 arias; DynMean_weighted, 97.6% missing, observed in 45 arias); kNN-imputed: 1 (Spe_avg_abs_step_2.0, 1 value; 1 value in total). Each feature has the same fate in every recipe of the paper. No incomplete feature has a missing share in [2.5%, 10%] on either case study (DynMean 97.63% / 97.71%; DynMean_weighted 97.63% / 97.71%; Spe_avg_abs_step_2.0 0.05% / 0.06%; the sd of the share of a 70% training subsample at 5% is 0.33 points), so the subsample analysis is not run and E7_filter_flip.csv holds its header only.
* DynMean = DynMean_weighted: observed in 45 arias (20 feminine-role, 25 masculine-role; chi-square p 0.786; female / male singers 8 / 29, p 0.005). The 45 observed arias come from 26 productions, the largest Leonardo Vinci|Art|1730|Rome (7). Within feminine roles, 9 observed arias were premiered by men (8 of them in Rome) and 7 by women. Singer-clustered tests pass the n_min rule in 1 of the 5 designs (fem: LPM -6.5 points, p 0.143; logit -2.03, p 0.006). The 5% filter removes it in every recipe of the paper, so it enters no model and its missingness cannot reach the classifiers.
* Methods paragraph (draft): "Of the 73 features, 3 had missing values. The 5% filter removed 2 of them (DynMean, 97.6% missing, observed in 45 arias; DynMean_weighted, 97.6% missing, observed in 45 arias), and k-nearest-neighbor imputation (k = 5) filled the remaining 1 (Spe_avg_abs_step_2.0, 1 value)."
