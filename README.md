# SopranoVoices

Repository reproducing the case studies from the paper:

> Llorens, A., García-Portugués, E., Vaquero, C., and Torrente, Á. (2026). Soprano voices in opera seria: A corpus-based inquiry into eighteenth-century vocal types. *arXiv:2608.05257*. [doi:10.48550/arXiv.2608.05257](https://doi.org/10.48550/arXiv.2608.05257).

## Data

The data source is `sopranovoices_2026_11_21.csv`: 1,933 soprano arias with 33 metadata columns (`AriaId`, `AriaName`, `AriaOpera`, `Character`, `Gender`, `Composer`, `Year`, `Singer`, `Sex`, and further contextual descriptors) and the 456 principal-soprano `musif` features (`PartSop_*`). `load_corpus()` (in `revision/helpers.R`) keeps the 1,899 arias of the seven dramas in scope (`AriaOpera` Adr, Ale, Art, Dem, Did, Las, and Sir), 1,615 of them with a known premiering singer; the 34 arias of other dramas are excluded. The dataset is deposited on Zenodo under [10.5281/zenodo.21757127](https://doi.org/10.5281/zenodo.21757127) (CC BY 4.0) and is cited as:

> Llorens, A., García-Portugués, E., Vaquero, C., and Torrente, Á. (2026). *Soprano voices in opera seria: dataset of musical features and metadata for 1,879 arias* [Data set]. Zenodo. <https://doi.org/10.5281/zenodo.21757127>

`case_studies.qmd` downloads the data from Zenodo the first time it is rendered, verifies its MD5 checksum, and reuses the local copy on every later run, so no manual download is needed.

**TODO (before release):** the Zenodo record above still holds the superseded version of the dataset, while the MD5 checksum in `case_studies.qmd` is that of the current 1,933-aria file, so a fresh clone fails the checksum after downloading. When the new version is deposited, bump `data_url`, `data_doi`, and `data_md5` in `case_studies.qmd` (and the `md5` default of `load_corpus()` in `revision/helpers.R`), and the DOI and citation above.

## Case studies

`case_studies.qmd` is rendered once per case study and sources the shared machinery in `revision/helpers.R`. Every number that the paper quotes is asserted against the exploratory revision analyses in `revision/results/` (tolerance 1e-6 on real values, exact on counts); the outcome of each check is exported to `results/case_studies/checks_case_study_<n>.csv`.

**Case study 1: character gender** (all 1,899 arias, y = character gender).

- The corpus vocal-ranges figure and the dataset-summary tables of the paper.
- The random 70/30 split model comparison of the first submission (ridge, lasso, random forest with 5,000 trees, majority class; bootstrap of accuracy differences with B = 1e5), kept as a continuity row.
- Grouped cross-validation, the validation headline: ridge and lasso under random, composer, character (leave-character-out), and drama (leave-one-drama-out) folds, 5 fold assignments, inner folds grouped like the outer ones, scored at lambda.min (headline) and lambda.1se by the fold-averaged AUC, accuracy, and balanced accuracy, with the null-model and prior-collapse counts; a random forest under character and composer folds (1,000 trees, reduced from 5,000 for cost); a character-level permutation test of the leave-character-out AUC (B = 500); a cluster bootstrap of accuracy differences between models (B = 2,000); and the mean out-of-fold P(masculine) per character.
- The final ridge on all arias at lambda.1se, with Bonferroni intervals from the composer-clustered sandwich (the paper's figure, `plots/plot_rl_1.png`) and from the model-based covariance of the first submission.

**Case study 2: character gender and singer's sex jointly** (the 1,615 arias with a known singer).

- The singer's sex within masculine roles and within feminine roles, and the power-matched reverse controls (the character's gender within female singers and within male singers), with singer-grouped folds, 5 fold assignments, ridge at lambda.min and lambda.1se.
- Singer-level permutation tests of the within-gender sex AUC (over the 5 fold assignments, and within folds for the first assignment), and the power bounds of the within-gender design.
- Pooled conditional models (Sex ~ Gender + features vs. Sex ~ Gender; Gender ~ Sex + features vs. Gender ~ Sex) compared by out-of-fold deviance.
- The marginal singer's-sex classifier under random and singer-grouped folds (one row).
- Reviewer 2's expected-accuracy arithmetic, and the Case study 1 out-of-fold gender accuracy within each Gender x Sex cell.
- Per-feature contrasts of character gender and singer's sex (additive, interaction, within text x character cells, within singers who sang both genders), with singer-clustered standard errors and Holm adjustment over 34 features.

**Case study 3: aligned arias** (the 1,418 known-singer arias whose character gender and singer's sex coincide; the former Case study 2, reported in S3 Appendix).

- The random 70/30 split model comparison and the final ridge on all aligned arias, as in Case study 1.

## Reproducing the case studies

From the repository root:

```sh
./case_studies.sh
```

Alternatively (e.g. on Windows, where the shell script is not available), execute the following block in R from the repository root:

```r
for (cs in 1:3) {
  message("Rendering for case study: ", cs)
  quarto::quarto_render(
    input = "case_studies.qmd",
    execute_params = list(case_study = cs),
    output_file = paste0("case_study_", cs, ".pdf")
  )
}
```

`case_studies.sh` is the reference render loop; if the case study list changes, update it there first and keep the R block above in sync. The render takes about 80 min on 3 cores (`mc_cores` in the `tuning` chunk; Apple silicon laptop, 2026-11-10): 37 min for Case study 1 (19 of them in the grouped random forest and 7 in the permutation test) and 41 min for Case study 2 (40 of them in the permutation tests). Either route writes:

| Output | Contents |
| --- | --- |
| `case_study_<n>.pdf` | Full report per case study |
| `plots/` | Vocal-ranges figure and the composer-clustered coefficient figure of Case study 1 (`plot_rl_1.png`) |
| `results/dataset_summary/` | Corpus-description tables of the paper |
| `results/case_studies/all_results_case_study_1.csv` | Random-split test metrics and bootstrap model comparisons |
| `results/case_studies/grouped_cv_*case_study_1.csv` | Grouped cross-validation: summary over repeats, per run, per fold, and random-forest folds |
| `results/case_studies/permutation_case_study_1.csv` | Character-level permutation test |
| `results/case_studies/cluster_bootstrap_case_study_1.csv` | Cluster bootstrap of accuracy differences |
| `results/case_studies/character_probs_case_study_1.csv` | Mean out-of-fold P(masculine) per character |
| `results/final_model/` | Final ridge on all arias: model-based (`ci_df_case_study_1.csv`) and composer-clustered (`ci_df_composer_case_study_1.csv`) intervals; in-sample metrics for reference only |
| `results/case_studies/within_gender*_case_study_2.csv` | Sex within gender and reverse controls (summary and per fold) |
| `results/case_studies/permutation_case_study_2.csv`, `power_case_study_2.csv` | Singer-level permutation tests and power bounds |
| `results/case_studies/pooled*_case_study_2.csv` | Pooled conditional models and their deviance gains |
| `results/case_studies/marginal_sex_case_study_2.csv` | Marginal singer's-sex classifier |
| `results/case_studies/e9_*_case_study_2.csv` | Expected-accuracy arithmetic and accuracy by Gender x Sex cell |
| `results/case_studies/feature_contrasts*_case_study_2.csv` | Per-feature contrasts: wide, long, and the compact table of the key features |
| `results/case_studies/headline_case_study_2.csv` | Headline numbers of Case study 2 |
| `results/case_studies/all_results_case_study_3.csv`, `results/final_model/*_case_study_3.csv` | Case study 3: random-split test metrics and final ridge intervals |
| `results/case_studies/checks_case_study_<n>.csv` | Checks against `revision/results/` |
| `results/y_hats/`, `preprocessed_datasets/` | Random-split test predictions and baked designs of Case study 1 |

## Numbers of the paper

`paper_numbers.R` collects every number that the paper, its S3 Appendix, and the reply letters quote, from the CSV outputs of the case studies (`results/`) and of the robustness analyses (`revision/results/`), without refitting anything. Run it from the repository root after rendering:

```sh
Rscript paper_numbers.R [paper_repo_dir]
```

| Output | Contents |
| --- | --- |
| `paper_numbers.tex` | One `\sv...` macro per number, which the LaTeX sources `\input` |
| `paper_numbers.csv` | The same numbers as a table: name, raw value, formatted string |
| `paper_tables/` | Bodies of the tables whose rows or emphasis depend on the results |

With a directory argument, the outputs are also copied there.

## Robustness analyses

`revision/` holds the robustness analyses of the S3 Appendix, run once during the revision (outputs and summaries in `revision/results/`, which `case_studies.qmd` reads but never writes): `E0_fidelity.R` (the shared helpers reproduce the first submission), `E1_grouped_cv.R` (every grouped fold scheme, including production, singer, and text folds), `E2_disentangle.R` (including the composer and random folds of the within-gender design and the exclusion of the Rome productions), `E3_contrasts.R`, `E4_confounders.R` (dramatic rank, affect, decade, and drama as covariates; slopes refitted at the slope penalty of the fit without covariates; models within rank tier), `E5_ridge_inference.R` (clustering by production, character, and singer, two-way clustering, lambda sensitivity, composer bootstrap, filter stability; the model-based intervals of the former Case studies 2 and 3, against which it checks its fits, are archived as `revision/results/old_cs{2,3}_ci_df.csv`), `E6_sex_sensitivity.R` (coding of the singer's sex), and `E7_missingness.R` (missing feature values and their treatment; missingness by the singer's sex within character gender). Each runs from the repository root, e.g. `Rscript revision/E1_grouped_cv.R`; `revision/helpers.R` is shared with `case_studies.qmd`.

### Requirements

R (>= 4.4; the reported run used R 4.5.2), [Quarto](https://quarto.org) (the reported run used 1.8), a LaTeX engine providing `xelatex`, and the R packages `knitr`, `dplyr`, `tidyr`, `recipes`, `rsample`, `yardstick`, `glmnet`, `ggplot2`, `caret`, `randomForest`, `tibble`, `sandwich`, and `quarto`; the tests also need `testthat`. Each report prints the `sessionInfo()` of its run.

## Tests

`revision/test_helpers.R` unit-tests the shared machinery of `revision/helpers.R`: the ridge standard errors against `glm()` and `sandwich::vcovCL()` in the unpenalized limit, the centring of the cluster-robust scores at a `glmnet` fit, the Bonferroni intervals, the AUC, and the grouped folds. It runs in seconds:

```sh
Rscript -e 'testthat::test_file("revision/test_helpers.R")'
```

## License

The code is released under the CC0 1.0 Universal license (`LICENSE`). The dataset keeps the CC BY 4.0 license of its Zenodo deposit.
