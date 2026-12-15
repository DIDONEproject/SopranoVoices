
# Numbers of the paper. Collects every number that main_plosone.tex,
# S3_Appendix.tex, and the reply letters quote, from the CSV outputs of
# case_studies.qmd (results/) and of the revision analyses
# (revision/results/), and writes
#   paper_numbers.csv: name, raw value, and formatted string
#   paper_numbers.tex: one \sv<Name> macro per number
#   paper_tables/*.tex: the bodies of the tables whose rows or emphasis
#                       depend on the results
# It refits nothing. Run it from the repository root after rendering the
# case studies:
#   Rscript paper_numbers.R [paper_repo_dir]
# With a directory, the outputs are also copied there. The LaTeX sources
# \input{paper_numbers}; never edit the generated files by hand.

source("revision/helpers.R")
suppressPackageStartupMessages(library(tidyr))
args <- commandArgs(trailingOnly = TRUE)

# Readers of the CSV outputs
rq <- function(f) read.csv(file.path("results", f))
rr <- function(f) read.csv(file.path("revision/results", f))

# Numbers of each section of the paper, bound into one table at the end
nums <- list()

# Write the rows of a generated table body
dir.create("paper_tables", showWarnings = FALSE)
write_rows <- function(rows, name) {

  writeLines(rows, con = file.path("paper_tables", paste0(name, ".tex")))

}

## Corpus
{

df <- load_corpus()
known <- !is.na(df$Sex)
dramas <- c(ale = "Ale", did = "Did", dem = "Dem", art = "Art", adr = "Adr")
n_cell <- table(df$Gender, df$Sex)
singers_cell <- tapply(df$Singer[known],
                       paste(df$Gender, df$Sex)[known],
                       function(s) length(unique(s)))
nums$corpus <- rbind(
  num(name = c("n_arias", "n_composers", "n_anonymous", "n_singers",
               "n_characters", "n_known", "n_male", "n_female",
               "n_feminine", "n_masculine"),
      value = c(nrow(df), n_distinct(df$Composer[df$Composer !=
                                                   "Unknown Composer"]),
                sum(df$Composer == "Unknown Composer"),
                n_distinct(df$Singer[known]), n_distinct(df$Character),
                sum(known), sum(df$Sex == "Male", na.rm = TRUE),
                sum(df$Sex == "Female", na.rm = TRUE),
                sum(df$Gender == "Feminine"), sum(df$Gender == "Masculine")),
      digits = 0),
  num(name = paste0("n_arias_", names(dramas)),
      value = sapply(dramas, function(d) sum(df$AriaOpera == d)),
      digits = 0),
  num(name = "n_arias_imported",
      value = sum(!df$AriaOpera %in% dramas), digits = 0),
  num(name = c("n_masc_male", "n_masc_female", "n_fem_female", "n_fem_male",
               "n_masc_unknown", "n_fem_unknown"),
      value = c(n_cell["Masculine", "Male"], n_cell["Masculine", "Female"],
                n_cell["Feminine", "Female"], n_cell["Feminine", "Male"],
                sum(df$Gender == "Masculine" & !known),
                sum(df$Gender == "Feminine" & !known)),
      digits = 0),
  num(name = c("n_singers_masc_female", "n_singers_fem_male"),
      value = c(singers_cell["Masculine Female"],
                singers_cell["Feminine Male"]),
      digits = 0),
  num(name = c("n_characters_masc", "n_characters_fem"),
      value = c(n_distinct(df$Character[df$Gender == "Masculine"]),
                n_distinct(df$Character[df$Gender == "Feminine"])),
      digits = 0),
  num(name = c("n_features", "n_features_sop"),
      value = c(length(select_sop_features(df)),
                length(grep("^PartSop_", colnames(df)))),
      digits = 0)
)

# Table 1 agrees with the counts above
t1 <- rq("dataset_summary/table1_distribution.csv")
stopifnot(t1$Male.singers[t1$Gender == "Masculine"] ==
            n_cell["Masculine", "Male"],
          t1$Unknown.singers[t1$Gender == "Feminine"] ==
            sum(df$Gender == "Feminine" & !known))

# Table 2: female and male ratios, known-singer and total arias per
# character, by decreasing number of known-singer arias
t2 <- rq("dataset_summary/table2_characters.csv")
write_rows(rows = paste0("    ", t2$Character, " & ", t2$Gender, " & ",
                         num(name = "", value = t2$female_ratio, 2)$tex,
                         " & ", num(name = "", value = t2$male_ratio, 2)$tex,
                         " & ", t2$known, " & ", t2$total, " \\\\ \\hline"),
           name = "main_characters")

}

## Helpers of the main text
{

# Unique row of a CSV, selected by the values of some of its columns
row1 <- function(d, ...) {

  keys <- list(...)
  sel <- Reduce(f = "&", x = Map(function(k, v) d[[k]] == v, names(keys),
                                 keys))
  x <- d[!is.na(sel) & sel, , drop = FALSE]
  stopifnot(nrow(x) == 1)
  return(x)

}

# Value of a number already in nums
val <- function(name) {

  x <- bind_rows(nums)
  stopifnot(sum(x$name == name) == 1)
  return(x$value[x$name == name])

}

# Signed numbers, printed with "+" when positive
num_signed <- function(name, value, digits = 3) {

  x <- num(name = name, value = value, digits = digits)
  pos <- !is.na(x$value) & round(x$value, digits) > 0
  x$tex[pos] <- paste0("+", x$tex[pos])
  return(x)

}

# p-values printed with their relation, "<0.001" below 10^-digits and
# "=0.012" otherwise, for math mode
num_rel <- function(name, value, digits = 3) {

  x <- num(name = name, value = value, digits = digits)
  small <- !is.na(value) & value < 10^-digits
  x$tex <- ifelse(small, paste0("<", formatC(10^-digits, format = "f",
                                             digits = digits)),
                  paste0("=", x$tex))
  return(x)

}

}

## Settings
{

# Folds and fold assignments of the grouped CV of Case study 1
g <- rq("case_studies/grouped_cv_case_study_1.csv")
g_random <- row1(g, scheme = "random", model = "ridge", rule = "lambda_min")
g_drama <- row1(g, scheme = "drama", model = "ridge", rule = "lambda_min")
g_rf <- row1(g, scheme = "character", model = "rf", rule = "none")
stopifnot(g_drama$n_rep == g_rf$n_rep)

# Permutations, the same in both case studies
b_perm <- unique(rq("case_studies/permutation_case_study_1.csv")$B)
stopifnot(length(b_perm) == 1,
          rq("case_studies/permutation_case_study_2.csv")$B == b_perm)

# Settings without a CSV column, as set in the tuning chunk of
# case_studies.qmd: n_tree and n_tree_cv (trees of the random forest on the
# random split and under grouped CV), B (bootstrap of the random-split
# comparison), and B_boot (cluster bootstrap under grouped CV)
n_tree <- 5000
n_tree_cv <- 1000
b_split <- 100000
b_boot <- 2000

nums$set <- num(name = c("set_n_folds", "set_n_rep", "set_n_rep_single",
                         "set_n_folds_drama", "set_n_tree", "set_n_tree_cv",
                         "set_b_split", "set_b_boot", "set_b_perm"),
                value = c(g_random$n_folds / g_random$n_rep, g_random$n_rep,
                          g_drama$n_rep, g_drama$n_folds, n_tree, n_tree_cv,
                          b_split, b_boot, b_perm),
                digits = 0)

}

## Experimental setup and data preprocessing
{

# Random 70/30 split
fid <- rr("E0_fidelity.csv")
stopifnot(nrow(fid) == 1,
          nrow(rq("y_hats/y_true_1.csv")) == fid$n_test)

# Leave-character-out ridge at lambda_1se, and the majority class, which is
# the same under random, composer, and drama folds
g_char_1se <- row1(g, scheme = "character", model = "ridge",
                   rule = "lambda_1se")
stopifnot(round(g_drama$acc_mc, 3) == round(g_random$acc_mc, 3),
          round(row1(g, scheme = "composer", model = "ridge",
                     rule = "lambda_min")$acc_mc, 3) ==
            round(g_random$acc_mc, 3))

# Features retained by the recipe in the final model of Case study 1
ci1 <- rq("final_model/ci_df_composer_case_study_1.csv")
ci1 <- ci1[ci1$term != "(Intercept)", ]

# Missing values: one feature, missing in a single aria, is imputed
miss <- rr("E7_missing_features.csv")
removed <- grepl("^removed", miss$recipe)
dyn <- row1(miss, feature = "DynMean")
stopifnot(sum(!removed) == 1, miss$n_na[!removed] == 1)

nums$setup <- rbind(
  num(name = c("setup_n_train", "setup_n_test"),
      value = c(fid$n_train, fid$n_test), digits = 0),
  num(name = c("setup_acc_character_1se", "setup_auc_character_1se",
               "setup_acc_majority"),
      value = c(g_char_1se$acc, g_char_1se$auc, g_random$acc_mc),
      digits = 3),
  num(name = c("pre_n_retained", "pre_n_missing", "pre_n_missing_removed",
               "pre_n_observed_dyn"),
      value = c(nrow(ci1), nrow(miss), sum(removed), nrow(df) - dyn$n_na),
      digits = 0),
  num(name = "pre_pct_missing_dyn", value = dyn$pct_na, digits = 1)
)

}

## Logistic regression
{

# Composer clusters: the identified composers and each anonymous aria
cl <- row1(rr("E5_cluster_info.csv"), case_study = 1,
           clustering = "composer")
stopifnot(cl$G == val("n_composers") + val("n_anonymous"))

# lambda_1se of the final model of Case study 1, on the scale of the paper
# (glmnet's ridge penalty parameter is 2 lambda)
ci_long <- rr("E5_ci_long.csv")
lam <- unique(ci_long$lambda[ci_long$case_study == 1 &
                               ci_long$method == "model" &
                               ci_long$lambda_rule == "lambda_1se"])
stopifnot(length(lam) == 1)

nums$lr <- rbind(
  num(name = "lr_n_clusters", value = cl$G, digits = 0),
  num(name = "lr_lambda_1se", value = lam / 2, digits = 3)
)

}

## Model comparison and selection
{

# Table 3, random 70/30 split: RL, LL, RF, and MC (whose AUC is 0.5 by
# definition and printed literally)
ar <- rq("case_studies/all_results_case_study_1.csv")
ar$id <- sub("^.*\\((.*)\\)$", "\\1", ar$Model)
stopifnot(identical(ar$id, c("RL", "LL", "RF", "MC")))
mods <- tolower(ar$id)

# Table 3, grouped CV at lambda_min: scheme and model of each row
rows <- data.frame(scheme = c("random", "composer", "drama", "character",
                              "character", "character"),
                   model = c("ridge", "ridge", "ridge", "ridge", "lasso",
                             "rf"),
                   id = c("random_rl", "composer_rl", "drama_rl",
                          "character_rl", "character_ll", "character_rf"))
gr <- do.call(what = rbind,
              args = lapply(seq_len(nrow(rows)), function(i) {

  row1(g, scheme = rows$scheme[i], model = rows$model[i],
       rule = switch((rows$model[i] == "rf") + 1, "lambda_min", "none"))

}))

# AUC of RL under the grouped schemes of the main text and of S3 Appendix,
# against random folds
e1 <- rr("E1_metrics.csv")
e1 <- e1[e1$target == "Gender" & e1$model == "ridge" &
           e1$rule == "lambda_min", ]
auc_e1 <- setNames(e1$auc, e1$scheme)
stopifnot(abs(auc_e1["random"] - g_random$auc) < 1e-12)

# Accuracy differences RF minus RL: random split (RL row of the CSV) and
# cluster bootstrap under composer and character folds, in points
cb <- rq("case_studies/cluster_bootstrap_case_study_1.csv")
cb_com <- row1(cb, scheme = "composer", comparison = "rf - ridge_min")
cb_char <- row1(cb, scheme = "character", comparison = "rf - ridge_min")

# Squares and pairwise products of the headline features change the
# out-of-fold AUC by less than 0.001, as the text states
quad <- rr("E5_quadratic_check.csv")
stopifnot(all(abs(quad$auc_gain[quad$case_study == 1 &
                                  quad$design == "quad_headline"]) <
                0.001))

nums$mc <- rbind(
  num(name = c(paste0("mc_auc_split_", mods[1:3]),
               paste0("mc_acc_split_", mods), paste0("mc_f1_split_", mods)),
      value = c(ar$AUC[1:3], ar$Accuracy, ar$Macro_F1), digits = 3),
  num(name = c(paste0("mc_auc_", rows$id), paste0("mc_acc_", rows$id),
               paste0("mc_f1_", rows$id), "mc_acc_character_mc"),
      value = c(gr$auc, gr$acc, gr$macro_f1,
                row1(g, scheme = "character", model = "ridge",
                     rule = "lambda_min")$acc_mc),
      digits = 3),
  num_rel(name = c("mc_p_rl_mc", "mc_p_ll_mc", "mc_p_rf_mc"),
          value = ar$pval_better_MC[1:3], digits = 4),
  num(name = c("mc_auc_max_shift", "mc_auc_drop_drama", "mc_auc_drop_text",
               "mc_auc_sd_max"),
      value = c(max(abs(auc_e1[c("composer", "production", "singer",
                                 "character")] - auc_e1["random"])),
                auc_e1["random"] - auc_e1[c("drama", "text")],
                max(gr$auc_sd, na.rm = TRUE)),
      digits = 3),
  num_signed(name = c("mc_rf_rl_split", "mc_rf_rl_composer",
                      "mc_rf_rl_character"),
             value = c(100 * (ar$Accuracy[3] - ar$Accuracy[1]),
                       cb_com$diff_pts, cb_char$diff_pts),
             digits = 1),
  num(name = c("mc_rf_rl_split_lo", "mc_rf_rl_split_up",
               "mc_rf_rl_composer_lo", "mc_rf_rl_composer_up",
               "mc_rf_rl_character_lo", "mc_rf_rl_character_up"),
      value = c(100 * c(ar$ci_diff_lo_RF[1], ar$ci_diff_up_RF[1]),
                cb_com$ci_low_pts, cb_com$ci_up_pts, cb_char$ci_low_pts,
                cb_char$ci_up_pts),
      digits = 1),
  num(name = "mc_p_rf_rl", value = ar$pval_better_RF[1], digits = 3)
)

}

## Case study 1
{

# Leave-character-out ridge, aria-text folds, and the character-level
# permutation p-values, within the outer folds and across all characters
g_char <- row1(g, scheme = "character", model = "ridge", rule = "lambda_min")
perm1 <- rr("E1_permutation_summary.csv")

# Composer bootstrap: replicates, sign flips of IntervalsMajorAsc_Per, and
# features retained in fewer than 90% of the replicates
boot <- rr("E5_bootstrap_info.csv")
draws <- rr("E5_bootstrap_draws.csv")
major <- draws$estimate[draws$case_study == 1 &
                          draws$lambda == "reselected" &
                          draws$term == "PartSop_IntervalsMajorAsc_Per"]
kept <- rr("E5_feature_retention.csv")
kept <- kept[kept$case_study == 1, ]
stopifnot(sum(kept$kept_full) == nrow(ci1))

# Correlated pairs on all arias
corr <- rr("E5_corr_pairs.csv")
corr <- corr[corr$case_study == 1, ]

# Percent change in the odds per standard deviation of a feature, with its
# composer-clustered Bonferroni interval; decreases printed as positive
pct <- function(feature, dec = FALSE) {

  x <- row1(ci1, term = paste0("PartSop_", feature))
  v <- c(x$pct_change, x$pct_low, x$pct_up)
  return(switch(dec + 1, v, -v[c(1, 3, 2)]))

}
feats <- c(dec_highest = "HighestNoteIndex", ambitus = "Ambitus",
           dec_minor = "IntervalsMinorAll_Per",
           dec_dim = "IntervalsDiminishedDesc_Per",
           desc_std = "DescendingIntervallicStd",
           largest_asc = "LargestSemitonesAsc",
           major_asc = "IntervalsMajorAsc_Per", voice = "VoicePresence")
pcts <- unlist(lapply(names(feats), function(f) {

  pct(feature = feats[[f]], dec = startsWith(f, "dec_"))

}))

# Ambitus and DescendingIntervallicStd of Porpora's "Vivi superbo e regna"
# and Graun's "Se mai turbo il tuo riposo"
porpora <- row1(df, AriaId = 2180)
graun <- row1(df, AriaId = 1160)
stopifnot(porpora$Composer == "Nicola Porpora", porpora$Character == "Enea",
          graun$Composer == "Carl Heinrich Graun",
          graun$Character == "Cleofide")

# Structured covariates (E4): covariate-adjusted feature scores, affect
# alone, and the shrinkage of the interval-type slopes under the rank or the
# affect at matched penalty
gain <- rr("E4_gain.csv")
gain_min <- function(scheme, set) {

  row1(gain, scheme = scheme, set = set, rule = "lambda_min")

}
matched <- rr("E4_slopes_matched.csv")
shrink <- abs(matched$pct_vs_rows[matched$fit %in% c("rank", "passion") &
                                    matched$term %in%
                                    c("IntervalsMinorAll_Per",
                                      "IntervalsDiminishedDesc_Per")])
stopifnot(length(shrink) == 4, unique(matched$n) ==
            val("n_arias") - val("n_arias_imported"))

# Gender within the rank tiers (E4), with 5 character folds per repeat
tiers <- rr("E4_tiers.csv")
primo <- row1(tiers, tier = "primo", rule = "lambda_min")
secondo <- row1(tiers, tier = "secondo", rule = "lambda_min")
secondo_1se <- row1(tiers, tier = "secondo", rule = "lambda_1se")
stopifnot(all(tiers$n_char == primo$n_char),
          secondo_1se$n_null_1se == secondo_1se$n_folds)

nums$cs1 <- rbind(
  num(name = c("cs1_bal_acc_character", "cs1_p_perm", "cs1_p_perm_free",
               "cs1_auc_text"),
      value = c(g_char$bal_acc,
                row1(perm1, variant = "within_fold",
                     statistic = "auc_min")$p_value,
                row1(perm1, variant = "free", statistic = "auc_min")$p_value,
                auc_e1["text"]),
      digits = 3),
  num(name = c("cs1_n_boot", "cs1_n_flip_major_asc", "cs1_n_kept_below"),
      value = c(sum(boot$case_study == 1), sum(major < 0),
                sum(kept$kept_full & kept$share_kept < 0.9)),
      digits = 0),
  num(name = paste0("cs1_pct_", rep(names(feats), each = 3),
                    c("", "_lo", "_up")),
      value = pcts, digits = 2),
  num(name = c("cs1_r_largest", "cs1_r_avg_duration"),
      value = c(row1(corr, a = "PartSop_LargestAbsoluteSemitonesAll",
                     b = "PartSop_LargestSemitonesAsc")$r_full,
                row1(corr, a = "PartSop_AverageDuration",
                     b = "PartSop_Spe_avg_abs_step_0.25")$r_full),
      digits = 2),
  num(name = "cs1_pct_kept_largest_abs",
      value = 100 * row1(kept, feature =
                           "PartSop_LargestAbsoluteSemitonesAll")$share_kept,
      digits = 0),
  num(name = c("cs1_ambitus_porpora", "cs1_ambitus_graun"),
      value = c(porpora$PartSop_Ambitus, graun$PartSop_Ambitus),
      digits = 0),
  num(name = c("cs1_desc_std_porpora", "cs1_desc_std_graun"),
      value = c(porpora$PartSop_DescendingIntervallicStd,
                graun$PartSop_DescendingIntervallicStd),
      digits = 2),
  num(name = c("cs1_n_cov_arias", "cs1_n_rep_cov", "cs1_pct_shrink_min",
               "cs1_pct_shrink_max", "cs1_n_folds_tier", "cs1_n_null_tier",
               "cs1_n_char_tier"),
      value = c(unique(matched$n), unique(gain$n_rep), min(shrink),
                max(shrink), primo$n_folds / primo$n_rep,
                secondo_1se$n_null_1se, primo$n_char),
      digits = 0),
  num(name = c("cs1_auc_cov_composer_feat", "cs1_auc_cov_composer_adj",
               "cs1_auc_cov_character_feat", "cs1_auc_cov_character_adj",
               "cs1_auc_cov_character_drama", "cs1_auc_affect_only",
               "cs1_auc_cov_composer_affect", "cs1_auc_tier_primo",
               "cs1_auc_tier_secondo"),
      value = c(gain_min(scheme = "composer", set = "all")$auc_feat,
                gain_min(scheme = "composer", set = "all")$auc_feat_adj,
                gain_min(scheme = "character", set = "all")$auc_feat,
                gain_min(scheme = "character", set = "all")$auc_feat_adj,
                gain_min(scheme = "character", set = "drama")$auc_feat_adj,
                gain_min(scheme = "composer", set = "passion")$auc_cov,
                gain_min(scheme = "composer", set = "passion")$auc_feat_adj,
                primo$auc, secondo$auc),
      digits = 3)
)

}

## Case study 2
{

# Table 4: singer-grouped AUCs, random-fold AUCs, permutation p-values, and
# power bounds of the sex within each gender and the gender within each sex
wg <- rq("case_studies/within_gender_case_study_2.csv")
e2 <- rr("E2_summary.csv")
perm2 <- rq("case_studies/permutation_case_study_2.csv")
pw <- rq("case_studies/power_case_study_2.csv")
subsets <- c(sex_masc = "Sex in masculine roles",
             sex_fem = "Sex in feminine roles",
             gender_female = "Gender in female singers",
             gender_male = "Gender in male singers")
wgs <- do.call(what = rbind,
               args = lapply(subsets, function(s) {

  row1(wg, subset = s, rule = "lambda.min")

}))
rand <- sapply(subsets, function(s) {

  row1(e2, subset = s, scheme = "random", rule = "lambda.min")$auc

})
perm_d5 <- lapply(subsets[1:2], function(s) {

  row1(perm2, test = "(d') 5 assignments", subset = s,
       statistic = "lambda.min, mean of 5 assignments")

})
bound <- sapply(subsets[1:2], function(s) {

  row1(pw, subset = s, rule = "lambda.min")$auc_upper95_perm5

})

# The cross-cast arias and singers of Table 4 are those of Table 1
stopifnot(wgs$n_minority == rep(c(val("n_masc_female"), val("n_fem_male")),
                                times = 2),
          wgs$n_singers_minority ==
            rep(c(val("n_singers_masc_female"), val("n_singers_fem_male")),
                times = 2))

# lambda_1se selects the null model in every fold of the four classifiers
wg_1se <- wg[wg$rule == "lambda.1se", ]
stopifnot(wg_1se$n_null_1se == wg_1se$n_folds)

# Sex in masculine roles: AUC per fold assignment, without the Rome
# productions, and with composer folds
wgf <- rq("case_studies/within_gender_folds_case_study_2.csv")
wgf <- wgf[wgf$subset == subsets[["sex_masc"]] & wgf$scheme == "singer" &
             wgf$rule == "p_min", ]
auc_seed <- tapply(wgf$auc, wgf$seed, mean)
stopifnot(abs(mean(auc_seed) - wgs["sex_masc", "auc"]) < 1e-9)
norome_masc <- row1(e2, analysis = "e", subset = subsets[["sex_masc"]],
                    rule = "lambda.min")
norome_fem <- row1(e2, analysis = "e", subset = subsets[["sex_fem"]],
                   rule = "lambda.min")

# Pooled models: deviance gain of the features per aria
pg <- rq("case_studies/pooled_gain_case_study_2.csv")
pg_sex <- row1(pg, model = "Sex ~ Gender")
pg_gender <- row1(pg, model = "Gender ~ Sex")

# Per-feature contrasts: estimate and Holm p of a feature and contrast
long <- rq("case_studies/feature_contrasts_long_case_study_2.csv")
ct <- function(feature, contrast) {

  row1(long, feature = feature, contrast = contrast)

}
n_contrast <- unique(long$n_holm_family)
stopifnot(length(n_contrast) == 1, n_contrast == nrow(ci1) + 1)

# Dual-sex combinations of aria text and character, and dual-gender singers
known <- df[!is.na(df$Sex), ]
cell <- paste(known$text_id, known$Character)
dual <- tapply(known$Sex, cell, function(s) length(unique(s)) == 2)
n_dual_arias <- sum(cell %in% names(dual)[dual])
stopifnot(ct(feature = "HighestNoteIndex",
             contrast = "sex_within_textchar")$n == n_dual_arias)
dual_singer <- ct(feature = "HighestNoteIndex",
                  contrast = "gender_within_singer_cl")

# Table 5 body: features of Fig 2 and of the text, in the paper's order
t5_feats <- c("HighestNoteIndex", "DescendingIntervallicStd",
              "IntervalsMinorAll_Per", "LargestSemitonesAsc",
              "IntervalsMajorAsc_Per", "IntervalsDiminishedDesc_Per",
              "Ambitus", "LargestSemitonesDesc", "AverageDuration",
              "VoicePresence")
t5_cols <- c("gender_add", "sex_add", "sex_within_textchar",
             "gender_within_singer_cl")
t5_cell <- function(feature, contrast) {

  x <- ct(feature, contrast)
  p <- switch((x$p_holm < 0.001) + 1, num(name = "", value = x$p_holm)$tex,
              "$<$0.001")
  paste0("$", num_signed(name = "", value = x$estimate, digits = 2)$tex,
         "$ (", p, ")")

}
write_rows(rows = sapply(t5_feats, function(f) {

  paste0("    \\texttt{", gsub("_", "\\_", f, fixed = TRUE), "} & ",
         paste(sapply(t5_cols, function(cc) {

           t5_cell(feature = f, contrast = cc)

         }), collapse = " & "),
         " \\\\ \\hline")

}),
name = "main_contrasts")

# Unadjusted p < 0.05 and largest estimates of the additive contrasts, over
# all features; sign agreement of the within-singer and additive gender
# contrasts, overall and where the latter reaches 0.2 standard deviations
add_g <- long[long$contrast == "gender_add", ]
add_s <- long[long$contrast == "sex_add", ]
w_g <- long[long$contrast == "gender_within_singer_cl", ]
stopifnot(identical(add_g$feature, w_g$feature))
agree <- sign(add_g$estimate) == sign(w_g$estimate)
large <- abs(add_g$estimate) >= 0.2

# Sex in masculine roles: range of the three largest contrasts
masc <- long$estimate[long$contrast == "sex_int_masc"]
masc_top <- sort(abs(masc), decreasing = TRUE)[1:3]

# Marginal sex, and the expected-accuracy arithmetic (E9)
marg <- rq("case_studies/marginal_sex_case_study_2.csv")
e9 <- rq("case_studies/e9_arithmetic_case_study_2.csv")
q9 <- function(quantity) row1(e9, quantity = quantity)$value
stopifnot(abs(q9(quantity = "CS1 held-out accuracy (gender)") -
                ar$Accuracy[1]) < 1e-12)
e9c <- rq("case_studies/e9_cells_case_study_2.csv")
c9 <- function(cell) row1(e9c, rule = "lambda.min", cell = cell)

nums$cs2 <- rbind(
  num(name = paste0("cs2_n_", names(subsets)), value = wgs$n, digits = 0),
  num(name = c(paste0("cs2_auc_", names(subsets)),
               paste0("cs2_auc_random_", names(subsets)),
               "cs2_p_perm_masc", "cs2_p_perm_fem", "cs2_bound_masc",
               "cs2_bound_fem", "cs2_q95_masc", "cs2_q95_fem",
               "cs2_p_bonf_masc", "cs2_auc_sex_masc_min",
               "cs2_auc_sex_masc_max", "cs2_auc_sex_masc_norome",
               "cs2_auc_sex_masc_composer"),
      value = c(wgs$auc, rand, perm_d5$sex_masc$p_value,
                perm_d5$sex_fem$p_value, bound, perm_d5$sex_masc$null_q95,
                perm_d5$sex_fem$null_q95,
                min(1, 2 * perm_d5$sex_masc$p_value), min(auc_seed),
                max(auc_seed), norome_masc$auc,
                row1(e2, analysis = "a", subset = subsets[["sex_masc"]],
                     scheme = "composer", rule = "lambda.min")$auc),
      digits = 3),
  num(name = c("cs2_p_perm_fem_2d", "cs2_bound_masc_2d", "cs2_bound_fem_2d"),
      value = c(perm_d5$sex_fem$p_value, bound), digits = 2),
  num(name = c("cs2_n_aligned", "cs2_n_cross", "cs2_n_null_control",
               "cs2_pct_minority_min", "cs2_pct_minority_max"),
      value = c(val("n_masc_male") + val("n_fem_female"),
                val("n_masc_female") + val("n_fem_male"),
                sum(wg_1se$n_null_1se[wg_1se$analysis == "b"]),
                range(100 * wgs$n_minority / wgs$n)),
      digits = 0),
  num(name = "cs2_pct_aligned",
      value = 100 * (val("n_masc_male") + val("n_fem_female")) /
        val("n_known"),
      digits = 1),
  num_signed(name = "cs2_dev_change_sex", value = -pg_sex$gain_min,
             digits = 4),
  num(name = "cs2_dev_change_sex_se", value = pg_sex$gain_min_se,
      digits = 4),
  num(name = c("cs2_dev_gain_gender", "cs2_dev_gain_gender_se"),
      value = c(pg_gender$gain_min, pg_gender$gain_min_se), digits = 3),
  num(name = c("cs2_n_contrast_features", "cs2_n_text_cells",
               "cs2_n_text_arias", "cs2_n_dual_singers", "cs2_n_dual_arias",
               "cs2_n_raw_gender", "cs2_n_raw_sex", "cs2_n_sign_agree",
               "cs2_n_sign_agree_large", "cs2_n_large",
               "cs2_n_norome_fem_male", "cs2_n_norome_men"),
      value = c(n_contrast, sum(dual), n_dual_arias, dual_singer$n_singers,
                dual_singer$n, sum(add_g$p < 0.05), sum(add_s$p < 0.05),
                sum(agree), sum(agree & large), sum(large),
                norome_fem$n_minority, norome_fem$n_singers_minority),
      digits = 0),
  num(name = c("cs2_max_gender", "cs2_max_sex"),
      value = c(max(abs(add_g$estimate)), max(abs(add_s$estimate))),
      digits = 2),
  num(name = c("cs2_n_expected_sex_raw", "cs2_sex_masc_top_min",
               "cs2_sex_masc_top_max"),
      value = c(0.05 * n_contrast, range(masc_top)), digits = 1),
  num_signed(name = c("cs2_gender_avg_duration", "cs2_gender_largest_desc",
                      "cs2_gender_dim_desc", "cs2_gender_highest",
                      "cs2_sex_highest", "cs2_sex_text_highest",
                      "cs2_sex_fem_syllabic", "cs2_sex_fem_text_syllabic",
                      "cs2_sex_fem_norome_syllabic",
                      "cs2_sex_masc_syllabic"),
             value = mapply(function(f, cc) {

               ct(feature = f, contrast = cc)$estimate

             }, c("AverageDuration", "LargestSemitonesDesc",
                  "IntervalsDiminishedDesc_Per", "HighestNoteIndex",
                  "HighestNoteIndex", "HighestNoteIndex", "SyllabicRatio",
                  "SyllabicRatio", "SyllabicRatio", "SyllabicRatio"),
             c("gender_add", "gender_add", "gender_add", "gender_add",
               "sex_add", "sex_within_textchar", "sex_int",
               "sex_within_textchar_fem", "sex_int_norome",
               "sex_int_masc")),
             digits = 2),
  num(name = c("cs2_auc_sex_pooled", "cs2_acc_majority", "cs2_coincidence",
               "cs2_one_minus_acc", "cs2_one_minus_coincidence",
               "cs2_acc_expected", "cs2_acc_observed", "cs2_acc_observed_se",
               "cs2_acc_sex_needed"),
      value = c(row1(marg, scheme = "singer", rule = "lambda_min")$auc,
                row1(marg, scheme = "random", rule = "lambda_min")$acc_mc,
                q9(quantity = "Coincidence rate"), 1 - ar$Accuracy[1],
                1 - q9(quantity = "Coincidence rate"),
                q9(quantity = "Expected sex accuracy, gender-only signal"),
                q9(quantity = "Observed held-out accuracy (sex)"),
                q9(quantity = "Binomial SE of the sex accuracy"),
                q9(quantity = paste("Sex accuracy a sex-only signal needs",
                                    "to give CS1 accuracy"))),
      digits = 3),
  num(name = c("cs2_acc_fem_male", "cs2_acc_fem_female",
               "cs2_acc_masc_female", "cs2_acc_masc_male", "cs2_se_fem_male",
               "cs2_se_masc_female"),
      value = c(c9(cell = "Feminine / Male")$acc,
                c9(cell = "Feminine / Female")$acc,
                c9(cell = "Masculine / Female")$acc,
                c9(cell = "Masculine / Male")$acc,
                c9(cell = "Feminine / Male")$se,
                c9(cell = "Masculine / Female")$se),
      digits = 3)
)

}

## Discussion
{

# Singers with a single aria, and the largest shift of the within-gender sex
# AUCs when they are removed (S2) from the coded data (S0)
e6 <- rr("E6_cv_summary.csv")
e6 <- e6[e6$rule == "p_min" &
           e6$target %in% c("sex_in_masc", "sex_in_fem"), ]
s0 <- e6[e6$scenario == "S0", ]
s2 <- e6[e6$scenario == "S2", ]
stopifnot(identical(s0$target, s2$target))

# The character clusters of S3 Appendix are the characters
stopifnot(row1(rr("E5_cluster_info.csv"), case_study = 1,
               clustering = "character")$G == val("n_characters"))

nums$disc <- rbind(
  num(name = c("disc_n_single_singers", "disc_n_rome_fem_male"),
      value = c(nrow(rr("E6_single_aria_singers.csv")),
                val("n_fem_male") - norome_fem$n_minority),
      digits = 0),
  num(name = c("disc_auc_shift_single", "disc_auc_norome_fem",
               "disc_p_sex_avg_duration"),
      value = c(max(abs(s2$auc_mean - s0$auc_mean)), norome_fem$auc,
                ct(feature = "AverageDuration", contrast = "sex_add")$p),
      digits = 3),
  num_signed(name = c("disc_sex_avg_duration", "disc_sex_text_avg_duration"),
             value = c(ct(feature = "AverageDuration",
                          contrast = "sex_add")$estimate,
                       ct(feature = "AverageDuration",
                          contrast = "sex_within_textchar")$estimate),
             digits = 2)
)

}

## Reply letters
{

# Numbers that only the reply letters quote; the letters reuse the macros
# above for the numbers that the main text also quotes

# Arias of the deposited dataset, those of the study and those outside its
# scope
n_deposit <- nrow(read.csv(file = formals(load_corpus)$file))

# Features of the submitted version, which the corrected extraction reduces
# to n_features
n_features_submitted <- 86

# Median lambda_1se of the leave-character-out and random-fold ridge, on the
# glmnet scale
f1 <- rr("E1_folds.csv")
lse_med <- function(scheme) {

  return(median(f1$lambda_1se[f1$target == "Gender" & f1$scheme == scheme &
                                f1$model == "ridge"]))

}

# Characters whose held-out prediction at lambda_min moves against their
# gender, relative to the training share
chp <- rr("E1_character_probs.csv")
against <- ifelse(chp$gender == "Masculine", chp$shift_min < 0,
                  chp$shift_min > 0)

# Former Case study 2, on the aligned arias: ridge and majority class
cs3 <- rq("case_studies/all_results_case_study_3.csv")
stopifnot(identical(cs3$Model[c(1, 4)],
                    c("Ridge Logistic (RL)", "Majority Class (MC)")))

# Significant slopes, among the seven significant without covariates on the
# same arias, under each covariate set at the matched slope penalty: the
# rank, the decade, and the drama keep as many, and so do the affect and all
# four covariates
sc <- rr("E4_slope_counts.csv")
sc <- sc[sc$penalty == "matched", ]
n_sig <- setNames(sc$n_sig7, sc$fit)
stopifnot(n_sig["rank"] == n_sig["decade"], n_sig["rank"] == n_sig["drama"],
          n_sig["passion"] == n_sig["all"])

# Shrinkage of the interval-type slopes under the affect alone
shrink_affect <- abs(matched$pct_vs_rows[matched$fit == "passion" &
                                           matched$term %in%
                                           c("IntervalsMinorAll_Per",
                                             "IntervalsDiminishedDesc_Per")])
stopifnot(length(shrink_affect) == 2)

# Median SE ratios to the model-based SEs of the gender fit
c5 <- rr("E5_counts.csv")
ratio5 <- function(method) {

  return(row1(c5, case_study = 1, method = method,
              lambda_rule = "lambda_1se")$se_ratio_median)

}

# Coefficients of the gender fit, against its character clusters
cl_char <- row1(rr("E5_cluster_info.csv"), case_study = 1,
                clustering = "character")
stopifnot(cl_char$G == val("n_characters"))

# Coding of the singer's sex: singers with a single aria, and the additive
# contrasts of the nine key features with (S0) and without (S2) them, whose
# largest sex contrast is the same under both
single <- rr("E6_single_aria_singers.csv")
con6 <- rr("E6_contrasts.csv")
con6_est <- function(scenario, term) {

  x <- con6[con6$scenario == scenario & con6$term == term, ]
  return(setNames(x$estimate, x$feature))

}
g0 <- con6_est(scenario = "S0", term = "gender_add")
g2 <- con6_est(scenario = "S2", term = "gender_add")
top_sex <- sapply(c("S0", "S2"), function(s) {

  max(abs(con6_est(scenario = s, term = "sex_add")))

})
stopifnot(round(top_sex[1], 2) == round(top_sex[2], 2))

nums$rl <- rbind(
  num(name = c("rl_n_deposit", "rl_n_out_of_scope", "rl_n_features_dropped"),
      value = c(n_deposit, n_deposit - val("n_arias"),
                n_features_submitted - val("n_features")),
      digits = 0),
  num(name = c("rl_n_arias_drama_min", "rl_n_arias_drama_max"),
      value = range(sapply(paste0("n_arias_", names(dramas)), val)),
      digits = 0),
  num(name = c("rl_n_arias_character_min", "rl_n_arias_character_max"),
      value = range(table(df$Character)), digits = 0),
  num(name = c("rl_auc_production", "rl_auc_singer", "rl_auc_composer_rf",
               "rl_auc_sex_random", "rl_acc_aligned_rl", "rl_acc_aligned_mc",
               "rl_auc_cov_composer_rank", "rl_auc_sex_masc_coded",
               "rl_auc_sex_masc_no_single"),
      value = c(auc_e1["production"], auc_e1["singer"],
                row1(g, scheme = "composer", model = "rf",
                     rule = "none")$auc,
                row1(marg, scheme = "random", rule = "lambda_min")$auc,
                cs3$Accuracy[c(1, 4)],
                gain_min(scheme = "composer", set = "rank")$auc_feat_adj,
                s0$auc_mean[s0$target == "sex_in_masc"],
                s2$auc_mean[s2$target == "sex_in_masc"]),
      digits = 3),
  num(name = c("rl_lse_median_character", "rl_lse_median_random",
               "rl_share_masc_min", "rl_share_masc_max", "rl_ratio_boot",
               "rl_ratio_composer", "rl_gender_move_max",
               "rl_sex_top_effect"),
      value = c(lse_med(scheme = "character"), lse_med(scheme = "random"),
                range(rr("E1_permutation.csv")$share_masc),
                ratio5(method = "boot_fixed"),
                ratio5(method = "cluster_composer"),
                max(abs(g2[names(g0)] - g0)), top_sex[1]),
      digits = 2),
  num(name = c("rl_n_char_toward", "rl_n_char_against", "rl_n_sig_rows",
               "rl_n_sig_rank", "rl_n_sig_affect", "rl_pct_shrink_affect_min",
               "rl_pct_shrink_affect_max", "rl_n_coefs", "rl_n_single_female",
               "rl_n_single_male"),
      value = c(sum(!against), sum(against), n_sig["same_rows"],
                n_sig["rank"], n_sig["passion"], range(shrink_affect),
                cl_char$coefs, sum(single$Sex == "Female"),
                sum(single$Sex == "Male")),
      digits = 0),
  num(name = c("rl_pct_kept_largest_asc", "rl_pct_minority_masc",
               "rl_pct_minority_fem"),
      value = c(100 * row1(kept, feature =
                             "PartSop_LargestSemitonesAsc")$share_kept,
                100 * wgs[c("sex_masc", "sex_fem"), "n_minority"] /
                  wgs[c("sex_masc", "sex_fem"), "n"]),
      digits = 1),
  num_signed(name = "rl_gender_voice",
             value = ct(feature = "VoicePresence",
                        contrast = "gender_add")$estimate,
             digits = 2),
  num_rel(name = "rl_p_holm_gender_avg_duration",
          value = ct(feature = "AverageDuration",
                     contrast = "gender_add")$p_holm,
          digits = 3)
)

}

## Helpers of the S3 Appendix
{

# Value of column col in the single row of d that matches the filters ...,
# given as column = value
get1 <- function(d, col, ...) {

  key <- list(...)
  keep <- Reduce(f = "&", x = Map(function(k, v) d[[k]] == v, names(key),
                                  key))
  stopifnot(sum(keep) == 1)
  return(d[[col]][keep])

}

# Cell strings of the generated tables, with $-$ as the minus sign
fmt <- function(x, digits = 3) {

  return(sub("^-([0-9])", "$-$\\1",
             num(name = "", value = x, digits = digits)$tex))

}

# Cell strings with the sign of the unrounded value always shown
fmt_sgn <- function(x, digits = 3) {

  return(paste0(ifelse(x < 0, "$-$", "+"), fmt(x = abs(x), digits = digits)))

}

# Cell strings of p-values, "$<$0.001" when they round to 0
fmt_p <- function(p, digits = 3) {

  return(ifelse(!is.na(p) & round(p, digits) == 0,
                paste0("$<$", fmt(x = 10^-digits, digits = digits)),
                fmt(x = p, digits = digits)))

}

# num() for seeds, printed without thousands separator
num_seed <- function(name, value) {

  out <- num(name = name, value = value, digits = 0)
  out$tex <- as.character(value)
  return(out)

}

}

## Corpus of the S3 Appendix
{

df <- load_corpus()
known <- !is.na(df$Sex)
dramas <- c("Ale", "Did", "Dem", "Art", "Adr")
n_arias <- nrow(df)
n_known <- sum(known)
n_cell <- table(df$Gender, df$Sex)
nums$s3_corpus <- num(name = "s3_n_aligned",
                      value = n_cell["Masculine", "Male"] +
                        n_cell["Feminine", "Female"],
                      digits = 0)

}

## S3.1 Grouped validation
{

e1 <- rr("E1_metrics.csv")
e1_runs <- rr("E1_runs.csv")
e1_folds <- rr("E1_folds.csv")
e1_rf <- rr("E1_rf_folds.csv")
e1_perm <- rr("E1_permutation.csv")
e1_perm_sum <- rr("E1_permutation_summary.csv")
e1_boot <- rr("E1_bootstrap.csv")
e1_char <- rr("E1_character_probs.csv")

# No one-class test fold in any scheme, nor in the inner random forest folds
stopifnot(sum(e1$n_one_class) == 0, sum(e1_rf$n_inner_one_class) == 0)

# Settings without a CSV column (E1_grouped_cv.R and case_studies.qmd)
nums$cv_settings <- rbind(
  num(name = c("s3_cv_k_outer", "s3_cv_k_drama", "s3_cv_n_rep"),
      value = c(max(e1_folds$fold[e1_folds$scheme == "random"]),
                max(e1_folds$fold[e1_folds$scheme == "drama"]),
                max(e1$n_rep)),
      digits = 0),
  num(name = c("s3_cv_k_drama_inner", "s3_cv_seed_min", "s3_cv_seed_max"),
      value = c(max(e1_folds$fold[e1_folds$scheme == "drama"]) - 1,
                range(e1_runs$seed)),
      digits = 0),
  # Inner cv.glmnet folds (nfolds = 10) and their seed offset (42 + fold)
  num(name = "s3_cv_k_inner", value = 10, digits = 0),
  num_seed(name = "s3_cv_seed_inner", value = 42),
  # Trees of the grouped random forest (n_tree_cv) and of the main text
  # (n_tree), and grid size of the mtry tuning (n_tune)
  num(name = c("s3_cv_rf_n_tree", "s3_n_tree", "s3_cv_rf_n_tune"),
      value = c(1000, 5000, 5), digits = 0),
  num(name = c("s3_cv_rf_mtry_min", "s3_cv_rf_mtry_max"),
      value = range(e1_rf$mtry), digits = 0)
)

# Table A: grouped validation, one block of rows per target and scheme
lab_scheme <- c(random = "Random", composer = "Composer",
                production = "Production", singer = "Singer",
                drama = "Drama", text = "Text", character = "Character")
lab_model <- c(ridge = "Ridge", lasso = "Lasso", rf = "RF")
lab_rule <- c(lambda_1se = "\\lse", lambda_min = "\\lmin", none = "--")
cv_rows <- function(target) {

  schemes <- names(lab_scheme)[names(lab_scheme) %in%
                                 e1$scheme[e1$target == target]]
  out <- character(0)
  for (s in schemes) {

    d <- e1[e1$target == target & e1$scheme == s, ]
    d <- d[order(match(d$model, names(lab_model)), d$rule), ]
    auc <- ifelse(d$n_rep > 1,
                  paste0(fmt(d$auc), " (", fmt(d$auc_sd), ")"), fmt(d$auc))
    null <- ifelse(d$model == "rf", "--",
                   ifelse(d$rule == "lambda_1se",
                          paste0(d$n_null_1se, "/", d$n_folds), ""))
    rows <- paste0("    ", c(lab_scheme[s], rep("", nrow(d) - 1)), " & ",
                   lab_model[d$model], " & ", lab_rule[d$rule], " & ", auc,
                   " & ", fmt(d$acc), " & ", fmt(d$bal_acc), " & ",
                   fmt(d$acc_mc), " & ", d$n_prior, "/", d$n_folds, " & ",
                   null, " \\\\")
    out <- c(out, if (s != schemes[1]) "    \\addlinespace", rows)

  }
  return(out)

}
write_rows(rows = c(paste0("    \\multicolumn{9}{@{}l}{\\emph{Character's ",
                           "gender (", fmt(n_arias, 0), " arias)}} \\\\"),
                    cv_rows(target = "Gender"),
                    paste0("    \\multicolumn{9}{@{}l}{\\emph{Singer's sex (",
                           fmt(n_known, 0),
                           " arias with a known singer)}} \\\\"),
                    cv_rows(target = "Sex")),
           name = "s3_cv")

# Grouped against random folds: ridge and lasso AUCs quoted in the text
auc <- function(target, scheme, model = "ridge", rule = "lambda_min") {

  return(get1(d = e1, col = "auc", target = target, scheme = scheme,
              model = model, rule = rule))

}
g_min <- sapply(names(lab_scheme), function(s) auc("Gender", s))
s_min <- sapply(c("random", "composer", "production", "singer"),
                function(s) auc("Sex", s))
g_rows <- e1[e1$target == "Gender" & e1$model != "rf", ]
lasso_gap <- sapply(which(g_rows$model == "lasso"), function(i) {

  abs(g_rows$auc[i] - auc("Gender", g_rows$scheme[i], "ridge",
                          g_rows$rule[i]))

})
# Drama and text folds end at the same AUC, and RF falls below ridge
stopifnot(fmt(g_min["drama"]) == fmt(g_min["text"]),
          auc("Gender", "composer", "rf", "none") < g_min["composer"],
          auc("Gender", "character", "rf", "none") < g_min["character"])
nums$cv_reading <- rbind(
  num(name = paste0("s3_cv_gender_auc_", setdiff(names(g_min), "text")),
      value = g_min[setdiff(names(g_min), "text")]),
  num(name = "s3_cv_gender_drop_max_cps",
      value = max(abs(g_min[c("composer", "production", "singer")] -
                        g_min["random"]))),
  num(name = paste0("s3_cv_gender_drop_", c("drama", "text", "character")),
      value = g_min["random"] - g_min[c("drama", "text", "character")]),
  num(name = "s3_cv_lasso_gap_max", value = max(lasso_gap)),
  num(name = c("s3_cv_gender_auc_composer_rf", "s3_cv_gender_auc_character_rf"),
      value = c(auc("Gender", "composer", "rf", "none"),
                auc("Gender", "character", "rf", "none"))),
  num(name = paste0("s3_cv_sex_auc_", c("random", "singer")),
      value = s_min[c("random", "singer")]),
  num(name = "s3_cv_sex_drop_singer",
      value = s_min["random"] - s_min["singer"]),
  num(name = "s3_cv_sex_drop_max_cp",
      value = max(abs(s_min[c("composer", "production")] -
                        s_min["random"]))),
  num(name = "s3_pct_aligned",
      value = 100 * (n_cell["Masculine", "Male"] +
                       n_cell["Feminine", "Female"]) / n_known,
      digits = 1)
)

# Why lambda_1se collapses under character folds; every repeated scheme
# runs the same number of folds, and no fold collapses at lambda_min
n_folds <- unique(e1$n_folds[e1$n_rep > 1])
stopifnot(length(n_folds) == 1,
          all(e1$n_prior[e1$target == "Gender" & e1$scheme == "character" &
                           e1$rule == "lambda_min"] == 0))
ch <- function(col, rule = "lambda_1se", model = "ridge") {

  return(get1(d = e1, col = col, target = "Gender", scheme = "character",
              model = model, rule = rule))

}
lse_med <- function(scheme) {

  return(median(e1_folds$lambda_1se[e1_folds$target == "Gender" &
                                      e1_folds$scheme == scheme &
                                      e1_folds$model == "ridge"]))

}
nums$cv_collapse <- rbind(
  num(name = c("s3_cv_char_arias_min", "s3_cv_char_arias_max"),
      value = range(e1_char$n_arias), digits = 0),
  num(name = c("s3_cv_pct_mc_character", "s3_cv_pct_mc_masculine"),
      value = 100 * c(ch("acc_mc"), get1(d = e1, col = "acc_mc",
                                         target = "Gender", scheme = "random",
                                         model = "ridge",
                                         rule = "lambda_1se")),
      digits = 1),
  num(name = c("s3_cv_lse_median_character", "s3_cv_lse_median_random"),
      value = c(lse_med("character"), lse_med("random")), digits = 2),
  num(name = c("s3_cv_char_null_lse", "s3_cv_n_folds",
               "s3_cv_char_prior_lse", "s3_cv_random_prior_lse"),
      value = c(ch("n_null_1se"), n_folds, ch("n_prior"),
                get1(d = e1, col = "n_prior", target = "Gender",
                     scheme = "random", model = "ridge",
                     rule = "lambda_1se")),
      digits = 0),
  num(name = c("s3_cv_char_acc_lse", "s3_cv_char_auc_lse",
               "s3_cv_char_bal_acc_lse", "s3_cv_char_acc_min",
               "s3_cv_char_bal_acc_min"),
      value = c(ch("acc"), ch("auc"), ch("bal_acc"), ch("acc", "lambda_min"),
                ch("bal_acc", "lambda_min"))),
  num(name = c("s3_cv_sex_prior_lse_singer", "s3_cv_sex_prior_lse_composer"),
      value = c(get1(d = e1, col = "n_prior", target = "Sex",
                     scheme = "singer", model = "ridge", rule = "lambda_1se"),
                get1(d = e1, col = "n_prior", target = "Sex",
                     scheme = "composer", model = "ridge",
                     rule = "lambda_1se")),
      digits = 0)
)

# Permutation test of the leave-character-out ridge
ps <- function(col, statistic, variant = "free") {

  return(get1(d = e1_perm_sum, col = col, statistic = statistic,
              variant = variant))

}
acc_rows <- grepl("^acc", e1_perm_sum$statistic)
stopifnot(length(unique(e1_perm_sum$B)) == 1,
          length(unique(e1_perm_sum$total_auc_na_folds[
            e1_perm_sum$variant == "free"])) == 1)
B_perm <- e1_perm_sum$B[1]
k_outer <- max(e1_folds$fold[e1_folds$scheme == "random"])
nums$cv_perm <- rbind(
  num(name = c("s3_cv_perm_auc_lse", "s3_cv_perm_auc_min",
               "s3_cv_perm_acc_lse", "s3_cv_perm_acc_min"),
      value = c(ps("observed", "auc_1se"), ps("observed", "auc_min"),
                ps("observed", "acc_1se"), ps("observed", "acc_min"))),
  num(name = c("s3_cv_perm_B", "s3_cv_perm_auc_na", "s3_cv_perm_n_folds"),
      value = c(B_perm, ps("total_auc_na_folds", "auc_1se"),
                B_perm * k_outer),
      digits = 0),
  # Seed of the character-level permutation (seed_perm_cs1)
  num_seed(name = "s3_cv_perm_seed", value = 987202226),
  num(name = c("s3_cv_perm_p_auc_lse_within", "s3_cv_perm_p_auc_min_within"),
      value = c(ps("p_value", "auc_1se", "within_fold"),
                ps("p_value", "auc_min", "within_fold"))),
  num(name = c("s3_cv_perm_null_folds_min", "s3_cv_perm_null_folds_max"),
      value = range(e1_perm_sum$mean_null_1se_folds), digits = 1),
  num(name = "s3_cv_perm_p_floor", value = 1 / (B_perm + 1)),
  num(name = c("s3_cv_perm_share_masc_min", "s3_cv_perm_share_masc_max",
               "s3_cv_share_masc"),
      value = c(range(e1_perm$share_masc), mean(df$Gender == "Masculine")),
      digits = 2),
  num(name = c("s3_cv_perm_acc_null_min", "s3_cv_perm_acc_null_max"),
      value = range(e1_perm_sum$perm_mean[acc_rows])),
  num(name = c("s3_cv_perm_acc_p_min", "s3_cv_perm_acc_p_max"),
      value = range(e1_perm_sum$p_value[acc_rows]))
)

# Table B: character-level permutation test
lab_stat <- c(auc_1se = "AUC, \\lse", auc_min = "AUC, \\lmin",
              acc_1se = "Accuracy, \\lse", acc_min = "Accuracy, \\lmin")
lab_variant <- c(free = "Free", within_fold = "Within fold")
d <- e1_perm_sum[order(match(e1_perm_sum$statistic, names(lab_stat)),
                       match(e1_perm_sum$variant, names(lab_variant))), ]
write_rows(rows = paste0("    ", lab_stat[d$statistic], " & ",
                         lab_variant[d$variant], " & ", fmt(d$observed),
                         " & ", fmt(d$perm_mean), " & ", fmt(d$perm_q95),
                         " & ", fmt_p(d$p_value), " & ",
                         fmt(d$mean_null_1se_folds, 1), " & ",
                         fmt(d$total_auc_na_folds, 0), " \\\\"),
           name = "s3_cv_perm")

# Cluster bootstrap of accuracy differences (E8)
bt <- function(col, comparison, scheme = "character") {

  return(get1(d = e1_boot, col = col, scheme = scheme,
              comparison = comparison))

}
glob <- e1_boot$scheme == "character" & grepl("mc_global", e1_boot$comparison)
comp_glob <- e1_boot$scheme == "composer" &
  grepl("mc_global", e1_boot$comparison)
nums$cv_boot <- rbind(
  # Resamples and seed of the cluster bootstrap (B_boot, seed_boot)
  num(name = "s3_cv_boot_B", value = 2000, digits = 0),
  num_seed(name = "s3_cv_boot_seed", value = 123),
  num(name = c("s3_cv_boot_n_char", "s3_cv_boot_n_comp"),
      value = c(bt("n_groups", "rf - mc_fold"),
                bt("n_groups", "rf - mc_fold", "composer")),
      digits = 0),
  num_signed(name = c("s3_cv_boot_rf_min_char", "s3_cv_boot_rf_min_comp",
                   "s3_cv_boot_rf_lse_char"),
          value = c(bt("diff_pts", "rf - ridge_min"),
                    bt("diff_pts", "rf - ridge_min", "composer"),
                    bt("diff_pts", "rf - ridge_1se")),
          digits = 1),
  num(name = c("s3_cv_boot_rf_min_char_low", "s3_cv_boot_rf_min_char_up",
               "s3_cv_boot_rf_min_comp_low", "s3_cv_boot_rf_min_comp_up",
               "s3_cv_boot_rf_lse_char_low", "s3_cv_boot_rf_lse_char_up"),
      value = c(bt("ci_low_pts", "rf - ridge_min"),
                bt("ci_up_pts", "rf - ridge_min"),
                bt("ci_low_pts", "rf - ridge_min", "composer"),
                bt("ci_up_pts", "rf - ridge_min", "composer"),
                bt("ci_low_pts", "rf - ridge_1se"),
                bt("ci_up_pts", "rf - ridge_1se")),
      digits = 1),
  num(name = c("s3_cv_boot_rf_min_char_ridge_adv",
               "s3_cv_boot_rf_min_comp_ridge_adv"),
      value = -c(bt("ci_low_pts", "rf - ridge_min"),
                 bt("ci_low_pts", "rf - ridge_min", "composer")),
      digits = 1),
  num(name = c("s3_cv_boot_width_min", "s3_cv_boot_width_max"),
      value = range(e1_boot$ci_up_pts[glob] - e1_boot$ci_low_pts[glob]),
      digits = 0),
  num_signed(name = c("s3_cv_boot_comp_min", "s3_cv_boot_comp_max"),
          value = range(e1_boot$diff_pts[comp_glob]), digits = 1)
)

# RF and the lambda_min ridge do not differ significantly; against always
# Masculine, no model is significantly better under character folds, and
# every model is under composer folds
rf_min <- e1_boot[e1_boot$comparison == "rf - ridge_min", ]
stopifnot(rf_min$ci_low_pts < 0, rf_min$ci_up_pts > 0,
          bt("ci_low_pts", "rf - ridge_1se") < 0,
          e1_boot$ci_low_pts[glob] < 0, e1_boot$ci_low_pts[comp_glob] > 0)

# Table C: under composer folds the training majority class is always
# Masculine, so the two baselines coincide and only mc_global is shown
comp_fold <- e1_boot[e1_boot$scheme == "composer" &
                       grepl("mc_fold", e1_boot$comparison), ]
stopifnot(isTRUE(all.equal(comp_fold$diff_pts,
                           e1_boot$diff_pts[comp_glob])))
lab_cmp <- c(ridge_1se = "Ridge \\lse", ridge_min = "Ridge \\lmin",
             lasso_1se = "Lasso \\lse", lasso_min = "Lasso \\lmin",
             rf = "RF", mc_fold = "MC (fold)", mc_global = "MC (Masculine)")
boot_rows <- function(scheme) {

  d <- e1_boot[e1_boot$scheme == scheme, ]
  if (scheme == "composer") d <- d[!grepl("mc_fold", d$comparison), ]
  a <- lab_cmp[sub(" - .*", "", d$comparison)]
  b <- lab_cmp[sub(".* - ", "", d$comparison)]
  cmp <- paste0(a, ifelse(grepl("l(se|min)$", a), "\\ ", " "), "$-$ ", b)
  return(paste0("    ", c(lab_scheme[scheme], rep("", nrow(d) - 1)), " & ",
                cmp, " & ", fmt(d$diff_pts, 1), " & [",
                fmt(d$ci_low_pts, 1), ", ", fmt(d$ci_up_pts, 1), "] & ",
                fmt_p(d$p_one_sided), " \\\\"))

}
write_rows(rows = c(boot_rows("character"), "    \\addlinespace",
                    boot_rows("composer")),
           name = "s3_cv_boot")

# Table D: per-character predictions, by gender and decreasing P(masculine)
# at lambda_min; dagger: shift against the character's gender
d <- e1_char[order(e1_char$gender != "Feminine", -e1_char$mean_p_min), ]
against <- ifelse(d$gender == "Masculine", d$shift_min < 0, d$shift_min > 0)
tier <- paste0(toupper(substring(d$tier, 1, 1)), substring(d$tier, 2))
write_rows(rows = paste0("    ", d$Character,
                         ifelse(against, "$^\\dagger$", ""), " & ",
                         substring(d$gender, 1, 1), " & ", tier, " & ",
                         d$n_arias, " & ", d$fold, " & ", fmt(d$train_prev),
                         " & ", fmt(d$mean_p_1se), " & ", fmt(d$mean_p_min),
                         " & ", fmt_sgn(d$shift_min), " \\\\"),
           name = "s3_cv_characters")

# The characters that move against their gender are all masculine and none
# of the primo tier
stopifnot(all(d$gender[against] == "Masculine"),
          !any(d$tier[against] == "primo"))
nums$cv_characters <- rbind(
  num(name = "s3_cv_char_shift_lse_max", value = max(abs(d$shift_1se))),
  num(name = c("s3_cv_char_n_toward", "s3_cv_char_n_against"),
      value = c(sum(!against), sum(against)), digits = 0)
)

}

## S3.2 Former Case study 2
{

cs3 <- rq("case_studies/all_results_case_study_3.csv")
cs1 <- rq("case_studies/all_results_case_study_1.csv")
fit3 <- rq("final_model/rl_final_model_results_case_study_3.csv")
ci3 <- rq("final_model/ci_df_case_study_3.csv")
ci3_comp <- rq("final_model/ci_df_composer_case_study_3.csv")
ci1 <- rq("final_model/ci_df_case_study_1.csv")
n_test <- nrow(rq("y_hats/y_true_3.csv"))
rl <- function(col, d = cs3) {

  return(get1(d = d, col = col, Model = "Ridge Logistic (RL)"))

}

# Bonferroni-significant slopes of the final ridge on the aligned arias,
# by decreasing absolute estimate: the 6 quoted, the first 5 also
# significant in Case study 1, and all 6 kept by composer clustering
sig <- function(ci) sub("^PartSop_", "", ci$term[which(ci$p_value_adj < 0.05)])
d <- ci3[which(ci3$p_value_adj < 0.05), ]
d <- d[order(-abs(d$estimate)), ]
slopes <- c("HighestNoteIndex", "Ambitus", "IntervalsMinorAll_Per",
            "DescendingIntervallicStd", "LargestSemitonesAsc",
            "LargestSemitonesDesc")
stopifnot(identical(sub("^PartSop_", "", d$term), slopes),
          slopes[1:5] %in% sig(ci1), !slopes[6] %in% sig(ci1),
          setequal(sig(ci3_comp), slopes))
nums$aligned <- rbind(
  num(name = c("s3_al_n_masc_male", "s3_al_n_fem_female"),
      value = c(n_cell["Masculine", "Male"], n_cell["Feminine", "Female"]),
      digits = 0),
  # Random split of the submitted pipeline: 70/30, seed 123, and B
  # bootstrap replicates of the accuracy differences (case_studies.qmd)
  num(name = c("s3_al_split_train", "s3_al_split_test"), value = c(70, 30),
      digits = 0),
  num_seed(name = "s3_al_seed_split", value = 123),
  num(name = "s3_al_B", value = 100000, digits = 0),
  num(name = c("s3_al_n_train", "s3_al_n_test"),
      value = c(n_cell["Masculine", "Male"] + n_cell["Feminine", "Female"] -
                  n_test, n_test),
      digits = 0),
  num(name = c("s3_al_rl_acc", "s3_al_rl_auc", "s3_al_mc_acc",
               "s3_al_cs1_rl_acc", "s3_al_fit_acc", "s3_al_fit_auc"),
      value = c(rl("Accuracy"), rl("AUC"),
                get1(d = cs3, col = "Accuracy", Model = "Majority Class (MC)"),
                rl("Accuracy", cs1), fit3$Accuracy, fit3$AUC)),
  num_rel(name = "s3_al_rl_p_mc", value = rl("pval_better_MC")),
  num(name = "s3_al_rl_gain_cs1",
      value = 100 * (rl("Accuracy") - rl("Accuracy", cs1)), digits = 1),
  num(name = c("s3_al_n_sig", "s3_al_n_sig_cs1", "s3_al_n_sig_comp"),
      value = c(nrow(d), sum(slopes %in% sig(ci1)), length(sig(ci3_comp))),
      digits = 0),
  num(name = paste0("s3_al_slope_", tolower(gsub("([a-z])([A-Z])", "\\1_\\2",
                                                 sub("_Per$", "", slopes)))),
      value = d$estimate)
)

# Table E: held-out performance on the test arias of the aligned subset,
# with the accuracy-difference intervals in points
ci_pts <- function(lo, up) {

  return(ifelse(is.na(lo), "--",
                paste0("[", fmt(100 * lo, 1), ", ", fmt(100 * up, 1), "]")))

}
write_rows(rows = paste0("    ", cs3$Model, " & ", fmt(cs3$Accuracy), " & ",
                         fmt(cs3$AUC), " & ", fmt(cs3$Macro_F1), " & ",
                         ci_pts(cs3$ci_diff_lo_RF, cs3$ci_diff_up_RF), " & ",
                         fmt_p(cs3$pval_better_RF), " & ",
                         ci_pts(cs3$ci_diff_lo_MC, cs3$ci_diff_up_MC), " & ",
                         fmt_p(cs3$pval_better_MC), " \\\\"),
           name = "s3_aligned")

}

## S3.3 Structured covariates
{

e4 <- rr("E4_gain.csv")
e4_runs <- rr("E4_runs.csv")
e4_tiers <- rr("E4_tiers.csv")
e4_counts <- rr("E4_slope_counts.csv")
e4_match <- rr("E4_slopes_matched.csv")
e4_slopes <- rr("E4_slopes.csv")
e5_ci <- rr("E5_ci_long.csv")
sets <- c(rank = "Rank tier", passion = "Affect", decade = "Decade",
          drama = "Drama", confounders = "T + D + D", all = "All four")
g4 <- function(col, scheme, set, rule = "lambda_min") {

  return(get1(d = e4, col = col, scheme = scheme, set = set, rule = rule))

}

# Safeguards: no warning in any fit, no covariate indicator constant in a
# training fold; the covariate-only fits with the tier are separated in the
# same number of fits under both schemes, except for character folds with
# the decade and drama added
n_rep4 <- unique(e4$n_rep)
n_fits4 <- n_rep4 * k_outer
tier_sets <- e4$set %in% c("rank", "confounders", "all")
stopifnot(length(n_rep4) == 1, unique(e4_tiers$n_rep) == n_rep4,
          sum(e4$n_warn_ridge, e4$n_warn_glm) == 0,
          e4$n_cov_kept_min == e4$n_cov,
          e4$n_sep_glm[tier_sets & !(e4$scheme == "character" &
                                       e4$set != "rank")] ==
            g4("n_sep_glm", "character", "rank"),
          e4$n_sep_glm[tier_sets & e4$scheme == "character" &
                         e4$set != "rank"] ==
            g4("n_sep_glm", "character", "confounders"),
          max(e4_match$n) == n_arias - sum(!df$AriaOpera %in% dramas))
nums$conf_setup <- rbind(
  num(name = c("s3_conf_n_arias", "s3_conf_n_characters", "s3_conf_n_rep",
               "s3_conf_seed_min", "s3_conf_seed_max", "s3_conf_n_fits"),
      value = c(max(e4_match$n),
                n_distinct(df$Character[df$AriaOpera %in% dramas]), n_rep4,
                range(e4_runs$seed), n_fits4),
      digits = 0),
  num(name = c("s3_conf_sep_tier", "s3_conf_sep_tier_dd",
               "s3_conf_sep_decade_glm", "s3_conf_sep_decade_ridge"),
      value = c(g4("n_sep_glm", "character", "rank"),
                g4("n_sep_glm", "character", "confounders"),
                g4("n_sep_glm", "character", "decade"),
                g4("n_sep_ridge", "character", "decade")),
      digits = 0),
  num(name = "s3_conf_n_idalma",
      value = get1(d = e1_char, col = "n_arias", Character = "Idalma"),
      digits = 0),
  num(name = "s3_conf_char_feat", value = g4("auc_feat", "character", "rank"))
)

# Table F: gain of the features beyond the covariates, at lambda_min
gain_rows <- function(scheme) {

  d <- e4[e4$scheme == scheme & e4$rule == "lambda_min", ]
  d <- d[match(names(sets), d$set), ]
  return(paste0("    ", c(lab_scheme[scheme], rep("", nrow(d) - 1)), " & ",
                sets, " & ", fmt(d$auc_feat), " & ", fmt(d$auc_cov), " & ",
                fmt(d$auc_fc), " & ", fmt_sgn(d$gain_auc), " (",
                fmt(d$gain_auc_sd), ") & ", fmt(d$auc_feat_adj), " & ",
                d$n_null_1se, "/", n_fits4, " & ", d$n_sep_glm, "/",
                n_fits4, " \\\\"))

}
write_rows(rows = c(gain_rows("character"), "    \\addlinespace",
                    gain_rows("composer")),
           name = "s3_conf_gain")

# Reading of Table F: the features add AUC to every covariate set under
# composer folds
comp <- e4[e4$scheme == "composer" & e4$rule == "lambda_min", ]
char <- e4[e4$scheme == "character" & e4$rule == "lambda_min", ]
stopifnot(comp$gain_auc > 0)
nums$conf_gain <- rbind(
  num_signed(name = "s3_conf_comp_all_gain",
          value = g4("gain_auc", "composer", "all")),
  num(name = c("s3_conf_comp_all_cov", "s3_conf_comp_all_both",
               "s3_conf_comp_feat", "s3_conf_comp_affect_cov",
               "s3_conf_char_affect_cov", "s3_conf_comp_affect_adj",
               "s3_conf_char_affect_adj", "s3_conf_char_drama_cov"),
      value = c(g4("auc_cov", "composer", "all"),
                g4("auc_fc", "composer", "all"),
                g4("auc_feat", "composer", "all"),
                g4("auc_cov", "composer", "passion"),
                g4("auc_cov", "character", "passion"),
                g4("auc_feat_adj", "composer", "passion"),
                g4("auc_feat_adj", "character", "passion"),
                g4("auc_cov", "character", "drama"))),
  num(name = c("s3_conf_comp_adj_min", "s3_conf_comp_adj_max",
               "s3_conf_char_adj_min", "s3_conf_char_adj_max"),
      value = c(range(comp$auc_feat_adj), range(char$auc_feat_adj)))
)

# Slopes at a matched slope penalty. Main: the qmd fit of Case study 1, in
# E5_ci_long.csv, which agrees with the paper fit of E4_slopes.csv
main <- e5_ci[e5_ci$case_study == "1" & e5_ci$method == "model" &
                e5_ci$lambda_rule == "lambda_1se", ]
main$term <- sub("^PartSop_", "", main$term)
paper <- e4_slopes[e4_slopes$fit == "paper", ]
stopifnot(isTRUE(all.equal(main$estimate[match(paper$term, main$term)],
                           paper$estimate)),
          identical(main$sig[match(paper$term, main$term)], paper$sig))
own <- e4_counts[e4_counts$penalty == "own", ]
matched <- e4_counts[e4_counts$penalty == "matched", ]
cnt <- function(col, fit, d = matched) get1(d = d, col = col, fit = fit)
m4 <- unique(e4_match$m)
stopifnot(length(m4) == 1,
          cnt("n_sig7", "same_rows") == cnt("n_sig7", "paper", own),
          cnt("n_sig7", "decade") == cnt("n_sig7", "drama"))
pct <- function(set) {

  x <- e4_match$pct_vs_rows[e4_match$fit == set &
                              e4_match$term %in%
                              c("IntervalsDiminishedDesc_Per",
                                "IntervalsMinorAll_Per")]
  stopifnot(length(x) == 2, x < 0)
  return(range(abs(x)))

}
nums$conf_slopes <- rbind(
  num_seed(name = "s3_seed_fit", value = 42),
  num(name = "s3_conf_m", value = m4, digits = 0),
  num(name = c("s3_conf_own_lambda_min", "s3_conf_own_lambda_max",
               "s3_conf_rows_lambda", "s3_conf_main_lambda"),
      value = c(range(own$lambda_slope[!own$fit %in%
                                         c("paper", "same_rows")]),
                cnt("lambda_slope", "same_rows"),
                cnt("lambda_slope", "paper", own))),
  num(name = paste0("s3_conf_own_lambda_", names(sets)),
      value = sapply(names(sets), function(s) cnt("lambda_slope", s, own))),
  num(name = paste0("s3_conf_own_sig_", names(sets)),
      value = sapply(names(sets), function(s) cnt("n_sig7", s, own)),
      digits = 0),
  num(name = c("s3_conf_main_n_sig", "s3_conf_n_slopes",
               "s3_conf_dd_n_sig"),
      value = c(cnt("n_sig7", "paper", own), length(unique(e4_match$term)),
                cnt("n_sig7", "decade")),
      digits = 0),
  num(name = c("s3_conf_pct_tier_min", "s3_conf_pct_tier_max",
               "s3_conf_pct_affect_min", "s3_conf_pct_affect_max"),
      value = c(pct("rank"), pct("passion")), digits = 0)
)

# Table G: bold, Bonferroni-significant
fits <- c("same_rows", names(sets))
terms <- sort(unique(e4_match$term))
cell <- function(est, sig) {

  return(ifelse(sig, paste0("\\textbf{", fmt(est), "}"), fmt(est)))

}
cols <- sapply(fits, function(f) {

  d <- e4_match[e4_match$fit == f, ]
  d <- d[match(terms, d$term), ]
  cell(d$estimate, d$sig)

})
d <- main[match(terms, main$term), ]
write_rows(rows = paste0("    \\texttt{", gsub("_", "\\\\_", terms), "} & ",
                         cell(d$estimate, d$sig), " & ",
                         apply(cols, 1, paste, collapse = " & "), " \\\\"),
           name = "s3_conf_slopes")

# Within rank tiers: 5 character folds, characters split evenly by gender
tr <- function(col, tier, rule = "lambda_min") {

  return(get1(d = e4_tiers, col = col, tier = tier, rule = rule))

}
primo <- table(e1_char$gender[e1_char$tier == "primo"])
stopifnot(primo[1] == primo[2], tr("n_char", "primo") == sum(primo),
          tr("n_char", "secondo") == sum(primo))
nums$conf_tiers <- rbind(
  num(name = c("s3_conf_tier_k", "s3_conf_tier_n_char",
               "s3_conf_tier_n_char_gender", "s3_conf_primo_n",
               "s3_conf_primo_n_masc", "s3_conf_primo_null_lse",
               "s3_conf_tier_n_folds", "s3_conf_secondo_n",
               "s3_conf_secondo_n_masc", "s3_conf_secondo_null_lse"),
      value = c(tr("n_folds", "primo") / n_rep4, sum(primo), primo[1],
                tr("n", "primo"), tr("n_masc", "primo"),
                tr("n_null_1se", "primo", "lambda_1se"),
                tr("n_folds", "primo"), tr("n", "secondo"),
                tr("n_masc", "secondo"),
                tr("n_null_1se", "secondo", "lambda_1se")),
      digits = 0),
  num(name = c("s3_conf_primo_auc_min", "s3_conf_primo_auc_lse",
               "s3_conf_secondo_auc_min"),
      value = c(tr("auc", "primo"), tr("auc", "primo", "lambda_1se"),
                tr("auc", "secondo"))),
  num(name = c("s3_conf_joy_fem", "s3_conf_joy_masc"),
      value = table(df$Gender[df$Basic_passion %in% "joy"]), digits = 0)
)

}

## S3.4 Inference on the ridge slopes
{

e5_counts <- rr("E5_counts.csv")
e5_cmp <- rr("E5_comparison.csv")
e5_cl <- rr("E5_cluster_info.csv")
e5_boot <- rr("E5_bootstrap_info.csv")
e5_ret <- rr("E5_feature_retention.csv")
e5_pairs <- rr("E5_corr_pairs.csv")
e5_quad <- rr("E5_quadratic_check.csv")
e5_cmp$term <- sub("^PartSop_", "", e5_cmp$term)
e5_ret$feature <- sub("^PartSop_", "", e5_ret$feature)
e5_pairs$a <- sub("^PartSop_", "", e5_pairs$a)
e5_pairs$b <- sub("^PartSop_", "", e5_pairs$b)
cs <- c(gender = "1", aligned = "2", sex = "3")
cnt5 <- function(col, case_study, method, lambda_rule = "lambda_1se") {

  return(get1(d = e5_counts, col = col, case_study = case_study,
              method = method, lambda_rule = lambda_rule))

}
G <- function(clustering) {

  return(sapply(cs, function(k) get1(d = e5_cl, col = "G", case_study = k,
                                     clustering = clustering)))

}
n_slopes <- sapply(cs, function(k) cnt5("n_slopes", k, "model"))
B5 <- unique(table(e5_boot$case_study))
stopifnot(length(B5) == 1)

# Setup: Bonferroni critical values over the p slopes, cluster counts, and
# composer bootstrap with its safeguards (null lambda_1se, zero-sd columns,
# warnings, and negative two-way variances, all counted in the CSVs)
neg_2w <- sum(is.na(e5_ci$std_error[e5_ci$method ==
                                      "cluster_composer_singer"]))
nums$inf_setup <- rbind(
  num(name = paste0("s3_inf_z_", names(cs)),
      value = qnorm(1 - 0.05 / (2 * n_slopes))),
  num(name = c(paste0("s3_inf_G_composer_", names(cs)),
               paste0("s3_inf_G_production_", names(cs)),
               paste0("s3_inf_G_singer_", names(cs)),
               paste0("s3_inf_G_character_", names(cs))),
      value = c(G("composer"), G("production"), G("singer"),
                G("character")),
      digits = 0),
  num(name = c("s3_inf_B", "s3_inf_B_pct_min", "s3_inf_boot_null",
               "s3_inf_boot_n", "s3_inf_boot_fails"),
      value = c(B5, ceiling(2 * max(n_slopes) / 0.05),
                sum(e5_boot$null_1se), nrow(e5_boot),
                sum(e5_boot$n_zero_sd > 0) + sum(e5_boot$n_warn) + neg_2w),
      digits = 0),
  # Seed of the composer cluster bootstrap (seed_boot of E5)
  num_seed(name = "s3_inf_boot_seed", value = 987202226)
)

# Table H: significant slopes (headline kept / headline); median SE ratio
# for the covariances at lambda_1se. Caption: arias, slopes, and the lambda
# grid on the scale of the main text, to 2 significant digits
cov_rows <- c("Model-based" = "model",
              "Sandwich, aria" = "cluster_aria",
              "Cluster: composer" = "cluster_composer",
              "Cluster: production" = "cluster_production",
              "Cluster: singer" = "cluster_singer",
              "Two-way: composer + singer" = "cluster_composer_singer",
              "Cluster: character, $z$" = "cluster_character",
              "Cluster: character, $t_{G-1}$" = "cluster_character_t",
              "Composer bootstrap, $\\lambda$ fixed" = "boot_fixed")
grid_rows <- list(c("Model-based, \\lmin", "model", "lambda_min"),
                  c("Composer, \\lmin", "cluster_composer", "lambda_min"),
                  c("Model-based, $\\tfrac{1}{2}$\\lse", "model", "half_1se"),
                  c("Composer, $\\tfrac{1}{2}$\\lse", "cluster_composer",
                    "half_1se"),
                  c("Model-based, 2\\lse", "model", "double_1se"),
                  c("Composer, 2\\lse", "cluster_composer", "double_1se"))
cell5 <- function(method, lambda_rule, ratio) {

  return(sapply(cs, function(k) {

    out <- paste0(cnt5("n_sig", k, method, lambda_rule), " (",
                  cnt5("headline_kept", k, method, lambda_rule), "/",
                  cnt5("n_headline", k, method, lambda_rule), ")")
    if (ratio) {

      out <- paste0(out, "; ", fmt(cnt5("se_ratio_median", k, method,
                                        lambda_rule), 2))

    }
    out

  }))

}
row5 <- function(label, method, lambda_rule, ratio) {

  return(paste0("    ", label, " & ",
                paste(cell5(method, lambda_rule, ratio), collapse = " & "),
                " \\\\"))

}
write_rows(rows = c(paste0("    \\multicolumn{4}{@{}l}{\\emph{Covariances ",
                           "at \\lse}} \\\\"),
                    mapply(row5, label = names(cov_rows), method = cov_rows,
                           MoreArgs = list(lambda_rule = "lambda_1se",
                                           ratio = TRUE)),
                    row5("Composer bootstrap, $\\lambda$ re-selected",
                         "boot_pct_bonf", "reselected", FALSE),
                    "    \\addlinespace",
                    "    \\multicolumn{4}{@{}l}{\\emph{Penalty grid}} \\\\",
                    sapply(grid_rows, function(r) row5(r[1], r[2], r[3],
                                                       FALSE))),
           name = "s3_inf_counts")
rules <- c(lmin = "lambda_min", half = "half_1se", lse = "lambda_1se",
           double = "double_1se")
lam <- sapply(cs, function(k) sapply(rules, function(r) {

  unique(e5_ci$lambda[e5_ci$case_study == k & e5_ci$method == "model" &
                        e5_ci$lambda_rule == r]) / 2

}))
stopifnot(e5_cl$n[e5_cl$clustering == "aria"] ==
            c(n_arias, n_cell["Masculine", "Male"] +
                n_cell["Feminine", "Female"], n_known))
nums$inf_counts <- rbind(
  num(name = paste0("s3_inf_n_slopes_", names(cs)), value = n_slopes,
      digits = 0),
  num(name = paste0("s3_inf_lambda_", rep(names(cs), each = 4), "_",
                    names(rules)),
      value = c(lam), digits = 1 - floor(log10(c(lam))))
)

# Composer clustering of the gender fit: SE ratios and |z| of the slopes
# whose significance it changes; the bootstrap SE against the clustered one
g5 <- e5_cmp[e5_cmp$case_study == "1", ]
g5$ratio <- g5$se_cluster_composer / g5$se_model
g5$z <- abs(g5$estimate) / g5$se_cluster_composer
cl <- function(col, term) get1(d = g5, col = col, term = term)
hl <- g5[g5$headline, ]
stopifnot(hl$term[which.max(hl$ratio)] == "HighestNoteIndex",
          setequal(hl$term[!hl$sig_cluster_composer],
                   c("IntervalsDiminishedDesc_Per", "VoicePresence")),
          identical(g5$term[g5$sig_cluster_composer & !g5$sig_model],
                    "IntervalsMajorAsc_Per"),
          identical(hl$sig_cluster_singer, hl$sig_cluster_composer),
          identical(g5$term[g5$sig_cluster_composer_singer & !g5$headline],
                    "IntervalsMajorAsc_Per"),
          e5_cmp$lambda_signs_stable[e5_cmp$headline],
          e5_cmp$boot_sign_stab[e5_cmp$headline] == 1)
boot_ratio <- g5$se_cluster_composer / g5$se_boot_fixed
lb <- function(fit) {

  return(c(quantile(e5_boot$lambda_1se[e5_boot$case_study == cs[fit]],
                    probs = c(0.05, 0.95)) / 2, lam["lse", fit]))

}
char <- e5_cl[e5_cl$case_study == "1" & e5_cl$clustering == "character", ]
nums$inf_reading <- rbind(
  num(name = c("s3_inf_ratio_composer", "s3_inf_ratio_singer"),
      value = c(cnt5("se_ratio_median", "1", "cluster_composer"),
                cnt5("se_ratio_median", "1", "cluster_singer")),
      digits = 2),
  num(name = c("s3_inf_kept_composer", "s3_inf_n_headline",
               "s3_inf_kept_singer"),
      value = c(cnt5("headline_kept", "1", "cluster_composer"),
                cnt5("n_headline", "1", "model"),
                cnt5("headline_kept", "1", "cluster_singer")),
      digits = 0),
  num(name = c("s3_inf_ratio_highest_note_index",
               "s3_inf_ratio_intervals_diminished_desc",
               "s3_inf_ratio_voice_presence",
               "s3_inf_ratio_intervals_major_asc"),
      value = c(cl("ratio", "HighestNoteIndex"),
                cl("ratio", "IntervalsDiminishedDesc_Per"),
                cl("ratio", "VoicePresence"),
                cl("ratio", "IntervalsMajorAsc_Per")),
      digits = 2),
  num(name = c("s3_inf_z_intervals_diminished_desc",
               "s3_inf_z_voice_presence", "s3_inf_z_intervals_major_asc",
               "s3_inf_boot_ratio_median", "s3_inf_boot_ratio_min",
               "s3_inf_boot_ratio_max"),
      value = c(cl("z", "IntervalsDiminishedDesc_Per"),
                cl("z", "VoicePresence"), cl("z", "IntervalsMajorAsc_Per"),
                median(boot_ratio), range(boot_ratio))),
  num(name = c("s3_inf_char_G", "s3_inf_char_coefs", "s3_inf_char_rank"),
      value = c(char$G, char$coefs, char$rank_meat), digits = 0),
  num(name = c("s3_inf_lse_gender_q05", "s3_inf_lse_gender_q95",
               "s3_inf_lse_gender_full", "s3_inf_lse_sex_q05",
               "s3_inf_lse_sex_q95", "s3_inf_lse_sex_full"),
      value = c(lb("gender"), lb("sex")))
)

# Table I: headline slopes of the gender and sex fits
sig_cols <- c("sig_model", "sig_cluster_aria", "sig_cluster_composer",
              "sig_cluster_production", "sig_cluster_singer",
              "sig_cluster_composer_singer", "sig_cluster_character_t",
              "sig_boot_fixed")
head_rows <- function(k) {

  d <- e5_cmp[e5_cmp$case_study == k & e5_cmp$headline, ]
  marks <- apply(ifelse(as.matrix(d[, sig_cols]), "$\\times$", "."), 1,
                 paste, collapse = " & ")
  return(paste0("    \\texttt{", gsub("_", "\\\\_", d$term), "} & ",
                fmt(d$estimate), " & ", marks, " & ",
                fmt(d$boot_sign_stab), " & ", d$lambda_sig_composer, " & ",
                fmt(d$share_kept), " \\\\"))

}
write_rows(rows = c(paste0("    \\multicolumn{13}{@{}l}{\\emph{Gender (",
                           fmt(n_arias, 0), " arias)}} \\\\"),
                    head_rows("1"), "    \\addlinespace",
                    paste0("    \\multicolumn{13}{@{}l}{\\emph{Sex (",
                           fmt(n_known, 0), " arias)}} \\\\"),
                    head_rows("3")),
           name = "s3_inf_headline")

# Feature filter: retention over the composer-bootstrap replicates of the
# gender fit, and its |r| > 0.8 partners on all arias
ret <- e5_ret[e5_ret$case_study == "1", ]
pairs <- e5_pairs[e5_pairs$case_study == "1", ]
kept <- function(f) get1(d = ret, col = "share_kept", feature = f)
pair <- function(col, a, b) {

  x <- pairs[[col]][(pairs$a == a & pairs$b == b) |
                      (pairs$a == b & pairs$b == a)]
  stopifnot(length(x) == 1)
  return(x)

}
stopifnot(kept("AverageDuration") == 0, kept("Spe_avg_abs_step_0.25") == 1)
nums$inf_filter <- rbind(
  num(name = c("s3_inf_pct_kept_largest_semitones_asc",
               "s3_inf_pct_kept_largest_absolute_semitones_all",
               "s3_inf_pct_above_descending_intervallic_std",
               "s3_inf_pct_above_ascending_intervallic_mean",
               "s3_inf_pct_kept_ascending_intervallic_mean"),
      value = 100 * c(kept("LargestSemitonesAsc"),
                      kept("LargestAbsoluteSemitonesAll"),
                      pair("share_above", "DescendingIntervallicStd",
                           "AbsoluteIntervallicStd"),
                      pair("share_above", "AscendingIntervallicMean",
                           "StepwiseMotionAsc_Per"),
                      kept("AscendingIntervallicMean")),
      digits = 1),
  num(name = c("s3_inf_r_largest_semitones_asc",
               "s3_inf_r_average_duration"),
      value = c(pair("r_full", "LargestSemitonesAsc",
                     "LargestAbsoluteSemitonesAll"),
                pair("r_full", "AverageDuration", "Spe_avg_abs_step_0.25")),
      digits = 2),
  num(name = c("s3_inf_r_descending_intervallic_std",
               "s3_inf_r_ascending_intervallic_mean"),
      value = c(pair("r_full", "DescendingIntervallicStd",
                     "AbsoluteIntervallicStd"),
                pair("r_full", "AscendingIntervallicMean",
                     "StepwiseMotionAsc_Per"))),
  num(name = c("s3_inf_n_low_kept", "s3_inf_n_feats"),
      value = c(sum(ret$kept_full & ret$share_kept < 0.9), sum(ret$kept_full)),
      digits = 0)
)

# Table J: the headline gender features, IntervalsMajorAsc_Per, and
# AverageDuration, each with its |r| > 0.8 partners by decreasing |r|
feats <- c(sort(c(hl$term, "IntervalsMajorAsc_Per")), "AverageDuration")
part_rows <- unlist(lapply(feats, function(f) {

  d <- pairs[(pairs$a == f | pairs$b == f) & abs(pairs$r_full) > 0.8, ]
  d <- d[order(-abs(d$r_full)), ]
  first <- paste0("    \\texttt{", gsub("_", "\\\\_", f), "} & ",
                  fmt(kept(f)), " & ")
  if (nrow(d) == 0) return(paste0(first, "none & & \\\\"))
  partner <- ifelse(d$a == f, d$b, d$a)
  paste0(c(first, rep("    &  & ", nrow(d) - 1)), "\\texttt{",
         gsub("_", "\\\\_", partner), "} & ", fmt(d$r_full, 2), " & ",
         fmt(sapply(partner, kept)), " \\\\")

}))
write_rows(rows = part_rows, name = "s3_inf_partners")

# Misspecification: change of the out-of-fold deviance per aria (quadratic
# minus main design; dev_gain is main minus quadratic) and of the AUC
q <- function(col, design, rule, k = "1") {

  return(get1(d = e5_quad, col = col, design = design, case_study = k,
              rule = rule))

}
q_hl <- e5_quad[e5_quad$design == "quad_headline", ]
stopifnot(e5_quad$null_1se_folds == 0,
          q_hl$case_study[which.max(q_hl$dev_gain)] == "1")
nums$inf_quad <- rbind(
  num(name = c("s3_inf_quad_n_terms", "s3_inf_quad_n_all", "s3_inf_quad_p"),
      value = c(q("p_cols", "quad_headline", "p_min") -
                  q("p_cols", "main", "p_min"),
                q("p_cols", "quad_all", "p_min") -
                  q("p_cols", "main", "p_min"),
                q("p_cols", "main", "p_min")),
      digits = 0),
  num_signed(name = c("s3_inf_quad_dev_min", "s3_inf_quad_dev_lse",
                   "s3_inf_quad_auc_min", "s3_inf_quad_auc_lse",
                   "s3_inf_quad_dev_low", "s3_inf_quad_dev_up",
                   "s3_inf_quad_auc_low", "s3_inf_quad_auc_up"),
          value = c(-q("dev_gain", "quad_headline", "p_min"),
                    -q("dev_gain", "quad_headline", "p_1se"),
                    q("auc_gain", "quad_headline", "p_min"),
                    q("auc_gain", "quad_headline", "p_1se"),
                    range(-q_hl$dev_gain), range(q_hl$auc_gain)),
          digits = 4),
  num(name = c("s3_inf_quad_better_min", "s3_inf_quad_better_lse"),
      value = c(q("folds_better", "quad_headline", "p_min"),
                q("folds_better", "quad_headline", "p_1se")),
      digits = 0),
  num_signed(name = c("s3_inf_quad_all_auc_min", "s3_inf_quad_all_auc_lse"),
          value = c(q("auc_gain", "quad_all", "p_min"),
                    q("auc_gain", "quad_all", "p_1se"))),
  num(name = c("s3_inf_quad_dev_gain_max", "s3_inf_quad_auc_gain_max"),
      value = c(max(q_hl$dev_gain), max(q_hl$auc_gain)), digits = 4)
)

}

## S3.5 Gender and sex: further details
{

e2 <- rr("E2_summary.csv")
e2_folds <- rr("E2_folds.csv")
e2_perm5 <- rr("E2_permutation_5rep.csv")
pool <- rq("case_studies/pooled_case_study_2.csv")
pool_gain <- rq("case_studies/pooled_gain_case_study_2.csv")
power <- rq("case_studies/power_case_study_2.csv")
perm2 <- rq("case_studies/permutation_case_study_2.csv")
e3 <- rr("E3_feature_contrasts_long.csv")
e3_counts <- rr("E3_significant_counts.csv")
s2 <- function(col, analysis, subset, scheme = "singer",
               rule = "lambda.min") {

  return(get1(d = e2, col = col, analysis = analysis, subset = subset,
              scheme = scheme, rule = rule))

}
masc <- "Sex in masculine roles"
fem <- "Sex in feminine roles"
n_folds2 <- unique(e2$n_folds)
n_rep2 <- length(unique(e2_folds$seed))
one_class <- e2$n_one_class > 0

# Setup: one-class test folds only in (e) within feminine roles
stopifnot(length(n_folds2) == 1,
          all(e2$analysis[one_class] == "e" & e2$subset[one_class] == fem))
nums$gs_setup <- rbind(
  num(name = c("s3_gs_n_rep", "s3_gs_seed_min", "s3_gs_seed_max",
               "s3_gs_n_folds", "s3_gs_e_fem_one_class",
               "s3_gs_e_fem_two_class"),
      value = c(n_rep2, range(e2_folds$seed), n_folds2,
                s2("n_one_class", "e", fem),
                n_folds2 - s2("n_one_class", "e", fem)),
      digits = 0)
)

# Table K: within-stratum models by fold scheme, at lambda_min
lab_subset <- c("a|Sex in masculine roles" = "(a) Sex, masculine roles",
                "a|Sex in feminine roles" = "(a) Sex, feminine roles",
                "b|Gender in female singers" = "(b) Gender, female singers",
                "b|Gender in male singers" = "(b) Gender, male singers",
                "e|Sex in masculine roles" = "(e) Sex, masculine roles",
                "e|Sex in feminine roles" = "(e) Sex, feminine roles")
strata_rows <- function(key) {

  d <- e2[paste(e2$analysis, e2$subset, sep = "|") == key &
            e2$rule == "lambda.min", ]
  d <- d[order(match(d$scheme, c("singer", "composer", "random"))), ]
  first <- paste0(lab_subset[key], " & ", d$n[1], " & ", d$n_minority[1],
                  " (", d$n_singers_minority[1], ")")
  return(paste0("    ", c(first, rep(" & & ", nrow(d) - 1)), " & ",
                lab_scheme[d$scheme], " & ", fmt(d$auc), " (",
                fmt(d$auc_sd), ") & ", fmt(d$auc_se_fold), " & ",
                d$n_null_min, " & ", d$n_null_1se, " \\\\"))

}
write_rows(rows = c(unlist(lapply(names(lab_subset)[1:2], strata_rows)),
                    "    \\addlinespace",
                    unlist(lapply(names(lab_subset)[3:4], strata_rows)),
                    "    \\addlinespace",
                    unlist(lapply(names(lab_subset)[5:6], strata_rows))),
           name = "s3_gs_strata")

# Reading of Table K: random folds inflate every AUC of (a), composer folds
# fall between singer and random folds within masculine roles and below
# singer folds within feminine roles, and lambda_1se is the null model in
# every grouped fold of (a) and (b); the masculine-role minority arias all
# lie outside Rome
ab <- e2[e2$analysis %in% c("a", "b"), ]
grouped_1se <- ab[ab$scheme != "random" & ab$rule == "lambda.1se", ]
stopifnot(s2("auc", "a", masc, "random") > s2("auc", "a", masc),
          s2("auc", "a", fem, "random") > s2("auc", "a", fem),
          s2("auc", "a", masc, "composer") > s2("auc", "a", masc),
          s2("auc", "a", masc, "composer") < s2("auc", "a", masc, "random"),
          s2("auc", "a", fem, "composer") < s2("auc", "a", fem),
          grouped_1se$n_null_1se == grouped_1se$n_folds,
          s2("n_minority", "e", masc) == s2("n_minority", "a", masc))
b_min <- ab$auc[ab$analysis == "b" & ab$rule == "lambda.min"]
n_norome <- s2("n", "e", masc) + s2("n", "e", fem)
nums$gs_strata <- rbind(
  num(name = c("s3_gs_a_masc_random", "s3_gs_a_fem_random", "s3_gs_a_masc",
               "s3_gs_a_fem", "s3_gs_a_masc_composer", "s3_gs_a_fem_composer",
               "s3_gs_b_min", "s3_gs_b_max", "s3_gs_e_fem", "s3_gs_e_masc",
               "s3_gs_e_fem_se"),
      value = c(s2("auc", "a", masc, "random"), s2("auc", "a", fem, "random"),
                s2("auc", "a", masc), s2("auc", "a", fem),
                s2("auc", "a", masc, "composer"),
                s2("auc", "a", fem, "composer"), range(b_min),
                s2("auc", "e", fem), s2("auc", "e", masc),
                s2("auc_se_fold", "e", fem))),
  num(name = c("s3_gs_n_rome", "s3_gs_rome_fem_minority", "s3_gs_fem_minority",
               "s3_gs_e_fem_minority", "s3_gs_e_fem_singers",
               "s3_gs_masc_minority", "s3_gs_n_norome"),
      value = c(n_known - n_norome,
                s2("n_minority", "a", fem) - s2("n_minority", "e", fem),
                s2("n_minority", "a", fem), s2("n_minority", "e", fem),
                s2("n_singers_minority", "e", fem),
                s2("n_minority", "a", masc), n_norome),
      digits = 0)
)

# Pooled conditional models: deviance of the features plus the stratum
# indicator minus that of the indicator alone (gain_min is the reverse)
pg <- function(col, model) get1(d = pool_gain, col = col, model = model)
pl <- function(col, model, rule = "+ features, lambda.min") {

  return(get1(d = pool, col = col, model = model, rule = rule))

}
gs <- "Gender ~ Sex"
sg <- "Sex ~ Gender"
nums$gs_pooled <- rbind(
  num_signed(name = c("s3_gs_pool_dev_sex", "s3_gs_pool_dev_gender"),
          value = -c(pg("gain_min", sg), pg("gain_min", gs)), digits = 4),
  num(name = c("s3_gs_pool_se_sex", "s3_gs_pool_se_gender"),
      value = c(pg("gain_min_se", sg), pg("gain_min_se", gs)), digits = 4),
  num(name = "s3_gs_pool_n_se",
      value = pg("gain_min", gs) / pg("gain_min_se", gs), digits = 1),
  num(name = c("s3_gs_pool_sex_fem", "s3_gs_pool_sex_masc",
               "s3_gs_pool_gender_fem", "s3_gs_pool_gender_masc"),
      value = c(pl("auc_in_fem", sg), pl("auc_in_masc", sg),
                pl("auc_in_fem", gs), pl("auc_in_masc", gs))),
  num(name = c("s3_gs_pool_null_sex", "s3_gs_pool_null_gender"),
      value = c(pl("n_features_null", sg, "+ features, lambda.1se"),
                pl("n_features_null", gs, "+ features, lambda.1se")),
      digits = 0)
)

# Power bounds and the singer-level permutation tests of (a)
pw <- function(col, subset) {

  return(get1(d = power, col = col, subset = subset, rule = "lambda.min"))

}
pm <- function(col, subset, statistic) {

  return(get1(d = perm2, col = col, subset = subset, statistic = statistic))

}
five <- "lambda.min, mean of 5 assignments"
seed1 <- "lambda.min, seed 1 only (calibration vs. (d))"
obs5 <- e2_perm5[e2_perm5$b == 0, ]
null5 <- e2_perm5[e2_perm5$b > 0, ]
safe5 <- function(col, f) {

  return(c(f(null5[[col]][null5$subset == masc]),
           f(null5[[col]][null5$subset == fem])))

}
stopifnot(pw("auc", masc) > pw("perm5_q95", masc),
          pw("auc", fem) < pw("perm5_q95", fem),
          unique(perm2$B) == B_perm,
          pw("perm5_q95", masc) == pm("null_q95", masc, five),
          pw("perm5_q95", fem) == pm("null_q95", fem, five))
nums$gs_power <- rbind(
  num(name = c("s3_gs_se_masc", "s3_gs_se_fem", "s3_gs_upper_masc",
               "s3_gs_upper_fem", "s3_gs_perm5_sd_masc", "s3_gs_perm5_sd_fem",
               "s3_gs_upper5_masc", "s3_gs_upper5_fem", "s3_gs_q95_masc",
               "s3_gs_q95_fem", "s3_gs_q95_5_masc", "s3_gs_q95_5_fem"),
      value = c(pw("auc_se_fold", masc), pw("auc_se_fold", fem),
                pw("auc_upper95", masc), pw("auc_upper95", fem),
                pw("perm5_sd", masc), pw("perm5_sd", fem),
                pw("auc_upper95_perm5", masc), pw("auc_upper95_perm5", fem),
                pw("perm_q95", masc), pw("perm_q95", fem),
                pw("perm5_q95", masc), pw("perm5_q95", fem))),
  num(name = c("s3_gs_upper5_masc_2", "s3_gs_upper5_fem_2"),
      value = c(pw("auc_upper95_perm5", masc), pw("auc_upper95_perm5", fem)),
      digits = 2),
  num(name = c("s3_gs_singers_masc", "s3_gs_singers_fem"),
      value = c(pw("n_singers_minority", masc),
                pw("n_singers_minority", fem)),
      digits = 0),
  # Seed of the permutation over the 5 assignments (seed_perm_d5)
  num_seed(name = "s3_gs_perm5_seed", value = 20261009),
  num(name = c("s3_gs_p5_masc", "s3_gs_p5_fem", "s3_gs_p1_masc",
               "s3_gs_p1_fem", "s3_gs_p5_seed1_masc", "s3_gs_p5_seed1_fem"),
      value = c(pm("p_value", masc, five), pm("p_value", fem, five),
                pm("p_value", masc, "lambda.min"),
                pm("p_value", fem, "lambda.min"),
                pm("p_value", masc, seed1), pm("p_value", fem, seed1))),
  num(name = c("s3_gs_obs_null_masc", "s3_gs_obs_null_fem",
               "s3_gs_obs_one_class"),
      value = c(obs5$n_null_min[obs5$subset == masc],
                obs5$n_null_min[obs5$subset == fem], sum(obs5$n_one_class)),
      digits = 0),
  num(name = c("s3_gs_perm_null_masc", "s3_gs_perm_null_fem"),
      value = safe5("n_null_min", mean), digits = 1),
  num(name = c("s3_gs_perm_one_class_masc", "s3_gs_perm_one_class_fem"),
      value = safe5("n_one_class", mean), digits = 2),
  num(name = c("s3_gs_perm_one_class_max_masc", "s3_gs_perm_one_class_max_fem"),
      value = safe5("n_one_class", max), digits = 0)
)

# Table L: per-feature contrasts in SD units, bold for Holm p < 0.05 and a
# star for unadjusted p < 0.05
contrasts <- c("gender_add", "sex_add", "sex_int", "sex_int_masc",
               "interaction", "sex_within_textchar",
               "gender_within_singer_cl")
e3_feats <- sort(unique(e3$feature), method = "radix")
cols3 <- sapply(contrasts, function(con) {

  d <- e3[e3$contrast == con, ]
  d <- d[match(e3_feats, d$feature), ]
  est <- fmt_sgn(d$estimate, 2)
  paste0(ifelse(d$p_holm < 0.05, paste0("\\textbf{", est, "}"), est),
         ifelse(d$p < 0.05, "$^*$", ""))

})
write_rows(rows = paste0("    \\texttt{", gsub("_", "\\\\_", e3_feats),
                         "} & ", apply(cols3, 1, paste, collapse = " & "),
                         " \\\\"),
           name = "s3_gs_contrasts")

# Contrast estimates and p-values of one feature
e3e <- function(col, feature, contrast) {

  return(get1(d = e3, col = col, feature = feature, contrast = contrast))

}

# Setup of the contrasts: the within designs, from the known-singer arias
kn <- df[known, ]
kn$cell <- paste(kn$text_id, kn$Character, sep = "|")
dual <- function(g, x) tapply(x, g, function(v) length(unique(v)) == 2)
cells <- names(which(dual(kn$cell, kn$Sex)))
in_cell <- kn$cell %in% cells
cross <- (kn$Gender == "Masculine") != (kn$Sex == "Male")
fem_cell <- in_cell & kn$Gender == "Feminine"
masc_cell <- in_cell & kn$Gender == "Masculine"
in_singer <- kn$singer_id %in% names(which(dual(kn$singer_id, kn$Gender)))
e3_n <- function(con) max(e3$n[e3$contrast == con])
stopifnot(sum(in_cell) == e3_n("sex_within_textchar"),
          sum(fem_cell) == e3_n("sex_within_textchar_fem"),
          sum(masc_cell) == e3_n("sex_within_textchar_masc"),
          sum(in_singer) == e3_n("gender_within_singer_cl"),
          n_norome == e3_n("sex_int_norome"),
          !dual(kn$cell[in_cell], kn$passion[in_cell]))
n_feats3 <- length(e3_feats)
nums$gs_contrasts_setup <- num(
  name = c("s3_gs_n_feats", "s3_gs_n_feats_cs1", "s3_gs_n_singers",
           "s3_gs_n_cells", "s3_gs_n_cell_arias", "s3_gs_n_cell_cross",
           "s3_gs_n_cells_fem", "s3_gs_n_cell_arias_fem",
           "s3_gs_n_cell_men_fem", "s3_gs_n_cells_masc",
           "s3_gs_n_cell_arias_masc", "s3_gs_n_cell_women_masc",
           "s3_gs_n_dual_singers", "s3_gs_n_dual_singer_arias",
           "s3_gs_n_holm", "s3_gs_n_na_spe"),
  value = c(n_feats3, n_feats3 - 1, max(e3$n_singers), length(cells),
            sum(in_cell), sum(cross[in_cell]),
            length(unique(kn$cell[fem_cell])), sum(fem_cell),
            sum(fem_cell & kn$Sex == "Male"),
            length(unique(kn$cell[masc_cell])), sum(masc_cell),
            sum(masc_cell & kn$Sex == "Female"),
            length(unique(kn$singer_id[in_singer])), sum(in_singer),
            unique(e3$n_holm_family),
            n_known - e3e("n", "Spe_avg_abs_step_2.0", "gender_add")),
  digits = 0
)

# Reading of Table L: features significant per contrast, sign agreement of
# the within-singer and additive gender effects
e3c <- function(col, contrast) get1(d = e3_counts, col = col,
                                    contrast = contrast)
holm <- function(con) e3$feature[e3$contrast == con & e3$p_holm < 0.05]
raw <- function(con) e3$feature[e3$contrast == con & e3$p < 0.05]
g_feats <- c("IntervalsDiminishedDesc_Per", "LargestSemitonesDesc",
             "AverageDuration")
s_feats <- c("IntervalsDiminishedDesc_Per", "Spe_avg_abs_step_2.0",
             "SyllabicRatio", "AverageDuration")
nr_feats <- c("IntervallicKurtosis", "LargestSemitonesAll", "VoicePresence")
stopifnot(setequal(holm("gender_add"), g_feats),
          setequal(raw("sex_add"), s_feats), length(holm("sex_add")) == 0,
          identical(holm("interaction"), "SyllabicRatio"),
          setequal(holm("sex_int_norome"), nr_feats),
          length(holm("sex_within_textchar_masc")) == 0,
          length(holm("gender_within_singer_cl")) == 0,
          sum(kn$Gender == "Feminine" & kn$Sex == "Male" &
                !kn$City %in% "Rome") == s2("n_minority", "e", fem))
add <- e3[e3$contrast == "gender_add", ]
wsg <- e3[e3$contrast == "gender_within_singer_cl", ]
same_sign <- sign(wsg$estimate[match(add$feature, wsg$feature)]) ==
  sign(add$estimate)
big <- abs(add$estimate) >= 0.2

# Holm p-values quoted as m x 10^e, in math mode
num_sci <- function(name, value) {

  e <- floor(log10(value))
  out <- num(name = name, value = value, digits = 6)
  out$tex <- sprintf("%.1f \\times 10^{%d}", value / 10^e, e)
  return(out)

}
nums$gs_contrasts <- rbind(
  num(name = c("s3_gs_gender_raw", "s3_gs_gender_holm",
               "s3_gs_gender_holm_iid", "s3_gs_sex_raw"),
      value = c(e3c("raw_0.05", "gender_add"), e3c("holm_0.05", "gender_add"),
                e3c("holm_0.05", "gender_add_iid"),
                e3c("raw_0.05", "sex_add")),
      digits = 0),
  num_signed(name = paste0("s3_gs_gender_", c("dim_desc", "largest_desc",
                                           "avg_duration")),
          value = sapply(g_feats, e3e, col = "estimate",
                         contrast = "gender_add"),
          digits = 2),
  num_signed(name = paste0("s3_gs_sex_", c("dim_desc", "spe_2", "syllabic",
                                        "avg_duration")),
          value = sapply(s_feats, e3e, col = "estimate",
                         contrast = "sex_add"),
          digits = 2),
  num(name = "s3_gs_sex_expected", value = 0.05 * n_feats3, digits = 1),
  num_signed(name = c("s3_gs_syllabic_interaction", "s3_gs_syllabic_fem",
                   "s3_gs_syllabic_masc", "s3_gs_syllabic_fem_cells",
                   "s3_gs_syllabic_norome"),
          value = c(e3e("estimate", "SyllabicRatio", "interaction"),
                    e3e("estimate", "SyllabicRatio", "sex_int"),
                    e3e("estimate", "SyllabicRatio", "sex_int_masc"),
                    e3e("estimate", "SyllabicRatio",
                        "sex_within_textchar_fem"),
                    e3e("estimate", "SyllabicRatio", "sex_int_norome")),
          digits = 2),
  num_sci(name = c("s3_gs_syllabic_fem_holm", "s3_gs_syllabic_fem_cells_holm"),
          value = c(e3e("p_holm", "SyllabicRatio", "sex_int"),
                    e3e("p_holm", "SyllabicRatio",
                        "sex_within_textchar_fem"))),
  num(name = "s3_gs_syllabic_norome_holm",
      value = e3e("p_holm", "SyllabicRatio", "sex_int_norome")),
  num_signed(name = paste0("s3_gs_norome_", c("kurtosis", "largest_all",
                                           "voice_presence")),
          value = sapply(nr_feats, e3e, col = "estimate",
                         contrast = "sex_int_norome"),
          digits = 2),
  num_signed(name = "s3_gs_singer_highest_note",
          value = e3e("estimate", "HighestNoteIndex",
                      "gender_within_singer_cl"),
          digits = 2),
  num(name = "s3_gs_singer_highest_note_holm",
      value = e3e("p_holm", "HighestNoteIndex", "gender_within_singer_cl")),
  num(name = c("s3_gs_singer_same_sign", "s3_gs_singer_same_sign_big",
               "s3_gs_n_big"),
      value = c(sum(same_sign), sum(same_sign & big), sum(big)), digits = 0)
)

}

## S3.6 Coding of the singer's sex
{

e6 <- rr("E6_cv_summary.csv")
e6_runs <- rr("E6_cv_metrics.csv")
e6_single <- rr("E6_single_aria_singers.csv")
e6_cells <- rr("E6_cells.csv")
e6_con <- rr("E6_contrasts.csv")
s6 <- function(col, scenario, target, rule = "p_min") {

  return(get1(d = e6, col = col, scenario = scenario, target = target,
              rule = rule))

}
cell6 <- function(scenario, gender, sex) {

  return(get1(d = e6_cells, col = "n_arias", scenario = scenario,
              Gender = gender, Sex = sex))

}

# Setup: the coded sex is constant within singer; no one-class test folds
stopifnot(all(tapply(df$Sex[known], df$Singer[known],
                     function(s) length(unique(s))) == 1),
          e6$one_class_folds == 0)
nums$sex_setup <- num(
  name = c("s3_sex_n_single", "s3_sex_n_single_female",
           "s3_sex_n_single_male", "s3_sex_n_removed",
           "s3_sex_n_removed_masc_female", "s3_sex_n_removed_fem_male",
           "s3_sex_n_rep", "s3_sex_seed_min", "s3_sex_seed_max",
           "s3_sex_n_folds"),
  value = c(nrow(e6_single), sum(e6_single$Sex == "Female"),
            sum(e6_single$Sex == "Male"),
            s6("n", "S0", "sex_all") - s6("n", "S2", "sex_all"),
            cell6("S0", "Masculine", "Female") -
              cell6("S2", "Masculine", "Female"),
            cell6("S0", "Feminine", "Male") - cell6("S2", "Feminine", "Male"),
            length(unique(e6_runs$seed)), range(e6_runs$seed),
            sum(e6_runs$n_folds_auc[e6_runs$scenario == "S0" &
                                      e6_runs$target == "sex_all" &
                                      e6_runs$rule == "p_min"])),
  digits = 0
)

# Table M: classification of the singer's sex under the codings C0 (S0 of
# E6) and C1 (S2 of E6)
lab_target <- c(sex_in_masc = "Masculine roles", sex_in_fem = "Feminine roles",
                sex_all = "All arias")
lab_coding <- c(S0 = "C0", S2 = "C1")
coding_rows <- function(target) {

  d <- e6[e6$target == target & e6$rule == "p_min", ]
  d <- d[match(names(lab_coding), d$scenario), ]
  d1 <- e6[e6$target == target & e6$rule == "p_1se", ]
  d1 <- d1[match(names(lab_coding), d1$scenario), ]
  return(paste0("    ", c(lab_target[target], ""), " & ",
                lab_coding[d$scenario], " & ", fmt(d$n, 0), " (",
                d$n_female, " / ", d$n_male, "; ", d$n_singers, ") & ",
                fmt(d$auc_mean), " [", fmt(d$auc_min), ", ", fmt(d$auc_max),
                "] & ", d$null_folds, " & ", fmt(d1$auc_mean), " & ",
                d1$null_folds, " \\\\"))

}
write_rows(rows = c(coding_rows("sex_in_masc"), "    \\addlinespace",
                    coding_rows("sex_in_fem"), "    \\addlinespace",
                    coding_rows("sex_all")),
           name = "s3_sex_coding")

# Reading: largest move of the lambda_min AUCs (within masculine roles),
# range over repeats, and the additive contrasts of the nine key features,
# whose largest sex effect is the same feature under both codings
mins <- e6[e6$rule == "p_min", ]
move <- sapply(names(lab_target), function(t) {

  abs(s6("auc_mean", "S2", t) - s6("auc_mean", "S0", t))

})
top_sex <- function(scenario) {

  d <- e6_con[e6_con$scenario == scenario & e6_con$term == "sex_add", ]
  return(d[which.max(abs(d$estimate)), ])

}
g0 <- e6_con[e6_con$scenario == "S0" & e6_con$term == "gender_add", ]
g2 <- e6_con[e6_con$scenario == "S2" & e6_con$term == "gender_add", ]
stopifnot(names(which.max(move)) == "sex_in_masc",
          top_sex("S0")$feature == top_sex("S2")$feature,
          fmt(top_sex("S0")$estimate, 2) == fmt(top_sex("S2")$estimate, 2))
nums$sex_reading <- rbind(
  num(name = c("s3_sex_move_max", "s3_sex_range_max", "s3_sex_masc_c0",
               "s3_sex_masc_c1", "s3_sex_p_c0", "s3_sex_p_c1"),
      value = c(max(move), max(mins$auc_max - mins$auc_min),
                s6("auc_mean", "S0", "sex_in_masc"),
                s6("auc_mean", "S2", "sex_in_masc"), top_sex("S0")$p,
                top_sex("S2")$p)),
  num(name = "s3_sex_masc_c1_null",
      value = s6("null_folds", "S2", "sex_in_masc"), digits = 0),
  num(name = c("s3_sex_top_effect", "s3_sex_gender_move_max"),
      value = c(abs(top_sex("S0")$estimate),
                max(abs(g2$estimate[match(g0$feature, g2$feature)] -
                          g0$estimate))),
      digits = 2)
)

}

## S3.7 Missing values
{

e7 <- rr("E7_missing_features.csv")
e7_target <- rr("E7_missing_by_target.csv")
e7_sex <- rr("E7_missing_by_sex_within_gender.csv")
e7_splits <- rr("E7_filter_paper_splits.csv")
feats7 <- select_sop_features(df)
sop <- grep("^PartSop_", colnames(df), value = TRUE)
na_sop <- colSums(is.na(df[sop]))
sop_na <- names(na_sop)[na_sop > 0]
dyn_na <- grep("^PartSop_Dyn", sop_na, value = TRUE)
win_na <- grep("_win_", sop_na, value = TRUE)
study_na <- paste0("PartSop_", e7$feature)
st7 <- function(col, design) {

  return(get1(d = e7_sex, col = col, design = design))

}

# Setup: the columns with NA are the study features, further dynamics
# descriptors, and windowed chunk descriptors; each feature has the same
# fate in every recipe of the paper, no missing share in [2.5%, 10%], and
# only the feminine-role design passes the cell-size rule, without warnings
stopifnot(setequal(sop_na, c(study_na, dyn_na, win_na)),
          setequal(study_na, sop_na[sop_na %in% feats7]),
          tapply(e7_splits$kept, e7_splits$feature,
                 function(k) length(unique(k))) == 1,
          e7_splits$pct_na < 2.5 | e7_splits$pct_na > 10,
          identical(e7_sex$design[e7_sex$tested], "fem"),
          e7_sex$n_glm_warn[e7_sex$tested] == 0)
nums$na_setup <- num(
  name = c("s3_na_n_feats", "s3_na_n_feats_na", "s3_na_n_sop",
           "s3_na_n_sop_na", "s3_na_n_dyn_other", "s3_na_n_win",
           "s3_na_n_imputed", "s3_na_n_cells_fem"),
  value = c(length(feats7), nrow(e7), length(sop), length(sop_na),
            length(setdiff(dyn_na, study_na)), length(win_na),
            sum(e7$n_na[e7$recipe == "kNN-imputed"]),
            st7("n_cells", "fem_textchar")),
  digits = 0
)

# Table N: study features with missing values; features with identical
# missing sets share the tests by target, which need 5 arias per cell
by_feat <- e7_target[rep(seq_len(nrow(e7_target)),
                         lengths(strsplit(e7_target$feature, " = "))), ]
by_feat$feature <- unlist(strsplit(e7_target$feature, " = "))
d <- by_feat[match(e7$feature, by_feat$feature), ]
treat <- ifelse(e7$recipe == "kNN-imputed", "imputed",
                ifelse(grepl("^removed", e7$recipe),
                       "removed, $>$5\\pct\\", NA))
stopifnot(!anyNA(treat))
write_rows(rows = paste0("    \\texttt{", gsub("_", "\\\\_", e7$feature),
                         "} & ", fmt(e7$n_na, 0), " & ", fmt(e7$pct_na, 2),
                         " & ", fmt(d$pct_na_fem, 1), " & ",
                         fmt(d$pct_na_masc, 1), " & ", fmt_p(d$p_gender),
                         " & ", treat, " (",
                         ifelse(e7$in_final_cs1, "yes", "no"), ") \\\\"),
           name = "s3_na")

# Reading: the arias with DynMean observed, by production, and the aria
# that misses Spe_avg_abs_step_2.0, with the size of its soprano part
obs <- !is.na(df$PartSop_DynMean)
prods <- sort(table(df$production[obs]), decreasing = TRUE)
spe <- which(is.na(df$PartSop_Spe_avg_abs_step_2.0))
stopifnot(identical(obs, !is.na(df$PartSop_DynMean_weighted)),
          names(prods)[1] == "Leonardo Vinci|Art|1730|Rome",
          length(spe) == 1, df$Character[spe] == "Didone",
          df$Year[spe] == 1769, df$City[spe] == "Venice")
tg <- function(col) e7_target[[col]]
nums$na_reading <- rbind(
  num(name = c("s3_na_n_obs", "s3_na_n_obs_fem", "s3_na_n_obs_masc",
               "s3_na_n_obs_female", "s3_na_n_obs_male", "s3_na_n_prods",
               "s3_na_n_prod_top", "s3_na_fem_obs_male",
               "s3_na_fem_obs_male_rome", "s3_na_fem_obs_female"),
      value = c(tg("n_obs"), tg("n_obs_fem"), tg("n_obs_masc"),
                tg("n_obs_female"), tg("n_obs_male"), length(prods),
                prods[[1]], st7("n_obs_male", "fem"),
                st7("n_obs_male", "fem") - st7("n_obs_male", "fem_norome"),
                st7("n_obs_female", "fem")),
      digits = 0),
  num(name = c("s3_na_p_sex", "s3_na_lpm_p", "s3_na_logit_p"),
      value = c(tg("p_sex"), st7("lpm_p", "fem"), st7("logit_p", "fem"))),
  num(name = "s3_na_lpm_pts", value = st7("lpm_pts", "fem"), digits = 1),
  num(name = "s3_na_logit_est", value = st7("logit_est", "fem"), digits = 2),
  num(name = c("s3_na_spe_notes", "s3_na_spe_sop_na"),
      value = c(df$PartSop_Notes[spe], sum(is.na(df[spe, sop]))),
      digits = 0),
  num(name = "s3_na_spe_pctile",
      value = 100 * mean(df$PartSop_Notes <= df$PartSop_Notes[spe],
                         na.rm = TRUE),
      digits = 1)
)

}

## Write the macros
{

numbers <- bind_rows(nums)
write.csv(numbers, file = "paper_numbers.csv", row.names = FALSE)
write_paper_macros(numbers = numbers, file = "paper_numbers.tex")
cat(nrow(numbers), "numbers written to paper_numbers.tex\n")

# Copy the outputs to the paper repository
if (length(args) > 0) {

  stopifnot(dir.exists(args[1]))
  file.copy(from = c("paper_numbers.tex", "paper_numbers.csv"), to = args[1],
            overwrite = TRUE)
  dir.create(file.path(args[1], "paper_tables"), showWarnings = FALSE)
  file.copy(from = list.files("paper_tables", full.names = TRUE),
            to = file.path(args[1], "paper_tables"), overwrite = TRUE)
  cat("Copied to", args[1], "\n")

}

}
