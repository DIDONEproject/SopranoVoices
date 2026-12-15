
# E7_missingness.R: how many feature values are missing, why, and how the
# preprocessing treats them (Reviewer #4, last paragraph), on the 2026-11-21
# musif extraction (1,899 in-scope arias, 73 study features).
#
#   1. Missingness among the 73 study features and among the 460 PartSop_
#      columns of the in-scope data; fate of each incomplete feature in the
#      recipe (removed by the > 5% filter or kNN-imputed).
#   2. Test rule: a test of missingness by group is run only if every cell of
#      its 2 x 2 table holds at least n_min = 5 arias. A feature with fewer
#      than n_min missing (or observed) arias fails the rule in every test,
#      so its minority arias are listed instead.
#   3. Association of missingness with character gender and singer sex
#      (chi-square), and singer-clustered tests on the singer's sex within
#      each character gender, also without the Rome productions and within
#      the dual-sex text x character cells of feminine roles: the marginal
#      sex comparison is confounded by gender, since men mostly premiered
#      masculine roles. Features with identical missing sets are tested once.
#   4. The 5% filter: fate of every incomplete feature in the recipes of
#      case_studies.qmd, and, for the features whose missing share lies
#      within a factor 2 of the threshold, how often the fate flips in
#      training subsamples.
#
# The previous version studied the nested missingness of the speed (Spe) and
# acceleration (Acc) descriptors at steps 2, 4, and 8 (the phrase-length
# mechanism, its proxies, and the length counts of the superseded
# dataset_def2.csv). The new extraction no longer computes Acc at any step
# nor Spe at steps 4 and 8, so only Spe_avg_abs_step_2.0 is left of them.
#
# Run from the repository root: Rscript revision/E7_missingness.R

source("revision/helpers.R")
t0 <- Sys.time()
dir.create("revision/results", showWarnings = FALSE)

## Missingness tables
{

df_all <- load_corpus()
feats <- select_sop_features(df_all)
stopifnot(length(feats) == 73)

# Study features with any NA
na_n <- colSums(is.na(df_all[feats]))
miss <- arrange(filter(tibble(feature = names(na_n), n_na = unname(na_n),
                              pct_na = 100 * n_na / nrow(df_all)),
                       n_na > 0),
                desc(n_na))
miss_cols <- miss$feature

# Fate in the recipe prepped on all arias (Case study 1): step 3 is
# step_filter_missing(), step 4 step_impute_knn(); the final baked columns
# tell which imputed features survive the correlation filter
prep_cs1 <- prep(preprocess_recipe(data = select(mutate(df_all, y = Gender),
                                                 all_of(feats), y)))
stopifnot(class(prep_cs1$steps[[3]])[1] == "step_filter_missing",
          class(prep_cs1$steps[[4]])[1] == "step_impute_knn")
removed_filter <- tidy(prep_cs1, number = 3)$terms
removed_before <- c(tidy(prep_cs1, number = 1)$terms,
                    tidy(prep_cs1, number = 2)$terms)
baked_cols <- setdiff(colnames(bake(prep_cs1, new_data = NULL)), "y")
miss <- mutate(miss,
               recipe = ifelse(feature %in% removed_before, "removed (zv/nzv)",
                               ifelse(feature %in% removed_filter,
                                      "removed (> 5% missing)", "kNN-imputed")),
               in_final_cs1 = feature %in% baked_cols)
stopifnot(all(removed_filter %in% miss$feature))

# Missingness in each case-study sample of case_studies.qmd: all arias
# (Case study 1) and the arias with a known singer (Case study 2)
cs <- list(cs1 = rep(TRUE, nrow(df_all)), cs2 = !is.na(df_all$Sex))
for (s in names(cs)) {

  miss[[paste0("pct_na_", s)]] <- 100 *
    colMeans(is.na(df_all[cs[[s]], miss_cols, drop = FALSE]))

}
miss <- mutate(miss, feature = sub("^PartSop_", "", feature))
write.csv(miss, "revision/results/E7_missing_features.csv",
          row.names = FALSE)
print(as.data.frame(miss), digits = 3)
message("E7: case-study sizes: ",
        paste(names(cs), sapply(cs, sum), sep = " = ", collapse = ", "))

# Context: all PartSop_ columns of the in-scope data with any NA, grouped
# into families by name (first matching pattern; other columns stand alone)
sop <- grep("^PartSop_", colnames(df_all), value = TRUE)
stopifnot(length(sop) == 456)
na_sop <- colSums(is.na(df_all[sop]))
sop_na <- names(na_sop)[na_sop > 0]
fam_re <- c("windowed chunk descriptors (_win_)" = "_win_",
            "dynamics (Dyn*)" = "^PartSop_Dyn",
            "scale degrees (Degree*)" = "^PartSop_Degree")
fam <- sapply(sop_na, function(v) {

  hit <- names(fam_re)[sapply(fam_re, grepl, x = v)]
  if (length(hit) > 0) hit[1] else sub("^PartSop_", "", v)

})
fam_tab <- bind_rows(lapply(unique(fam), function(f) {

  v <- sop_na[fam == f]
  tibble(family = f, n_cols = length(v), n_study = sum(v %in% feats),
         min_na = min(na_sop[v]), max_na = max(na_sop[v]),
         n_arias = sum(rowSums(is.na(df_all[v])) > 0))

}))
print(as.data.frame(fam_tab))
message("E7: PartSop_ columns with any NA: ", length(sop_na), " of ",
        length(sop), "; with > 5% NA: ", sum(na_sop > 0.05 * nrow(df_all)))

}

## Features too sparse to test
{

# Test rule of the association section: every cell of the 2 x 2 table of
# missingness by group must hold at least n_min arias. A tuning choice: the
# classical minimum cell size of the chi-square approximation, also applied
# to the singer-clustered fits, whose sandwich SEs are unreliable with a
# handful of events
n_min <- 5
n_obs <- nrow(df_all) - miss$n_na
sparse <- miss_cols[pmin(miss$n_na, n_obs) < n_min]

# Minority arias (missing, or observed if fewer) of each sparse feature,
# with the size of their soprano part. For Spe_avg_abs_step_S, musif's
# melody handler (DIDONEproject/musif, main branch, read 2026-10-08;
# unconfirmed for the musif version of this extraction) splits the soprano
# line at rests, resamples each segment every S quarter lengths, and leaves
# the feature undefined when no segment holds two samples, i.e., when no
# rest-free segment is 1.5 S quarter lengths long
stopifnot("PartSop_Notes" %in% colnames(df_all))
sparse_tab <- bind_rows(lapply(sparse, function(v) {

  m <- is.na(df_all[[v]])
  i <- which(if (sum(m) < n_min) m else !m)
  notes <- df_all$PartSop_Notes[i]
  tibble(feature = sub("^PartSop_", "", v),
         minority = if (sum(m) < n_min) "missing" else "observed",
         AriaId = as.character(df_all$AriaId[i]),
         AriaLabel = as.character(df_all$AriaLabel[i]),
         Composer = as.character(df_all$Composer[i]), Year = df_all$Year[i],
         City = as.character(df_all$City[i]),
         Character = as.character(df_all$Character[i]),
         Gender = as.character(df_all$Gender[i]),
         Singer = as.character(df_all$Singer[i]), notes = notes,
         notes_pctile = sapply(notes, function(x) {

           100 * mean(df_all$PartSop_Notes <= x, na.rm = TRUE)

         }),
         n_sop_na = rowSums(is.na(df_all[i, sop, drop = FALSE])))

}))
print(as.data.frame(sparse_tab), digits = 3)
message("E7: features below the test rule (n_min = ", n_min, "): ",
        ifelse(length(sparse) > 0,
               paste(sub("^PartSop_", "", sparse), collapse = ", "), "none"))

}

## Missingness vs. the targets
{

# Testable features, those with identical missing sets (e.g., DynMean and
# DynMean_weighted) joined under one label and tested once
tested <- setdiff(miss_cols, sparse)
pat <- as.character(sapply(tested, function(v) {

  paste(which(is.na(df_all[[v]])), collapse = ",")

}))
sets <- split(tested, factor(pat, levels = unique(pat)))
names(sets) <- sapply(sets, function(v) {

  paste(sub("^PartSop_", "", v), collapse = " = ")

})

# Chi-square p-value of missingness m by group g, NA if the test rule fails
chisq_rule <- function(m, g) {

  tab <- table(m, g)
  if (all(dim(tab) == 2) && all(tab >= n_min)) chisq.test(tab)$p.value else NA

}

# Observed counts and missing shares by gender, by sex, and by gender x sex
known <- !is.na(df_all$Sex)
grp <- list(fem = df_all$Gender == "Feminine",
            masc = df_all$Gender == "Masculine",
            female = df_all$Sex %in% "Female", male = df_all$Sex %in% "Male")
grp <- c(grp, FemFemale = list(grp$fem & grp$female),
         FemMale = list(grp$fem & grp$male),
         MascFemale = list(grp$masc & grp$female),
         MascMale = list(grp$masc & grp$male))
target_tab <- bind_rows(lapply(names(sets), function(s) {

  m <- is.na(df_all[[sets[[s]][1]]])
  n_obs_g <- setNames(sapply(grp, function(g) sum(!m[g])),
                      paste0("n_obs_", names(grp)))
  pct_g <- setNames(sapply(grp, function(g) 100 * mean(m[g])),
                    paste0("pct_na_", names(grp)))
  bind_cols(tibble(feature = s, n_na = sum(m), n_obs = sum(!m)),
            as_tibble_row(n_obs_g), as_tibble_row(pct_g),
            tibble(p_gender = chisq_rule(m, df_all$Gender),
                   p_sex = chisq_rule(m[known], df_all$Sex[known])))

}))
write.csv(target_tab, "revision/results/E7_missing_by_target.csv",
          row.names = FALSE)
print(as.data.frame(target_tab), digits = 3)

# Missingness on the singer's sex within character gender, on the arias with
# a known singer: within each gender, within each gender without the Rome
# productions (women were banned from the Roman stage; unknown cities kept),
# and within the dual-sex text x character cells of feminine roles (cell
# fixed effects). Logistic regression (log-odds ratio of SexMale) and linear
# probability model (difference in percentage points, the within-cell
# difference with cell fixed effects), both with singer-clustered SEs
# (sandwich::vcovCL, HC1) and t with G - 1 df (G = singers in the fit), as
# in E3. glm() warnings (separated cell fixed effects) are counted. Designs
# failing the test rule keep their counts and get NA estimates
kn <- df_all[known, ]
kn$text_char <- paste(kn$text_id, kn$Character, sep = "|")
dual_tc <- names(which(tapply(kn$Sex, kn$text_char,
                              function(x) length(unique(x)) == 2)))
fem <- kn$Gender == "Feminine"
masc <- kn$Gender == "Masculine"
no_rome <- !(kn$City %in% "Rome")
sex_designs <- list(fem = fem, fem_norome = fem & no_rome,
                    fem_textchar = fem & kn$text_char %in% dual_tc,
                    masc = masc, masc_norome = masc & no_rome)
sex_tab <- bind_rows(lapply(names(sets), function(s) {

  bind_rows(lapply(names(sex_designs), function(ds) {

    d <- kn[sex_designs[[ds]], ]
    d$m <- as.numeric(is.na(d[[sets[[s]][1]]]))
    tab <- table(d$m, d$Sex)
    run <- all(dim(tab) == 2) && all(tab >= n_min)
    G <- length(unique(d$singer_id))
    est <- tibble(lpm_pts = NA_real_, lpm_se_pts = NA_real_, lpm_p = NA_real_,
                  logit_est = NA_real_, logit_se = NA_real_,
                  logit_p = NA_real_, n_glm_warn = NA_integer_)
    if (run) {

      rhs <- if (ds == "fem_textchar") "Sex + factor(text_char)" else "Sex"
      n_warn <- 0L
      fit_log <- withCallingHandlers(glm(as.formula(paste("m ~", rhs)),
                                         family = binomial, data = d),
                                     warning = function(w) {

                                       n_warn <<- n_warn + 1L
                                       invokeRestart("muffleWarning")

                                     })
      fit_lpm <- lm(as.formula(paste("m ~", rhs)), data = d)
      se_log <- sqrt(sandwich::vcovCL(fit_log, cluster = d$singer_id,
                                      type = "HC1")["SexMale", "SexMale"])
      se_lpm <- sqrt(sandwich::vcovCL(fit_lpm, cluster = d$singer_id,
                                      type = "HC1")["SexMale", "SexMale"])
      b_log <- unname(coef(fit_log)["SexMale"])
      b_lpm <- unname(coef(fit_lpm)["SexMale"])
      est <- tibble(lpm_pts = 100 * b_lpm, lpm_se_pts = 100 * se_lpm,
                    lpm_p = 2 * pt(-abs(b_lpm / se_lpm), df = G - 1),
                    logit_est = b_log, logit_se = se_log,
                    logit_p = 2 * pt(-abs(b_log / se_log), df = G - 1),
                    n_glm_warn = n_warn)

    }
    bind_cols(tibble(feature = s, design = ds, n = nrow(d),
                     n_female = sum(d$Sex == "Female"),
                     n_male = sum(d$Sex == "Male"),
                     n_obs_female = sum(d$m[d$Sex == "Female"] == 0),
                     n_obs_male = sum(d$m[d$Sex == "Male"] == 0),
                     n_singers = G,
                     n_male_singers = length(unique(d$singer_id[d$Sex ==
                                                                  "Male"])),
                     n_cells = if (ds == "fem_textchar")
                       length(unique(d$text_char)) else NA_integer_,
                     pct_female = 100 * mean(d$m[d$Sex == "Female"]),
                     pct_male = 100 * mean(d$m[d$Sex == "Male"]),
                     tested = run),
              est)

  }))

}))
write.csv(sex_tab, "revision/results/E7_missing_by_sex_within_gender.csv",
          row.names = FALSE)
print(as.data.frame(sex_tab), digits = 3)
message("E7: tests skipped by the n_min rule: ",
        sum(is.na(target_tab$p_gender)) + sum(is.na(target_tab$p_sex)),
        " of ", 2 * nrow(target_tab), " chi-square, ", sum(!sex_tab$tested),
        " of ", nrow(sex_tab), " within-gender designs")

}

## The 5% filter
{

# Which of cols the recipe's own filter step, at the recipe's threshold,
# keeps in d
filter_keeps <- function(d, cols) {

  rec <- step_filter_missing(recipe(~ ., data = d[cols]), all_predictors(),
                             threshold = 0.05)
  cols %in% names(bake(prep(rec), new_data = NULL))

}

# Fate of every incomplete feature in the recipes of case_studies.qmd: Case
# study 1 on all arias and on the training part of its seed-123 70/30 split
# stratified by gender, and Case study 2 on all its arias
set.seed(123)
tr1 <- training(initial_split(mutate(df_all, y = Gender), prop = 0.70,
                              strata = y))
samples <- list(cs1_full = df_all, cs1_train_seed123 = tr1,
                cs2_full = df_all[cs$cs2, ])
paper <- bind_rows(lapply(names(samples), function(s) {

  d <- samples[[s]]
  tibble(feature = miss$feature, sample = s, n = nrow(d),
         pct_na = 100 * unname(colMeans(is.na(d[miss_cols]))),
         kept = filter_keeps(d, miss_cols))

}))
stopifnot(all(paper$kept == (paper$pct_na <= 5)))
write.csv(paper, "revision/results/E7_filter_paper_splits.csv",
          row.names = FALSE)
print(as.data.frame(paper), digits = 3)
same_fate <- all(tapply(paper$kept, paper$feature,
                        function(x) length(unique(x)) == 1))

# Features near the threshold: missing share, on either case study, within a
# factor 2 of 5%. A tuning choice: the band is far wider than the sampling
# sd of the share in a 70% subsample of Case study 1 at 5% (sd_70, below),
# so that it also covers the grouped folds and gender subsets, whose shares
# vary more
band <- c(2.5, 10)
n_tr <- nrow(tr1)
sd_70 <- 100 * sqrt(0.05 * 0.95 / n_tr * (nrow(df_all) - n_tr) /
                      (nrow(df_all) - 1))
in_band <- function(p) p >= band[1] & p <= band[2]
near <- miss_cols[in_band(miss$pct_na_cs1) | in_band(miss$pct_na_cs2)]
message("E7: features with a missing share in [", band[1], "%, ", band[2],
        "%]: ", length(near), " (sd of the share of a 70% subsample at 5%: ",
        sprintf("%.2f", sd_70), " points)")

# Fate of the near features in 50 stratified 70% subsamples of Case study 1,
# as the qmd split (seed 1), and in the training sets of 10-fold grouped CV
# by characters (Case study 1, within gender) and by singers (Case study 2).
# Written with its header only when no feature is near the threshold
flip_out <- tibble(feature = character(), design = character(),
                   b = integer(), pct_na = numeric(), kept = logical())
if (length(near) > 0) {

  set.seed(1)
  d_cs1 <- mutate(df_all, y = Gender)
  sub_rand <- lapply(seq_len(50), function(b) {

    list(design = "cs1_random70_seed1", b = b,
         d = training(initial_split(d_cs1, prop = 0.70, strata = y))[near])

  })
  fold_ch <- group_folds(df_all$Character, k = 10, strata = df_all$Gender,
                         seed = 1)
  d2 <- df_all[cs$cs2, ]
  fold_si <- group_folds(d2$singer_id, k = 10, seed = 1)
  sub_ch <- lapply(1:10, function(f) {

    list(design = "cs1_character_fold", b = f,
         d = df_all[fold_ch != f, near, drop = FALSE])

  })
  sub_si <- lapply(1:10, function(f) {

    list(design = "cs2_singer_fold", b = f,
         d = d2[fold_si != f, near, drop = FALSE])

  })
  flip_out <- bind_rows(flip_out,
                        lapply(c(sub_rand, sub_ch, sub_si), function(x) {

                          tibble(feature = sub("^PartSop_", "", near),
                                 design = x$design, b = x$b,
                                 pct_na = 100 *
                                   unname(colMeans(is.na(x$d[near]))),
                                 kept = filter_keeps(x$d, near))

                        }))
  stopifnot(all(flip_out$kept == (flip_out$pct_na <= 5)))

}
write.csv(flip_out, "revision/results/E7_filter_flip.csv", row.names = FALSE)
flip_sum <- summarise(group_by(flip_out, feature, design), n_kept = sum(kept),
                      n_sets = n(), .groups = "drop")
print(as.data.frame(flip_sum))

}

## Report
{

fmt_p <- function(p) {

  ifelse(is.na(p), "--", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))

}
fmt_na <- function(x, fmt) ifelse(is.na(x), "--", sprintf(fmt, x))
miss_md <- with(miss,
                sprintf("| %s | %d | %.2f | %.2f | %.2f | %s | %s |",
                        feature, n_na, pct_na, pct_na_cs1, pct_na_cs2,
                        recipe, ifelse(in_final_cs1, "yes", "no")))
fam_md <- with(fam_tab,
               sprintf("| %s | %d | %d | %s | %d |", family, n_cols, n_study,
                       ifelse(min_na == max_na, as.character(min_na),
                              paste0(min_na, "--", max_na)),
                       n_arias))
sparse_md <- with(sparse_tab,
                  sprintf(paste0("| %s | %s | %s (%s) | %s, %s, %s | %s (%s) ",
                                 "| %s | %d (%.1f) | %d |"),
                          feature, minority, AriaId, AriaLabel, Composer,
                          Year, City, Character, Gender, Singer, notes,
                          notes_pctile, n_sop_na))
fmt_tgt <- paste0("| %s | %d | %.1f (%d) / %.1f (%d); %s | ",
                  "%.1f (%d) / %.1f (%d); %s | %d / %d / %d / %d |")
tgt_md <- with(target_tab,
               sprintf(fmt_tgt, feature, n_obs, pct_na_fem, n_obs_fem,
                       pct_na_masc, n_obs_masc, fmt_p(p_gender),
                       pct_na_female, n_obs_female, pct_na_male, n_obs_male,
                       fmt_p(p_sex), n_obs_FemFemale, n_obs_FemMale,
                       n_obs_MascFemale, n_obs_MascMale))
fmt_sex <- paste0("| %s | %s | %d (%d) | %d | %d / %d | %.1f / %.1f | ",
                  "%s (%s; %s) | %s (%s; %s) |")
sex_md <- with(sex_tab,
               sprintf(fmt_sex, feature, design, n, n_male, n_singers,
                       n_obs_female, n_obs_male, pct_female, pct_male,
                       fmt_na(lpm_pts, "%+.1f"), fmt_na(lpm_se_pts, "%.1f"),
                       fmt_p(lpm_p), fmt_na(logit_est, "%+.2f"),
                       fmt_na(logit_se, "%.2f"), fmt_p(logit_p)))
paper_md <- with(paper, sprintf("| %s | %s | %d | %.2f | %s |", feature,
                                sample, n, pct_na,
                                ifelse(kept, "kept", "removed")))

# Filter flips, or why there are none
if (nrow(flip_out) > 0) {

  flip_txt <- paste0("Near the threshold (missing share in [", band[1], "%, ",
                     band[2], "%] on either case study), the fate in ",
                     "training sets is: ",
                     paste(with(flip_sum,
                                sprintf("%s kept in %d/%d %s", feature,
                                        n_kept, n_sets, design)),
                           collapse = "; "), ".")

} else {

  flip_txt <- paste0("No incomplete feature has a missing share in [",
                     band[1], "%, ", band[2], "%] on either case study (",
                     paste(sprintf("%s %.2f%% / %.2f%%", miss$feature,
                                   miss$pct_na_cs1, miss$pct_na_cs2),
                           collapse = "; "),
                     "; the sd of the share of a 70% training subsample at ",
                     "5% is ", sprintf("%.2f", sd_70), " points), so the ",
                     "subsample analysis is not run and E7_filter_flip.csv ",
                     "holds its header only.")

}

# One sentence per tested missing set: who has the minority outcome
set_txt <- sapply(seq_len(nrow(target_tab)), function(j) {

  tt <- target_tab[j, ]
  m <- is.na(df_all[[sets[[tt$feature]][1]]])
  minor <- if (sum(m) < sum(!m)) m else !m
  prods <- sort(table(df_all$production[minor]), decreasing = TRUE)
  st <- function(ds, col) sex_tab[[col]][sex_tab$feature == tt$feature &
                                           sex_tab$design == ds]
  rome_m <- st("fem", "n_obs_male") - st("fem_norome", "n_obs_male")
  ds_run <- sex_tab$design[sex_tab$feature == tt$feature & sex_tab$tested]
  fmt_ds <- "%s: LPM %+.1f points, p %s; logit %+.2f, p %s"
  removed <- all(!paper$kept[paper$feature %in%
                               sub("^PartSop_", "", sets[[tt$feature]])])
  paste0("* ", tt$feature, ": observed in ", tt$n_obs, " arias (",
         tt$n_obs_fem, " feminine-role, ", tt$n_obs_masc,
         " masculine-role; chi-square p ", fmt_p(tt$p_gender),
         "; female / male singers ", tt$n_obs_female, " / ", tt$n_obs_male,
         ", p ", fmt_p(tt$p_sex), "). The ", sum(minor), " ",
         ifelse(sum(m) < sum(!m), "missing", "observed"), " arias come from ",
         length(prods), " productions, the largest ", names(prods)[1],
         " (", prods[[1]], "). Within feminine roles, ", tt$n_obs_FemMale,
         " observed arias were premiered by men (", rome_m, " of them in ",
         "Rome) and ", tt$n_obs_FemFemale, " by women. Singer-clustered ",
         "tests pass the n_min rule in ", length(ds_run), " of the ",
         length(sex_designs), " designs",
         ifelse(length(ds_run) > 0,
                paste0(" (",
                       paste(sprintf(fmt_ds, ds_run,
                                     sapply(ds_run, st, col = "lpm_pts"),
                                     fmt_p(sapply(ds_run, st, col = "lpm_p")),
                                     sapply(ds_run, st, col = "logit_est"),
                                     fmt_p(sapply(ds_run, st,
                                                  col = "logit_p"))),
                             collapse = "; "), ")"), ""),
         ". ",
         switch(removed + 1,
                paste0("The feature is kept by the filter in some recipe of ",
                       "the paper, so this association reaches the models ",
                       "through the imputed values."),
                paste0("The 5% filter removes it in every recipe of the ",
                       "paper, so it enters no model and its missingness ",
                       "cannot reach the classifiers.")))

})
n_rm <- sum(miss$recipe == "removed (> 5% missing)")
n_imp <- sum(miss$recipe == "kNN-imputed")
tot_imp <- sum(miss$n_na[miss$recipe == "kNN-imputed"])
rm_txt <- with(filter(miss, recipe == "removed (> 5% missing)"),
               paste(sprintf("%s, %.1f%% missing, observed in %d arias",
                             feature, pct_na, nrow(df_all) - n_na),
                     collapse = "; "))
imp_txt <- with(filter(miss, recipe == "kNN-imputed"),
                paste(sprintf("%s, %d value%s", feature, n_na,
                              ifelse(n_na == 1, "", "s")),
                      collapse = "; "))

md <- c("# E7: missing feature values",
        "",
        paste0("Of the ", length(feats), " study features, ", nrow(miss),
               " have missing values (all arias, n = ", nrow(df_all),
               "; Case study 2, n = ", sum(cs$cs2), ")."),
        "",
        paste0("| Feature | n NA | % NA | % CS1 | % CS2 | Recipe (CS1) | ",
               "In final CS1 set |"),
        "|---|---|---|---|---|---|---|",
        miss_md,
        "",
        paste0("Among all ", length(sop), " PartSop_ columns of the in-scope ",
               "data, ", length(sop_na), " have missing values, ",
               sum(na_sop > 0.05 * nrow(df_all)), " of them more than 5%:"),
        "",
        "| Family | Columns | Study features | NA per column | Arias with NA |",
        "|---|---|---|---|---|",
        fam_md,
        "",
        paste0("Test rule (tuning choice): a test of missingness by group ",
               "is run only if every cell of its 2 x 2 table holds at least ",
               n_min, " arias. Features with fewer than ", n_min,
               " missing (or observed) arias fail it everywhere and are ",
               "listed instead (notes: size of the soprano part, with its ",
               "percentile in the corpus; PartSop_ NA: columns missing in ",
               "that aria):"),
        "",
        paste0("| Feature | Minority | Aria | Production | Character | ",
               "Singer | Notes (pctile) | PartSop_ NA |"),
        "|---|---|---|---|---|---|---|---|",
        sparse_md,
        "",
        paste0("Missingness vs. the targets, features with identical missing ",
               "sets joined (% missing (n observed); chi-square p; -- = not ",
               "tested). Last column: observed arias in the cells ",
               "FemFemale / FemMale / MascFemale / MascMale:"),
        "",
        paste0("| Feature | n obs. | Fem. / Masc. roles | ",
               "Female / Male singers | Observed by cell |"),
        "|---|---|---|---|---|",
        tgt_md,
        "",
        paste0("Missingness on the singer's sex within character gender ",
               "(known-singer arias; ",
               unique(sex_tab$n_cells[!is.na(sex_tab$n_cells)]),
               " dual-sex text x character cells of feminine roles for ",
               "fem_textchar, with cell fixed effects). Linear probability ",
               "(difference in points, male minus female) and logistic ",
               "(log-odds ratio) models, singer-clustered SEs (HC1), t with ",
               "G - 1 df; -- = not tested (n_min rule); glm() warnings ",
               "(separated cell effects) in the tested fits: ",
               sum(sex_tab$n_glm_warn, na.rm = TRUE), "."),
        "",
        paste0("| Feature | Design | n (men) | Singers | Observed women / men ",
               "| % NA women / men | LPM pts (SE; p) | Logit (SE; p) |"),
        "|---|---|---|---|---|---|---|---|",
        sex_md,
        "",
        paste0("The 5% filter in the recipes of case_studies.qmd (CS1 on all ",
               "arias and on the training part of the seed-123 split, CS2 on ",
               "all arias):"),
        "",
        "| Feature | Sample | n | % NA | Filter |",
        "|---|---|---|---|---|",
        paper_md,
        "",
        "Conclusions:",
        "",
        paste0("* Missingness is confined to ", nrow(miss), " of the ",
               length(feats), " study features. Removed by the 5% filter: ",
               n_rm, " (", rm_txt, "); kNN-imputed: ", n_imp, " (",
               imp_txt, "; ", tot_imp, " value",
               ifelse(tot_imp == 1, "", "s"), " in total). ",
               switch(same_fate + 1,
                      paste0("The fates differ across the recipes of the ",
                             "paper (table above). "),
                      paste0("Each feature has the same fate in every ",
                             "recipe of the paper. ")),
               flip_txt),
        set_txt,
        paste0("* Methods paragraph (draft): \"Of the ", length(feats),
               " features, ", nrow(miss), " had missing values. The 5% ",
               "filter removed ", n_rm, " of them (", rm_txt, "), and ",
               "k-nearest-neighbor imputation (k = 5) filled the remaining ",
               n_imp, " (", imp_txt, ").\""))
writeLines(md, "revision/results/E7_summary.md")
cat(md, sep = "\n")
message("E7 done in ", round(difftime(Sys.time(), t0, units = "secs")), " s")

}
