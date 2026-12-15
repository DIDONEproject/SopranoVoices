
# E2_disentangle.R: separate the singer's sex from the character's gender on
# the arias with a known singer (Reviewer #1 key area 2; Reviewer #2 major
# comments 2 and 4; Reviewer #4 on Case studies 2 and 3), and check
# Reviewer #2's expected-accuracy argument (E9).
#
# (a) Sex within masculine roles and within feminine roles (Reviewer #4).
# (b) Gender within female singers and within male singers: reverse controls
#     sharing the minority cells of (a), hence power-matched by construction.
# (c) Pooled conditional models with the stratum indicator unpenalized:
#     Sex ~ Gender + features vs. Sex ~ Gender, Gender ~ Sex + features vs.
#     Gender ~ Sex.
# (d) Singer-level permutation test for (a).
# (e) Sensitivity of (a) to excluding the Rome productions.
# (f) E9: Reviewer #2's arithmetic with the updated corpus, and the Case
#     study 1 out-of-fold gender accuracy within each Gender x Sex cell.
# (g) Power of (a): singer-clustered SE, upper bounds, minority singers.
#
# Run from the repository root: Rscript revision/E2_disentangle.R
# Outputs: revision/results/E2_*.csv and revision/results/E2_summary.md

source("revision/helpers.R")
dir.create("revision/results", showWarnings = FALSE)
t_start <- Sys.time()
timings <- c()
mins_since <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "mins"))

## Setup
{

df_all <- load_corpus()
feats <- select_sop_features(df_all)
stopifnot(length(feats) == 73)

# Arias with a known singer. Cross-cast: the singer's sex differs from the
# character's gender.
k <- mutate(filter(df_all, !is.na(Sex)),
            cross = (Gender == "Masculine") != (Sex == "Male"))
cells <- table(k$Gender, k$Sex)
stopifnot(nrow(k) == 1615, cells["Feminine", "Female"] == 658,
          cells["Feminine", "Male"] == 119, cells["Masculine", "Female"] == 78,
          cells["Masculine", "Male"] == 760)

# Tuning choices (all printed below and in E2_summary.md). Ridge throughout,
# scored at lambda.1se (the paper's rule) and lambda.min. Ten outer folds and
# ten inner cv.glmnet folds, the inner ones grouped like the outer ones
# (y-stratified random inner folds for the random scheme, as in the qmd).
k_out <- 10
n_inner <- 10

# Five repeats of the outer fold assignment; cv_oof() takes the repeat seed
# too, so the inner folds of outer fold f are drawn with seed + f.
seeds <- 1:5

# Permutation test: B permutations on the folds of repeat seed_perm_folds,
# labels drawn with seed_perm.
B <- 500
seed_perm_folds <- 1
seed_perm <- 20261008

# Cores (parallel::mclapply over outer folds or permutations)
mc_cores <- 3

tuning <- paste0("ridge (alpha = 0); scored at lambda.1se (paper's rule) and ",
                 "lambda.min; ", k_out, " outer folds; ", n_inner,
                 " inner cv.glmnet folds grouped like ", "the outer folds ",
                 "(y-stratified random inner folds for the random scheme); ",
                 "grouped outer folds stratified by whether the group holds a ",
                 "cross-cast ", "aria (every test fold holds minority-class ",
                 "arias when the subset has at least ", k_out, " such groups; ",
                 "one-class test folds have no AUC and are counted in ",
                 "n_one_class); random outer folds ",
                 "from caret::createFolds(y, 10) (y-stratified); ",
                 length(seeds), " repeats with seeds ",
                 paste(seeds, collapse = ", "), " for the outer folds, ",
                 "cv_oof(seed = repeat seed) so inner folds use ",
                 "seed + fold; permutation test B = ", B,
                 " on the folds of seed ", seed_perm_folds,
                 ", labels drawn with seed ", seed_perm, "; mc_cores = ",
                 mc_cores)
message("E2 tuning: ", tuning)

}


## Functions
{

# Subset of the known-singer arias with target as y (levels Female/Male or
# Feminine/Masculine, so the positive class is second). In every subset of
# (a) and (b) the minority class is exactly the cross-cast cell.
subset_y <- function(dat, target, by, level) {

  d <- dat[dat[[by]] == level, ]
  d$y <- droplevels(d[[target]])
  minority <- names(which.min(table(d$y)))
  stopifnot(identical(d$y == minority, d$cross))
  return(d)

}


# Outer fold ids for one scheme. Grouped folds are stratified by whether the
# group holds any cross-cast (minority) aria, so that every test fold has both
# classes when there are at least k_out such groups (not so in (e) within
# feminine roles); random folds are y-stratified.
make_folds <- function(d, scheme, seed) {

  if (scheme == "random") {

    set.seed(seed)
    return(caret::createFolds(d$y, k = k_out, list = FALSE))

  }
  g <- switch(scheme, singer = d$singer_id, composer = d$composer_id)
  has_cross <- ave(d$cross, g, FUN = any)
  fold <- group_folds(g = g, k = k_out, strata = has_cross, seed = seed)
  check_folds(fold = fold, g = g)
  return(fold)

}


# Out-of-fold ridge for one subset, scheme, and seed; per-fold metrics with
# the safeguard flags. A ridge fit at the top of the lambda path has all
# coefficients at zero (constant prediction, AUC 0.5): null_1se and null_min
# flag it. lambda.min is at the top iff it equals lambda.1se and the latter is
# at the top.
run_cv <- function(d, scheme, seed, labels) {

  fold <- make_folds(d = d, scheme = scheme, seed = seed)
  inner <- switch(scheme, singer = d$singer_id, composer = d$composer_id,
                  random = NULL)
  cv <- cv_oof(df = d[, c(feats, "y")], fold = fold, alpha = 0,
               inner_group = inner, n_inner = n_inner, seed = seed,
               mc_cores = mc_cores)
  per_fold <- mutate(left_join(oof_metrics(oof = cv$oof)$per_fold, cv$folds,
                               by = "fold"),
                     null_min = null_1se & lambda_min == lambda_1se)
  return(bind_cols(labels[rep(1, nrow(per_fold)), ], per_fold))

}


# Run the designs (rows: analysis, subset, target, by, level) on dat for the
# given schemes and all seeds.
run_designs <- function(dat, designs, schemes) {

  per_fold <- list()
  info <- list()
  for (i in seq_len(nrow(designs))) {

    d <- subset_y(dat = dat, target = designs$target[i], by = designs$by[i],
                  level = designs$level[i])
    lab <- designs[i, c("analysis", "subset")]
    info[[i]] <- tibble(lab, n = nrow(d), n_majority = sum(!d$cross),
                        n_minority = sum(d$cross),
                        n_singers = n_distinct(d$singer_id),
                        n_singers_minority = n_distinct(d$singer_id[d$cross]))
    for (scheme in schemes) {
      for (s in seeds) {

        labels <- tibble(lab, scheme = scheme, seed = s)
        per_fold[[length(per_fold) + 1]] <- run_cv(d = d, scheme = scheme,
                                                   seed = s, labels = labels)

      }
    }

  }

  # Result
  return(list(per_fold = bind_rows(per_fold), info = bind_rows(info)))

}


# Fold-averaged metrics per repeat, then mean over repeats. auc_sd is the sd
# of the fold-averaged AUC across repeats; auc_se_fold is the sd of the fold
# AUCs over sqrt(#folds), i.e., the group-clustered SE of the fold-averaged
# AUC within a repeat, averaged over repeats. Safeguard counts are summed over
# all folds of all repeats.
summarise_runs <- function(per_fold) {

  per_rep <- summarise(group_by(per_fold, analysis, subset, scheme, rule, seed),
                       auc_se_fold = sd(auc, na.rm = TRUE) /
                         sqrt(sum(!is.na(auc))),
                       auc = mean(auc, na.rm = TRUE),
                       bal_acc = mean(bal_acc, na.rm = TRUE),
                       acc = weighted.mean(acc, n),
                       acc_mc = weighted.mean(acc_mc, n),
                       n_null_1se = sum(null_1se),
                       n_null_min = sum(null_min),
                       n_one_class = sum(one_class_test),
                       n_folds = n(),
                       .groups = "drop")
  mutate(summarise(group_by(per_rep, analysis, subset, scheme, rule),
                   auc_sd = sd(auc),
                   auc_se_fold = mean(auc_se_fold),
                   auc = mean(auc),
                   bal_acc = mean(bal_acc),
                   acc = mean(acc),
                   acc_mc = mean(acc_mc),
                   n_null_1se = sum(n_null_1se),
                   n_null_min = sum(n_null_min),
                   n_one_class = sum(n_one_class),
                   n_folds = sum(n_folds),
                   n_repeats = n(),
                   .groups = "drop"),
         rule = ifelse(rule == "p_1se", "lambda.1se", "lambda.min"))

}


# Singer-clustered SE of a mean (CR0)
se_cluster <- function(x, g) {

  return(sqrt(sum(rowsum(x - mean(x), group = g)^2)) / length(x))

}

}


## (a) Sex within each character gender, (b) gender within each singer sex
{

t0 <- Sys.time()

# Rows of (b) are ordered to pair with (a): masculine roles and female
# singers share the 78 Masculine/Female arias; feminine roles and male
# singers share the 119 Feminine/Male arias.
designs <- tribble(~analysis, ~subset, ~target, ~by, ~level,
                   "a", "Sex in masculine roles", "Sex", "Gender", "Masculine",
                   "a", "Sex in feminine roles", "Sex", "Gender", "Feminine",
                   "b", "Gender in female singers", "Gender", "Sex", "Female",
                   "b", "Gender in male singers", "Gender", "Sex", "Male")
schemes <- c("singer", "composer", "random")
ab <- run_designs(dat = k, designs = designs, schemes = schemes)
print(ab$info, width = Inf)
timings["(a)+(b)"] <- mins_since(t0)

}


## (e) Sensitivity of (a): drop the Rome productions
{

t0 <- Sys.time()

# Rome holds 88 of the 119 Feminine/Male arias: the remaining 31 come from 5
# singers, so at least 5 of the 10 singer-grouped test folds within feminine
# roles hold one class (no AUC, counted in n_one_class). Arias with a missing
# City (9 of the known-singer arias) are kept.
k_nr <- filter(k, is.na(City) | City != "Rome")
message("(e) Excluding Rome: ", nrow(k) - nrow(k_nr), " arias dropped, ",
        sum(is.na(k_nr$City)), " arias with missing City kept")
print(table(k_nr$Gender, k_nr$Sex))
e_res <- run_designs(dat = k_nr,
                     designs = mutate(filter(designs, analysis == "a"),
                                      analysis = "e"),
                     schemes = "singer")
print(e_res$info, width = Inf)
timings["(e)"] <- mins_since(t0)

}


## Summary of (a), (b), (e)
{

per_fold_abe <- bind_rows(ab$per_fold, e_res$per_fold)
info_abe <- bind_rows(ab$info, e_res$info)
summary_abe <- left_join(summarise_runs(per_fold = per_fold_abe), info_abe,
                         by = c("analysis", "subset"))
summary_abe <- mutate(summary_abe, scheme = factor(scheme, levels = schemes))
summary_abe <- arrange(summary_abe, analysis, subset, scheme, rule)
summary_abe <- select(summary_abe, analysis, subset, scheme, rule, auc, auc_sd,
                      auc_se_fold, bal_acc, acc, acc_mc, n_null_1se, n_null_min,
                      n_one_class, n_folds, n, n_minority, n_singers_minority)
print(summary_abe, n = Inf, width = Inf)
write.csv(per_fold_abe, "revision/results/E2_folds.csv", row.names = FALSE)
write.csv(summary_abe, "revision/results/E2_summary.csv", row.names = FALSE)

}


## (c) Pooled conditional models on all known-singer arias
{

t0 <- Sys.time()

# The stratum enters as an unpenalized 0/1 column (prefix cov_) added before
# the recipe. The feature-free baseline is a plain unpenalized glm on that
# column alone, fitted on each training fold (glmnet needs two or more
# columns); it predicts the training proportion of the positive class in each
# stratum, so its within-stratum AUC is 0.5 by construction.
pooled_models <-
  tribble(~model, ~target, ~stratum, ~cov, ~cov_level,
          "Sex ~ Gender", "Sex", "Gender", "cov_gender_masc", "Masculine",
          "Gender ~ Sex", "Gender", "Sex", "cov_sex_male", "Male")

# Per-fold deviance (per aria) and AUC overall and within each stratum level:
# auc_in_fem is within feminine roles (Sex model) or female singers (Gender
# model), auc_in_masc within masculine roles or male singers.
pooled_metrics <- function(o) {

  pos <- o$y == levels(o$y)[2]
  lv <- levels(o$stratum)
  bind_rows(lapply(c("p_min", "p_1se", "p_base"), function(r) {

    p <- o[[r]]
    auc_in <- sapply(lv, function(s) {

      i <- o$stratum == s
      if (length(unique(pos[i])) < 2) {

        return(NA_real_)

      }
      auc_binary(y = o$y[i], p_hat = p[i])

    })
    tibble(rule = r, n = nrow(o),
           dev = -2 * mean(pos * log(p) + (1 - pos) * log1p(-p)),
           auc = auc_binary(y = o$y, p_hat = p),
           auc_in_fem = auc_in[1], auc_in_masc = auc_in[2])

  }))

}

has_cross <- ave(k$cross, k$singer_id, FUN = any)
pooled_fold <- list()
for (s in seeds) {

  # Same singer folds for both models within a repeat (paired comparisons)
  fold <- group_folds(g = k$singer_id, k = k_out, strata = has_cross, seed = s)
  check_folds(fold = fold, g = k$singer_id)
  for (j in seq_len(nrow(pooled_models))) {

    pm <- pooled_models[j, ]
    d <- k
    d$y <- d[[pm$target]]
    d[[pm$cov]] <- as.numeric(d[[pm$stratum]] == pm$cov_level)
    cv <- cv_oof(df = d[, c(feats, pm$cov, "y")], fold = fold, alpha = 0,
                 inner_group = d$singer_id, penalty_free = "cov_",
                 n_inner = n_inner, seed = s, mc_cores = mc_cores)

    # The stratum indicator must survive the recipe, unpenalized, in every
    # fold.
    stopifnot(all(sapply(cv$cols, function(x) pm$cov %in% x)),
              all(cv$folds$n_free == 1))

    # Feature-free baseline
    p_base <- numeric(nrow(d))
    for (f in seq_len(k_out)) {

      fit <- glm(formula = reformulate(pm$cov, response = "y"),
                 family = binomial, data = d[fold != f, ])
      p_base[fold == f] <- predict(fit, newdata = d[fold == f, ],
                                   type = "response")

    }
    oof <- mutate(cv$oof, p_base = p_base[row],
                  stratum = d[[pm$stratum]][row])
    pf <- ungroup(group_modify(group_by(oof, fold),
                               function(o, key) pooled_metrics(o)))
    pf <- left_join(pf,
                    select(cv$folds, fold, lambda_min, lambda_1se, null_1se),
                    by = "fold")
    pf <- mutate(pf, null_min = null_1se & lambda_min == lambda_1se,
                 features_null = case_when(rule == "p_1se" ~ null_1se,
                                           rule == "p_min" ~ null_min,
                                           TRUE ~ NA),
                 model = pm$model, seed = s, .before = 1)
    stopifnot(all(is.finite(pf$dev)))
    pooled_fold[[length(pooled_fold) + 1]] <- pf

  }

}
pooled_fold <- bind_rows(pooled_fold)
write.csv(pooled_fold, "revision/results/E2_pooled.csv", row.names = FALSE)

# Deviance gain of the features over the baseline: per fold, then mean and
# fold SE within a repeat, then averaged over repeats. Positive = the
# features lower the out-of-fold deviance.
gain <- tidyr::pivot_wider(select(pooled_fold, model, seed, fold, rule, dev),
                           names_from = rule, values_from = dev)
gain <- mutate(gain, gain_min = p_base - p_min, gain_1se = p_base - p_1se)
gain <- summarise(group_by(gain, model, seed),
                  gain_min_se = sd(gain_min) / sqrt(n()),
                  gain_1se_se = sd(gain_1se) / sqrt(n()),
                  gain_min = mean(gain_min), gain_1se = mean(gain_1se),
                  .groups = "drop")
gain <- summarise(group_by(gain, model),
                  across(c(gain_min, gain_min_se, gain_1se, gain_1se_se), mean),
                  .groups = "drop")
summary_pooled <- summarise(group_by(pooled_fold, model, rule, seed),
                            dev = weighted.mean(dev, n),
                            auc = mean(auc),
                            n_na_fem = sum(is.na(auc_in_fem)),
                            n_na_masc = sum(is.na(auc_in_masc)),
                            auc_in_fem = mean(auc_in_fem, na.rm = TRUE),
                            auc_in_masc = mean(auc_in_masc, na.rm = TRUE),
                            n_features_null = sum(features_null),
                            .groups = "drop")
summary_pooled <- summarise(group_by(summary_pooled, model, rule),
                            dev = mean(dev), auc = mean(auc),
                            auc_in_fem = mean(auc_in_fem),
                            auc_in_masc = mean(auc_in_masc),
                            n_na_fem = sum(n_na_fem),
                            n_na_masc = sum(n_na_masc),
                            n_features_null = sum(n_features_null),
                            .groups = "drop")
summary_pooled <-
  mutate(summary_pooled,
         rule = unname(c(p_1se = "+ features, lambda.1se",
                         p_min = "+ features, lambda.min",
                         p_base = "baseline (glm, no features)")[rule]))
print(summary_pooled, width = Inf)
print(gain, width = Inf)
timings["(c)"] <- mins_since(t0)

}


## (d) Singer-level permutation test for (a)
{

t0 <- Sys.time()

# Statistic: fold-averaged AUC at lambda.min, lambda.1se, and, as a
# diagnostic only, at the smallest lambda of the default glmnet path
# (lambda.min.ratio = 0.01), which is not tuned on the outcome and never
# collapses to the null model. Within each stratum the singer-level sex labels
# are permuted among singers within each outer fold: this preserves the
# number of male and female singers in the stratum (as requested) and in
# every fold (fixed by the stratified fold assignment), so the observed
# labelling is exchangeable with the permuted ones.
perm_test <- function(d) {

  fold <- make_folds(d = d, scheme = "singer", seed = seed_perm_folds)
  folds <- sort(unique(fold))
  x <- d[, c(feats, "y")]

  # The recipe never uses y: prep once per fold, refit only glmnet
  baked <- lapply(folds, function(f) {

    in_train <- fold != f
    prep_f <- prep(preprocess_recipe(data = x[in_train, ]))
    list(in_train = in_train,
         X_train = as.matrix(select(bake(prep_f, new_data = NULL), -y)),
         X_test = as.matrix(select(bake(prep_f, new_data = x[!in_train, ]),
                                   -y)),
         foldid = group_folds(g = d$singer_id[in_train], k = n_inner,
                              seed = seed_perm_folds + f))

  })
  stat <- function(y) {

    res <- sapply(baked, function(b) {

      y_test <- y[!b$in_train]
      cv <- cv.glmnet(x = b$X_train, y = y[b$in_train], family = "binomial",
                      alpha = 0, foldid = b$foldid)
      p_min <- predict(cv, newx = b$X_test, s = "lambda.min",
                       type = "response")
      p_1se <- predict(cv, newx = b$X_test, s = "lambda.1se",
                       type = "response")
      p_end <- predict(cv, newx = b$X_test, s = min(cv$lambda),
                       type = "response")
      two <- length(unique(y_test)) == 2
      auc <- function(p) if (two) auc_binary(y = y_test, p_hat = p) else NA
      c(auc_min = auc(p_min), auc_1se = auc(p_1se), auc_end = auc(p_end),
        null_min = cv$lambda.min >= max(cv$lambda),
        null_1se = cv$lambda.1se >= max(cv$lambda))

    })
    c(rowMeans(res[c("auc_min", "auc_1se", "auc_end"), ], na.rm = TRUE),
      n_null_min = sum(res["null_min", ]),
      n_null_1se = sum(res["null_1se", ]),
      n_folds_auc = sum(!is.na(res["auc_min", ])))

  }

  # Singer-level labels, constant within singer inside a stratum
  stopifnot(all(tapply(d$y, d$singer_id, function(v) length(unique(v))) == 1))
  singers <- unique(d$singer_id)
  y_s <- d$y[match(singers, d$singer_id)]
  fold_s <- fold[match(singers, d$singer_id)]
  set.seed(seed_perm)
  y_perm <- lapply(seq_len(B), function(b) {

    for (f in folds) {

      i <- which(fold_s == f)
      y_s[i] <- y_s[i][sample.int(length(i))]

    }
    y_s[match(d$singer_id, singers)]

  })
  obs <- stat(d$y)
  null <- do.call(rbind, parallel::mclapply(y_perm, stat,
                                            mc.cores = mc_cores))
  stopifnot(nrow(null) == B, !anyNA(null))

  # Result
  return(list(obs = obs, null = null))

}

perm <- list()
perm_tab <- list()
for (i in which(designs$analysis == "a")) {

  d <- subset_y(dat = k, target = "Sex", by = "Gender",
                level = designs$level[i])
  pt <- perm_test(d = d)

  # The observed statistic must match (a), singer folds, seed 1
  ref <- summarise(group_by(filter(per_fold_abe, analysis == "a",
                                   subset == designs$subset[i],
                                   scheme == "singer", seed == seed_perm_folds),
                            rule),
                   auc = mean(auc), .groups = "drop")
  stopifnot(abs(pt$obs["auc_min"] - ref$auc[ref$rule == "p_min"]) < 1e-10,
            abs(pt$obs["auc_1se"] - ref$auc[ref$rule == "p_1se"]) < 1e-10)
  perm[[designs$subset[i]]] <- pt
  stats <- c("auc_min", "auc_1se", "auc_end")
  perm_tab[[i]] <- tibble(subset = designs$subset[i],
                          statistic = c("lambda.min", "lambda.1se",
                                        "path end (diagnostic)"),
                          observed = unname(pt$obs[stats]),
                          null_mean = unname(colMeans(pt$null[, stats])),
                          null_sd = unname(apply(pt$null[, stats], 2, sd)),
                          null_q95 = unname(apply(pt$null[, stats], 2, quantile,
                                                  probs = 0.95)),
                          p_value = unname(sapply(stats, function(st) {

                            (1 + sum(pt$null[, st] >= pt$obs[st])) / (B + 1)

                          })),
                          obs_null_folds = unname(c(pt$obs["n_null_min"],
                                                    pt$obs["n_null_1se"], NA)),
                          perm_null_folds_mean =
                            unname(c(mean(pt$null[, "n_null_min"]),
                                     mean(pt$null[, "n_null_1se"]), NA)),
                          B = B)

}
perm_tab <- bind_rows(perm_tab)
perm_draws <- bind_rows(lapply(names(perm), function(nm) {

  bind_rows(tibble(subset = nm, b = 0L, !!!as.list(perm[[nm]]$obs)),
            tibble(subset = nm, b = seq_len(B),
                   as_tibble(perm[[nm]]$null)))

}))
write.csv(perm_draws, "revision/results/E2_permutation.csv",
          row.names = FALSE)
print(perm_tab, width = Inf)
timings["(d)"] <- mins_since(t0)
message("(d) permutation test: B = ", B, " per stratum, ",
        round(timings["(d)"], 1), " min")

}


## (f) E9: Reviewer #2's expected-accuracy argument
{

t0 <- Sys.time()

# (i) Arithmetic with the updated corpus. acc_cs1 and acc_cs3 are the
# held-out ridge accuracies of the random 70/30 split of case_studies.qmd
# (seed 123), computed here with split_ridge_acc() as the qmd does: gender on
# all arias (Case study 1) and sex on the known-singer arias (old Case study
# 3), at full precision.
split_cs1 <- split_ridge_acc(df = mutate(df_all, y = Gender)[, c(feats, "y")])
split_cs3 <- split_ridge_acc(df = mutate(k, y = Sex)[, c(feats, "y")])
acc_cs1 <- unname(split_cs1["acc"])
acc_cs3 <- unname(split_cs3["acc"])
n_test_cs3 <- unname(split_cs3["n_test"])
n_coinc <- sum(!k$cross)
coinc <- n_coinc / nrow(k)
stopifnot(n_coinc == 1418)
se_cs3 <- sqrt(acc_cs3 * (1 - acc_cs3) / n_test_cs3)

# Gender-only classifier scored against sex, and the symmetric case: a
# sex-only classifier scored against gender.
exp_cs3 <- acc_cs1 * coinc + (1 - acc_cs1) * (1 - coinc)
exp_cs1 <- acc_cs3 * coinc + (1 - acc_cs3) * (1 - coinc)
acc_sex_needed <- (acc_cs1 - (1 - coinc)) / (2 * coinc - 1)
arith <-
  tibble(quantity =
           c("CS1 held-out accuracy (gender)", "Coincidence rate",
             "Expected CS3 accuracy, gender-only signal",
             "Observed CS3 accuracy (sex)", "CS3 test size",
             "Binomial SE of CS3 accuracy",
             "z (observed - expected) / SE",
             "Expected CS1 accuracy, sex-only signal at CS3 accuracy",
             "Sex accuracy a sex-only signal needs to give CS1 accuracy"),
         value = c(acc_cs1, coinc, exp_cs3, acc_cs3, n_test_cs3, se_cs3,
                   (acc_cs3 - exp_cs3) / se_cs3, exp_cs1, acc_sex_needed))
print(arith, width = Inf)

# (ii) Independence check: Case study 1 (gender, all 1,899 arias) with folds
# grouped by character (within gender; inner folds grouped by character) and
# random folds, accuracy within each Gender x Sex cell. If the writing tracked
# the singer's sex, the cross-cast cells would fall below 0.5.
d1 <- mutate(df_all, y = Gender)
cell <- paste(d1$Gender, ifelse(is.na(d1$Sex), "Unknown",
                                as.character(d1$Sex)), sep = " / ")
e9 <- list()
for (scheme in c("character", "random")) {
  for (s in seeds) {

    if (scheme == "character") {

      fold <- group_folds(g = d1$Character, k = k_out, strata = d1$Gender,
                          seed = s)
      check_folds(fold = fold, g = d1$Character)
      inner <- d1$Character

    } else {

      set.seed(s)
      fold <- caret::createFolds(d1$y, k = k_out, list = FALSE)
      inner <- NULL

    }
    cv <- cv_oof(df = d1[, c(feats, "y")], fold = fold, alpha = 0,
                 inner_group = inner, n_inner = n_inner, seed = s,
                 mc_cores = mc_cores)
    oof <- mutate(cv$oof, cell = cell[row], singer = d1$singer_id[row],
                  sex = d1$Sex[row])
    for (r in c("p_1se", "p_min")) {

      masc_hat <- oof[[r]] > 0.5
      correct <- masc_hat == (oof$y == "Masculine")
      known <- !is.na(oof$sex)
      by_cell <- lapply(split(seq_len(nrow(oof)), oof$cell), function(i) {

        tibble(cell = oof$cell[i[1]], n = length(i), acc = mean(correct[i]),
               se = se_cluster(x = correct[i], g = oof$singer[i]))

      })

      # Overall, and the gender classifier scored against the singer's sex
      # on the known-singer arias (the referee's quantity, no independence
      # assumption).
      vs_sex <- masc_hat[known] == (oof$sex[known] == "Male")
      e9[[length(e9) + 1]] <-
        mutate(bind_rows(unname(by_cell),
                         tibble(cell = "All arias", n = nrow(oof),
                                acc = mean(correct),
                                se = se_cluster(x = correct, g = oof$singer)),
                         tibble(cell = "Known singers, scored against Sex",
                                n = sum(known), acc = mean(vs_sex),
                                se = se_cluster(x = vs_sex,
                                                g = oof$singer[known]))),
               scheme = scheme, seed = s,
               rule = ifelse(r == "p_1se", "lambda.1se", "lambda.min"),
               n_null_1se = sum(cv$folds$null_1se), .before = 1)

    }

  }
}
e9 <- bind_rows(e9)
e9_summary <- select(summarise(group_by(e9, scheme, rule, cell),
                               n = n[1], acc_min = min(acc), acc_max = max(acc),
                               acc = mean(acc), se = mean(se),
                               n_null_1se = sum(n_null_1se), .groups = "drop"),
                     scheme, rule, cell, n, acc, se, acc_min, acc_max,
                     n_null_1se)
write.csv(e9, "revision/results/E2_E9_cells.csv", row.names = FALSE)
print(e9_summary, n = Inf, width = Inf)
timings["(f)"] <- mins_since(t0)

}


## (g) Power of (a)
{

# Singer-clustered SE of the fold-averaged AUC (sd of the fold AUCs over
# sqrt(10), averaged over repeats), sd across repeats, upper 95% bound, the
# permutation critical value, and the size of the minority cells. The fold
# SE ignores that the fold AUCs share training data and sit at exactly 0.5
# when the null model is selected, so the bound is also given with the
# permutation sd of the same statistic (conservative alternative).
power <- select(filter(summary_abe, analysis == "a", scheme == "singer"),
                subset, rule, auc, auc_se_fold, auc_sd, n_minority,
                n_singers_minority)
power <- mutate(power, auc_upper95 = auc + qnorm(0.975) * auc_se_fold)
power <- left_join(power,
                   transmute(filter(perm_tab,
                                    statistic != "path end (diagnostic)"),
                             subset, rule = statistic, perm_sd = null_sd,
                             perm_q95 = null_q95),
                   by = c("subset", "rule"))
power <- mutate(power, auc_upper95_perm = auc + qnorm(0.975) * perm_sd)
stopifnot(all(power$n_singers_minority[power$subset ==
                                         "Sex in masculine roles"] == 36),
          all(power$n_singers_minority[power$subset ==
                                         "Sex in feminine roles"] == 26))
write.csv(power, "revision/results/E2_power.csv", row.names = FALSE)
print(power, width = Inf)

}


## Summary report
{

timings["total"] <- mins_since(t_start)
md_tab <- function(x) {

  knitr::kable(x = x, format = "pipe", digits = 3)

}
get_auc <- function(an, sb, sc, ru) {

  filter(summary_abe, analysis == an, subset == sb, scheme == sc, rule == ru)

}
fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
a_m <- get_auc("a", "Sex in masculine roles", "singer", "lambda.min")
a_f <- get_auc("a", "Sex in feminine roles", "singer", "lambda.min")
a_m_r <- get_auc("a", "Sex in masculine roles", "random", "lambda.min")
a_f_r <- get_auc("a", "Sex in feminine roles", "random", "lambda.min")
b_f <- get_auc("b", "Gender in female singers", "singer", "lambda.min")
b_m <- get_auc("b", "Gender in male singers", "singer", "lambda.min")
e_f <- get_auc("e", "Sex in feminine roles", "singer", "lambda.min")
e_m <- get_auc("e", "Sex in masculine roles", "singer", "lambda.min")
p_m <- filter(perm_tab, subset == "Sex in masculine roles")
p_f <- filter(perm_tab, subset == "Sex in feminine roles")
g_sex <- filter(gain, model == "Sex ~ Gender")
g_gen <- filter(gain, model == "Gender ~ Sex")
c_sex <- filter(summary_pooled, model == "Sex ~ Gender",
                rule == "+ features, lambda.min")
c_gen <- filter(summary_pooled, model == "Gender ~ Sex",
                rule == "+ features, lambda.min")
c_sex_1se <- filter(summary_pooled, model == "Sex ~ Gender",
                    rule == "+ features, lambda.1se")
c_gen_1se <- filter(summary_pooled, model == "Gender ~ Sex",
                    rule == "+ features, lambda.1se")
cc <- filter(e9_summary, rule == "lambda.min")
cc_acc <- function(sc, ce) {

  x <- filter(cc, scheme == sc, cell == ce)
  paste0(fmt(x$acc), " (SE ", fmt(x$se), ", n = ", x$n, ")")

}
n_null <- function(an, sc, ru, col = "n_null_1se") {

  x <- filter(summary_abe, analysis == an, scheme == sc, rule == ru)
  paste0(sum(x[[col]]), "/", sum(x$n_folds))

}
verdict <- function(p, labs) {

  sig <- p < 0.05
  if (!any(sig)) {

    return("neither is distinguishable from chance at the 5% level")

  } else if (all(sig)) {

    return("both exceed chance at the 5% level")

  }
  return(paste0("only the ", labs[sig],
                " AUC exceeds chance at the 5% level"))

}
sgn <- function(x, d = 4) formatC(x, format = "f", digits = d, flag = "+")

# Placeholder for the (d') verdict, which supersedes the seed-1 p-values;
# the (d') block replaces it in E2_summary.md when it runs
d5_default <- paste0("; the permutation over the ", length(seeds),
                     " fold assignments ((d') below) was not run")
a_m_c <- get_auc("a", "Sex in masculine roles", "composer", "lambda.min")
a_f_c <- get_auc("a", "Sex in feminine roles", "composer", "lambda.min")
seed_auc <- function(sb) {

  pull(summarise(group_by(filter(per_fold_abe, analysis == "a", subset == sb,
                                 scheme == "singer", rule == "p_min"),
                          seed),
                 auc = mean(auc), .groups = "drop"),
       auc)

}
seed_txt <- function(sb, q95) {

  x <- seed_auc(sb)
  paste0(paste(fmt(x), collapse = ", "), " (", sum(x > q95), " of ",
         length(x), " above ", fmt(q95), ")")

}
cell_acc <- function(sc, ce) {

  cc$acc[cc$scheme == sc & cc$cell == ce]

}
pw_m <- filter(power, subset == "Sex in masculine roles", rule == "lambda.min")
pw_f <- filter(power, subset == "Sex in feminine roles", rule == "lambda.min")
cs1_1se <- filter(e9_summary, scheme == "character", rule == "lambda.1se",
                  cell == "All arias")
cs1_min <- filter(e9_summary, rule == "lambda.min",
                  cell == "Known singers, scored against Sex")

# Does every fold assignment give the seed-1 verdict in both strata?
n_above <- c(sum(seed_auc("Sex in masculine roles") > p_m$null_q95[1]),
             sum(seed_auc("Sex in feminine roles") > p_f$null_q95[1]))
seed_stable <- all(n_above %in% c(0, length(seeds)))
bal_ab <- range(filter(summary_abe, analysis %in% c("a", "b"))$bal_acc)

bullets <- c(paste0("**(a) Reviewer #4's design.** With folds grouped by ",
                    "singer, the ", "out-of-fold AUC for the singer's sex at ",
                    "lambda.min is ", fmt(a_m$auc), " (sd ", fmt(a_m$auc_sd),
                    " across repeats) within masculine roles (",
                    cells["Masculine", "Male"], " Male / ",
                    cells["Masculine", "Female"], " Female arias) and ",
                    fmt(a_f$auc), " (sd ", fmt(a_f$auc_sd),
                    ") within feminine roles (", cells["Feminine", "Female"],
                    " Female / ", cells["Feminine", "Male"], " Male); ",
                    "the singer-level permutation p-values on ",
                    "the seed-", seed_perm_folds, " folds are ",
                    fmt(p_m$p_value[1]), " and ", fmt(p_f$p_value[1]), " (B = ",
                    B, ")", d5_default, ". ", "The inner singer-grouped CV ",
                    "picks the null model (AUC 0.5 by ",
                    "construction) at lambda.min in ",
                    n_null(an = "a", sc = "singer", ru = "lambda.min",
                           col = "n_null_min"),
                    " folds and at lambda.1se (the paper's rule) in ",
                    n_null(an = "a", sc = "singer", ru = "lambda.1se"),
                    " folds. ", "The permutation uses the seed-",
                    seed_perm_folds, " folds (observed ", fmt(p_m$observed[1]),
                    " and ", fmt(p_f$observed[1]), "); across the ",
                    length(seeds), " fold assignments the lambda.min AUC is ",
                    seed_txt(sb = "Sex in masculine roles",
                             q95 = p_m$null_q95[1]),
                    " within masculine roles and ",
                    seed_txt(sb = "Sex in feminine roles",
                             q95 = p_f$null_q95[1]), " within feminine roles, ",
                    switch(seed_stable + 1,
                           paste0("so the verdict depends on the fold ",
                                  "assignment where the observed AUC sits ",
                                  "near the critical value. "),
                           paste0("so every fold assignment gives the seed-1 ",
                                  "verdict. ")),
                    "Composer-grouped folds give ", fmt(a_m_c$auc),
                    " and ", fmt(a_f_c$auc), "; random aria-level folds, ",
                    "which put the same singers on both sides of the split, ",
                    "give ", fmt(a_m_r$auc), " and ", fmt(a_f_r$auc), ". ",
                    "Balanced accuracy at the 0.5 threshold ranges from ",
                    fmt(bal_ab[1]), " to ", fmt(bal_ab[2]), " across the ",
                    "subsets, fold schemes, and rules of (a) and (b) ",
                    "(chance: 0.5); the threshold-free AUC is the ",
                    "informative metric."),
             paste0("**(b) Power-matched reverse controls.** (a) and (b) ",
                    "share the same ", "minority cells (", a_m$n_minority,
                    " Masculine/Female arias from ", a_m$n_singers_minority,
                    " singers; ", a_f$n_minority, " Feminine/Male arias from ",
                    a_f$n_singers_minority, " singers), so they are ",
                    "power-matched by construction. With singer-grouped ",
                    "folds, the out-of-fold AUC for the character's gender ",
                    "is ", fmt(b_f$auc),
                    " within female singers (vs. ", fmt(a_m$auc),
                    " for sex within masculine roles, same minority arias) ",
                    "and ", fmt(b_m$auc), " within male singers (vs. ",
                    fmt(a_f$auc), "); lambda.min, null model in ",
                    n_null(an = "b", sc = "singer", ru = "lambda.min",
                           col = "n_null_min"), " folds (lambda.1se: ",
                    n_null(an = "b", sc = "singer", ru = "lambda.1se"), ")."),
             paste0("**(c) Pooled conditional models** (all ", nrow(k),
                    " arias, ", "singer-grouped folds, ", length(seeds),
                    " repeats, lambda.min). ", "Out-of-fold deviance per ",
                    "aria, features minus feature-free baseline: ",
                    sgn(-g_sex$gain_min), " (fold SE ",
                    fmt(g_sex$gain_min_se, 4), ") for ", "Sex ~ Gender and ",
                    sgn(-g_gen$gain_min), " (fold SE ",
                    fmt(g_gen$gain_min_se, 4), ") for Gender ~ Sex (negative ",
                    "= the ", "features help). Within-stratum AUC of the Sex ",
                    "model: ", fmt(c_sex$auc_in_masc),
                    " in masculine roles and ", fmt(c_sex$auc_in_fem),
                    " in feminine roles; of the Gender model: ",
                    fmt(c_gen$auc_in_masc), " within male singers and ",
                    fmt(c_gen$auc_in_fem), " within female singers. At ",
                    "lambda.1se the ", "features are shrunk to zero in ",
                    c_sex_1se$n_features_null, "/", k_out * length(seeds),
                    " (Sex) and ", c_gen_1se$n_features_null, "/",
                    k_out * length(seeds), " (Gender) folds."),
             paste0("**(e) Rome.** Excluding the Rome productions (",
                    nrow(k) - nrow(k_nr), " arias) leaves ", e_f$n_minority,
                    " Feminine/Male arias (", e_f$n_singers_minority,
                    " singers) and ", e_m$n_minority,
                    " Masculine/Female arias (", e_m$n_singers_minority,
                    " singers); the ", "singer-grouped AUC (lambda.min) ",
                    "becomes ", fmt(e_f$auc), " within feminine roles (",
                    fmt(a_f$auc), " with Rome) and ", fmt(e_m$auc),
                    " within masculine roles (", fmt(a_m$auc), "). ",
                    "One-class test folds, without AUC and dropped from the ",
                    "average: ", e_f$n_one_class, "/", e_f$n_folds,
                    " within feminine roles and ", e_m$n_one_class, "/",
                    e_m$n_folds, " within masculine roles."),
             paste0("**(f) E9.** Reviewer #2's arithmetic with the updated ",
                    "corpus: ", "a gender-only classifier at the CS1 ",
                    "accuracy ", fmt(acc_cs1), " and coincidence rate ",
                    n_coinc, "/", nrow(k), " = ", fmt(coinc), " predicts ",
                    fmt(exp_cs3), " on singer sex, against the observed ",
                    fmt(acc_cs3), " (binomial SE ", fmt(se_cs3), ", n = ",
                    n_test_cs3, ", z = ",
                    fmt((acc_cs3 - exp_cs3) / se_cs3, 2), "). The argument ",
                    "is symmetric: a sex-only ",
                    "signal with sex accuracy ", fmt(acc_sex_needed),
                    " would reproduce the CS1 gender accuracy (and ",
                    "one at the CS3 accuracy would give ", fmt(exp_cs1),
                    " on gender), so ", "the two marginal accuracies cannot ",
                    "tell the sources apart and only ", "the conditional ",
                    "designs (a)-(c) identify anything. The independence ",
                    "assumption checked directly (CS1 ridge, lambda.min, ",
                    "singer-clustered ", "SE): the out-of-fold gender ",
                    "accuracy is ", cc_acc("character", "Masculine / Female"),
                    " on the Masculine/Female ", "arias and ",
                    cc_acc("character", "Feminine / Male"), " on the ",
                    "Feminine/Male arias with character-grouped folds (random ",
                    "folds: ", cc_acc("random", "Masculine / Female"), " and ",
                    cc_acc("random", "Feminine / Male"),
                    "); a classifier tracking the ", "singer's sex would fall ",
                    "below 0.5 there, and the aligned cells give ",
                    fmt(cell_acc("character", "Masculine / Male")),
                    " (Masculine/Male) and ",
                    fmt(cell_acc("character", "Feminine / Female")),
                    " (Feminine/Female) ", "with character-grouped folds ",
                    "(random: ", fmt(cell_acc("random", "Masculine / Male")),
                    " and ", fmt(cell_acc("random", "Feminine / Female")),
                    "). Scored against sex on ", "the known-singer arias, the ",
                    "CS1 gender classifier reaches ",
                    fmt(cs1_min$acc[cs1_min$scheme == "character"]),
                    " (character folds) ", "and ",
                    fmt(cs1_min$acc[cs1_min$scheme == "random"]),
                    " (random folds; ", "arithmetic: ", fmt(exp_cs3),
                    "), vs. the CS3 sex classifier's own ", fmt(acc_cs3),
                    " (70/30 hold-out, so not strictly comparable). ",
                    "At lambda.1se the character-grouped classifier has ",
                    "overall accuracy ", fmt(cs1_1se$acc), ", with the null ",
                    "model in ", cs1_1se$n_null_1se, "/",
                    k_out * length(seeds), " folds (E1 counts the folds that ",
                    "predict the training-fold class prior)."),
             paste0("**(g) Power.** At lambda.min the singer-clustered SE of ",
                    "the ", "fold-averaged AUC in (a) (fold sd over sqrt(10)) ",
                    "is ", fmt(a_m$auc_se_fold), " (masculine roles) and ",
                    fmt(a_f$auc_se_fold), " (feminine roles), giving upper ",
                    "95% bounds of ", fmt(pw_m$auc_upper95), " and ",
                    fmt(pw_f$auc_upper95), ". The ",
                    "permutation sd of the same statistic is ",
                    fmt(pw_m$perm_sd), " and ", fmt(pw_f$perm_sd),
                    "; the fold SE ignores that the fold AUCs share training ",
                    "data and sit at exactly 0.5 whenever the null model is ",
                    "selected. With the permutation sd the upper bounds are ",
                    fmt(pw_m$auc_upper95_perm), " and ",
                    fmt(pw_f$auc_upper95_perm), ", and an AUC must exceed ",
                    fmt(p_m$null_q95[1]), " and ", fmt(p_f$null_q95[1]),
                    " (95% permutation quantiles) to be detected. ",
                    "Within-stratum sex signals stronger than AUC of about ",
                    fmt(pw_m$auc_upper95_perm, 2), " (masculine roles) and ",
                    fmt(pw_f$auc_upper95_perm, 2),
                    " (feminine roles) are excluded; the minority cells hold ",
                    pw_m$n_minority, " arias from ", pw_m$n_singers_minority,
                    " singers and ", pw_f$n_minority, " arias from ",
                    pw_f$n_singers_minority, " singers. The reverse controls ",
                    "(b), with the same minority arias, reach ",
                    fmt(b_f$auc), " and ", fmt(b_m$auc), "."))

md <- c("# E2: disentangling the singer's sex from the character's gender",
        "",
        paste0("Generated by `revision/E2_disentangle.R` on ",
               format(Sys.time(), "%Y-%m-%d %H:%M"), "; run time ",
               fmt(timings["total"], 1), " min (",
               paste(paste0(names(timings), " ", fmt(timings, 1), " min"),
                     collapse = ", "), ")."),
        "",
        paste0("Tuning: ", tuning, ". AUC is computed within each test fold ",
               "and ", "averaged (never pooled across grouped folds); ",
               "`auc_sd` is the sd ", "of the fold-averaged AUC across ",
               "repeats, `auc_se_fold` the sd of ", "the fold AUCs over ",
               "sqrt(10) (group-clustered SE), averaged over ",
               "repeats. `n_null_1se`/`n_null_min`: folds (out of `n_folds`) ",
               "where ", "the selected lambda is the top of the path, i.e., ",
               "the null model ", "with AUC 0.5 by construction. ",
               "`n_one_class`: test folds holding one class (AUC undefined, ",
               "dropped from the fold average)."),
        "",
        "## Conclusions",
        "",
        paste0("- ", bullets),
        "",
        "## (a), (b), (e): stratified models",
        "",
        md_tab(summary_abe),
        "",
        "## (c) Pooled conditional models (singer folds)",
        "",
        paste0("Deviance is the out-of-fold binomial deviance per aria; ",
               "`auc_in_fem`/`auc_in_masc` are within feminine/masculine ",
               "roles for ", "the Sex model and within female/male singers ",
               "for the Gender model ", "(per fold, then averaged). ",
               "`n_features_null`: folds where the ", "selected lambda ",
               "shrinks all features to zero (the fit reduces to ",
               "the baseline). The ", "baseline is a plain unpenalized ",
               "`glm()` on the stratum indicator."),
        "",
        md_tab(summary_pooled),
        "",
        "Deviance gain of the features over the baseline (positive = better):",
        "",
        md_tab(gain),
        "",
        "## (d) Singer-level permutation test for (a)",
        "",
        md_tab(perm_tab),
        "",
        "## (f) E9: Reviewer #2's arithmetic and CS1 accuracy by cell",
        "",
        md_tab(arith),
        "",
        md_tab(e9_summary),
        "",
        "## (g) Power of (a), singer folds",
        "",
        md_tab(power))
writeLines(md, "revision/results/E2_summary.md")
message(paste(paste0("- ", bullets), collapse = "\n"))
message("E2_disentangle: done in ", fmt(timings["total"], 1), " min")

}


## (d') Permutation over the 5 fold assignments
{

# Added after the first report, at the coordinator's request. It runs after
# every other block and draws its own seed, so the earlier results and outputs
# are unchanged; it only appends a section to E2_summary.md and writes
# E2_permutation_5rep.csv. Set run_perm_5rep to FALSE to skip its ~35 min.
run_perm_5rep <- TRUE
if (run_perm_5rep) {

  t0 <- Sys.time()

  # Statistic: mean over the 5 fold assignments (seeds of (a), singer folds) of
  # the fold-averaged AUC at lambda.min, and at the end of the default glmnet
  # path as a diagnostic, so the observed value is the 5-repeat mean of (a).
  # Singer-level sex labels are permuted among all the singers of a stratum,
  # keeping its numbers of male and female singers, with the 5 observed fold
  # assignments held fixed. Unlike (d), a within-fold permutation cannot keep
  # the per-fold counts of 5 assignments at once, so the permuted labellings
  # are less balanced across folds than the observed one (folds were
  # stratified on it): this widens the null and makes the test conservative
  # relative to an exact test redrawing the folds per permutation (about twice
  # the run time, the recipe being re-prepped each time). The seed-1 column of
  # the same draws calibrates this against the within-fold test of (d).
  B5 <- 500
  seed_perm5 <- 20261009

  perm_test_5rep <- function(d) {

    x <- d[, c(feats, "y")]

    # The recipe never uses y: prep once per fold and seed, refit only glmnet
    baked <- list()
    for (s in seeds) {

      fold <- make_folds(d = d, scheme = "singer", seed = s)
      for (f in sort(unique(fold))) {

        in_train <- fold != f
        prep_f <- prep(preprocess_recipe(data = x[in_train, ]))
        baked[[length(baked) + 1]] <-
          list(seed = s, in_train = in_train,
               X_train = as.matrix(select(bake(prep_f, new_data = NULL), -y)),
               X_test = as.matrix(select(bake(prep_f,
                                              new_data = x[!in_train, ]),
                                         -y)),
               foldid = group_folds(g = d$singer_id[in_train], k = n_inner,
                                    seed = s + f))

      }

    }
    seed_b <- sapply(baked, `[[`, "seed")
    stat <- function(y) {

      res <- sapply(baked, function(b) {

        y_test <- y[!b$in_train]
        cv <- cv.glmnet(x = b$X_train, y = y[b$in_train], family = "binomial",
                        alpha = 0, foldid = b$foldid)
        p_min <- predict(cv, newx = b$X_test, s = "lambda.min",
                         type = "response")
        p_end <- predict(cv, newx = b$X_test, s = min(cv$lambda),
                         type = "response")
        two <- length(unique(y_test)) == 2
        auc <- function(p) if (two) auc_binary(y = y_test, p_hat = p) else NA
        c(auc_min = auc(p_min), auc_end = auc(p_end),
          null_min = cv$lambda.min >= max(cv$lambda))

      })

      # Fold-averaged AUC per seed (one-class folds dropped, and counted)
      min_s <- tapply(res["auc_min", ], seed_b, mean, na.rm = TRUE)
      end_s <- tapply(res["auc_end", ], seed_b, mean, na.rm = TRUE)
      c(auc_min = mean(min_s), auc_end = mean(end_s),
        auc_min_seed1 = unname(min_s[1]), auc_end_seed1 = unname(end_s[1]),
        n_null_min = sum(res["null_min", ]),
        n_one_class = sum(is.na(res["auc_min", ])))

    }

    # Singer-level labels, constant within singer inside a stratum
    stopifnot(all(tapply(d$y, d$singer_id, function(v) length(unique(v))) == 1))
    singers <- unique(d$singer_id)
    y_s <- d$y[match(singers, d$singer_id)]
    set.seed(seed_perm5)
    y_perm <- lapply(seq_len(B5), function(b) {

      y_s[sample.int(length(y_s))][match(d$singer_id, singers)]

    })
    obs <- stat(d$y)
    null <- do.call(rbind, parallel::mclapply(y_perm, stat,
                                              mc.cores = mc_cores))
    stopifnot(nrow(null) == B5, !anyNA(null))

    # Result
    return(list(obs = obs, null = null))

  }

  strata5 <- c("Sex in masculine roles", "Sex in feminine roles")
  perm5 <- list()
  for (sb in strata5) {

    d <- subset_y(dat = k, target = "Sex", by = "Gender",
                  level = ifelse(sb == strata5[1], "Masculine", "Feminine"))
    pt <- perm_test_5rep(d = d)

    # The observed statistic must be the 5-repeat mean of (a), singer folds
    ref <- summarise(group_by(filter(per_fold_abe, analysis == "a",
                                     subset == sb, scheme == "singer",
                                     rule == "p_min"),
                              seed),
                     auc = mean(auc), .groups = "drop")
    stopifnot(abs(pt$obs["auc_min"] - mean(ref$auc)) < 1e-10,
              abs(pt$obs["auc_min_seed1"] - ref$auc[ref$seed == 1]) < 1e-10)
    perm5[[sb]] <- pt

  }
  stats5 <- c("auc_min", "auc_end", "auc_min_seed1", "auc_end_seed1")
  labels5 <- c("lambda.min, mean of 5 assignments",
               "path end (diagnostic), mean of 5 assignments",
               "lambda.min, seed 1 only (calibration vs. (d))",
               "path end, seed 1 only (calibration vs. (d))")
  perm5_tab <- bind_rows(lapply(strata5, function(sb) {

    pt <- perm5[[sb]]
    tibble(subset = sb,
           statistic = labels5,
           observed = unname(pt$obs[stats5]),
           null_mean = unname(colMeans(pt$null[, stats5])),
           null_sd = unname(apply(pt$null[, stats5], 2, sd)),
           null_q95 = unname(apply(pt$null[, stats5], 2, quantile,
                                   probs = 0.95)),
           p_value = unname(sapply(stats5, function(st) {

             (1 + sum(pt$null[, st] >= pt$obs[st])) / (B5 + 1)

           })),
           B = B5)

  }))
  perm5_safe <- bind_rows(lapply(strata5, function(sb) {

    pt <- perm5[[sb]]
    tibble(subset = sb, n_folds = k_out * length(seeds),
           obs_null_min = pt$obs[["n_null_min"]],
           perm_null_min_mean = mean(pt$null[, "n_null_min"]),
           obs_one_class = pt$obs[["n_one_class"]],
           perm_one_class_mean = mean(pt$null[, "n_one_class"]),
           perm_one_class_max = max(pt$null[, "n_one_class"]))

  }))
  perm5_draws <- bind_rows(lapply(strata5, function(sb) {

    bind_rows(tibble(subset = sb, b = 0L, !!!as.list(perm5[[sb]]$obs)),
              tibble(subset = sb, b = seq_len(B5),
                     as_tibble(perm5[[sb]]$null)))

  }))
  write.csv(perm5_draws, "revision/results/E2_permutation_5rep.csv",
            row.names = FALSE)
  print(perm5_tab, width = Inf)
  print(perm5_safe, width = Inf)
  t5 <- as.numeric(difftime(Sys.time(), t0, units = "mins"))

  # Append the section to E2_summary.md
  f3 <- function(x) formatC(x, format = "f", digits = 3)
  p5 <- filter(perm5_tab, statistic == labels5[1])
  p1 <- filter(perm5_tab, statistic == labels5[3])
  md5 <- c("",
           "## (d') Permutation over the 5 fold assignments",
           "",
           paste0("Added on request after the first run; run time ", f3(t5),
                  " min ", "(B = ", B5, " per stratum, labels drawn with seed ",
                  seed_perm5, ", mc_cores = ", mc_cores,
                  "). Statistic: mean over the ", length(seeds),
                  " singer-grouped fold assignments of (a) (seeds ",
                  paste(seeds, collapse = ", "),
                  ") of the fold-averaged AUC at ", "lambda.min, so the ",
                  "observed values are the 5-repeat means of (a). ",
                  "Singer-level sex labels are permuted among all the singers ",
                  "of a ", "stratum (male/female singer counts kept) with the ",
                  "5 fold assignments ", "held fixed. The permuted labellings ",
                  "are less balanced across folds ", "than the observed one, ",
                  "on which the folds were stratified, so this ", "test is ",
                  "conservative relative to an exact one that redraws the ",
                  "folds per ", "permutation; the seed-1 rows calibrate it ",
                  "against the within-fold ", "test of (d) (p = ",
                  f3(p_m$p_value[1]), " and ", f3(p_f$p_value[1]),
                  ", 95% quantiles ", f3(p_m$null_q95[1]), " and ",
                  f3(p_f$null_q95[1]), ")."),
           "",
           paste0("- **Result.** Within masculine roles the observed ",
                  f3(p5$observed[1]), " gives p = ", f3(p5$p_value[1]),
                  " (95% null quantile ", f3(p5$null_q95[1]),
                  "); within feminine roles the observed ", f3(p5$observed[2]),
                  " gives p = ", f3(p5$p_value[2]), " (95% null ", "quantile ",
                  f3(p5$null_q95[2]), "). Seed 1 alone under this ",
                  "permutation scheme: p = ", f3(p1$p_value[1]), " and ",
                  f3(p1$p_value[2]), "."),
           "",
           knitr::kable(x = perm5_tab, format = "pipe", digits = 3),
           "",
           paste0("Safeguards over the ", k_out * length(seeds), " folds per ",
                  "labelling: lambda.min at the null model, and one-class ",
                  "test ", "folds (AUC undefined, dropped from the fold ",
                  "average)."),
           "",
           knitr::kable(x = perm5_safe, format = "pipe", digits = 3))
  cat(paste0(md5, "\n"), sep = "", file = "revision/results/E2_summary.md",
      append = TRUE)

  # The (d') result supersedes the seed-1 p-values in the (a) conclusion
  d5_clause <- paste0("; the permutation over the ", length(seeds),
                      " fold assignments ", "((d') below) supersedes them, ",
                      "with p = ", f3(p5$p_value[1]), " and ",
                      f3(p5$p_value[2]), ": ",
                      verdict(p = p5$p_value,
                              labs = c("masculine-roles", "feminine-roles")))
  md_all <- readLines("revision/results/E2_summary.md")
  stopifnot(sum(grepl(d5_default, md_all, fixed = TRUE)) == 1)
  writeLines(sub(d5_default, d5_clause, md_all, fixed = TRUE),
             "revision/results/E2_summary.md")
  message("(d') permutation over the 5 fold assignments: ", f3(t5), " min")

}

}
