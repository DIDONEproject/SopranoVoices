
# E1_grouped_cv.R: grouped cross-validation of the Case study 1 classifier
# (character gender, all arias) and of the singer's-sex classifier (arias
# with a known singer), plus E8: cluster bootstrap of accuracy differences.
# Answers Reviewer #1 (key area 1) and Reviewer #2 (major comment 1; minor
# comments 2, 4, and 5).
#
# Run from the repository root: Rscript revision/E1_grouped_cv.R
# Outputs: revision/results/E1_*.csv and revision/results/E1_summary.md

source("revision/helpers.R")
suppressPackageStartupMessages(library(randomForest))

## Setup
{

t_start <- Sys.time()
dir.create("revision/results", showWarnings = FALSE)

# Outer folds: 10, or leave-one-group-out when a scheme has 10 groups or
# fewer (drama: 5 groups)
k <- 10

# Fold assignment repeated with seeds 1-5 (drama is deterministic: 1 run)
seeds_rep <- 1:5

# Inner cv.glmnet: 10 folds grouped like the outer ones (y-stratified random
# folds for the random scheme), seeded 42 + outer fold (cv_oof() default)
seed_inner <- 42

# Random forest: 1,000 trees, REDUCED from the paper's 5,000 for cost; mtry
# tuned over 5 values by inner-fold ROC; one repeat (fold seed 1). Inner
# folds from group_folds(), stratified by gender for the character scheme
# like the outer folds: caret::groupKFold() assigns groups to folds with
# replacement and, in a trial run on the first-submission corpus, left 42 of
# 98 inner held-out folds with a single gender under character folds, where
# the ROC is undefined
n_tree <- 1000
n_tune <- 5

# Permutation test (B permutations) and cluster bootstrap (B resamples)
B_perm <- 500
seed_perm <- 987202226
B_boot <- 2000
seed_boot <- 123
mc_cores <- 3

# Schemes per target
schemes_cs1 <- c("random", "composer", "character", "drama", "production",
                 "singer", "text")
schemes_sex <- c("random", "singer", "composer", "production")

tuning <- c(paste0("Outer folds: k = ", k,
                   " (leave-one-drama-out for drama, 5 ",
                   "folds, without the 3 imported Las/Sir arias)"),
            paste0("Fold-assignment repeats: seeds ",
                   paste(seeds_rep, collapse = ", "),
                   " (drama: 1 deterministic run)"),
            paste0("Inner cv.glmnet: 10 folds grouped like the outer ones ",
                   "(random: y-stratified), seed ", seed_inner,
                   " + fold; rules lambda.1se ",
                   "(paper) and lambda.min (sensitivity)"),
            paste0("Random forest: ntree = ", n_tree,
                   " (REDUCED from the paper's 5,000 for cost), mtry over ",
                   n_tune, " values by ROC on inner group_folds() folds ",
                   "(stratified by gender for character folds; ",
                   "caret::groupKFold() can leave one-gender inner folds), ",
                   "fold seed 1 only"),
            paste0("Permutation test: B = ", B_perm, " per variant, seed ",
                   seed_perm),
            paste0("Cluster bootstrap (E8): B = ", B_boot, ", seed ",
                   seed_boot, ", percentile 95% CIs, one-sided p = ",
                   "(1 + #{diff <= 0}) / (B + 1)"),
            paste0("Cores: ", mc_cores))
message(paste0("Tuning choices:\n  ", paste(tuning, collapse = "\n  ")))

# Data. Positive class = second level: Masculine (Gender), Male (Sex)
df_all <- load_corpus()
feats <- select_sop_features(df_all)
stopifnot(length(feats) == 73)
data_cs1 <- mutate(df_all, y = Gender)
data_sex <- droplevels(mutate(filter(df_all, !is.na(Sex)), y = Sex))
stopifnot(nrow(data_cs1) == 1899, nrow(data_sex) == 1615,
          levels(data_cs1$y)[2] == "Masculine", levels(data_sex$y)[2] == "Male")

# Facts behind the tuning text and the summary: 5 dramas plus the 3 imported
# Las/Sir arias, and Masculine the majority class ("always-Masculine")
stopifnot(sum(df_all$AriaOpera %in% c("Las", "Sir")) == 3,
          length(setdiff(unique(df_all$AriaOpera), c("Las", "Sir"))) == 5,
          mean(data_cs1$y == "Masculine") > 0.5)

}

## Fold schemes
{

# Outer folds of a scheme: the rows kept (all but the 3 imported arias for
# the drama scheme), the fold ids, and the grouping variable that also groups
# the inner folds (NULL for random folds). Character folds are assigned
# within gender, so that every fold holds both genders
scheme_folds <- function(d, scheme, seed) {

  keep <- scheme != "drama" | !(d$AriaOpera %in% c("Las", "Sir"))
  d <- d[keep, , drop = FALSE]
  g <- switch(scheme,
              random = NULL,
              composer = d$composer_id,
              character = as.character(d$Character),
              drama = as.character(d$AriaOpera),
              production = d$production,
              singer = d$singer_id,
              text = d$text_id,
              stop("scheme not supported."))
  if (is.null(g)) {

    set.seed(seed)
    fold <- caret::createFolds(d$y, k = k, list = FALSE)

  } else {

    strata <- if (scheme == "character") d$y else NULL
    fold <- group_folds(g = g, k = k, strata = strata, seed = seed)

    # Fold integrity: no group in two folds
    check_folds(fold = fold, g = g)

  }
  return(list(keep = keep, fold = fold, group = g))

}


# Folds whose predictions are, in effect, the training-fold prior: at least
# 95% of the held-out arias get the training majority class (the per-fold
# majority-class baseline of oof_metrics()). Catches lambda_1se at or near
# the null model, and any other collapse onto the intercept
n_prior <- function(oof, col) {

  pos <- levels(oof$y)[2]
  at_prior <- sapply(split(seq_len(nrow(oof)), oof$fold), function(i) {

    mc <- mean(oof$y[-i] == pos) > 0.5
    mean((oof[[col]][i] > 0.5) == mc) >= 0.95

  })
  return(sum(at_prior))

}

}

## Ridge and lasso under every fold scheme
{

runs <- filter(rbind(expand.grid(target = "Gender", scheme = schemes_cs1,
                                 alpha = c(0, 1), seed = seeds_rep,
                                 stringsAsFactors = FALSE),
                     expand.grid(target = "Sex", scheme = schemes_sex,
                                 alpha = c(0, 1), seed = seeds_rep,
                                 stringsAsFactors = FALSE)),
               !(scheme == "drama" & seed > 1))
message("Running ", nrow(runs), " cross-validations (target x scheme x ",
        "model x repeat)")

res <- lapply(seq_len(nrow(runs)), function(i) {

  r <- runs[i, ]
  d <- if (r$target == "Gender") data_cs1 else data_sex
  sf <- scheme_folds(d = d, scheme = r$scheme, seed = r$seed)
  d_x <- d[sf$keep, c(feats, "y"), drop = FALSE]
  message("[", i, "/", nrow(runs), "] ", r$target, ", ", r$scheme,
          ", alpha = ", r$alpha, ", seed = ", r$seed)
  cv <- cv_oof(df = d_x, fold = sf$fold, alpha = r$alpha,
               inner_group = sf$group, seed = seed_inner, mc_cores = mc_cores)
  id <- tibble(target = r$target, scheme = r$scheme,
               model = ifelse(r$alpha == 0, "ridge", "lasso"), seed = r$seed)
  metrics <- mutate(oof_metrics(oof = cv$oof)$summary,
                    n_prior = ifelse(rule == "p_1se",
                                     n_prior(oof = cv$oof, col = "p_1se"),
                                     n_prior(oof = cv$oof, col = "p_min")),
                    n_null_1se = sum(cv$folds$null_1se),
                    n_folds = nrow(cv$folds),
                    n_one_class = sum(cv$folds$one_class_test))
  list(metrics = bind_cols(id, metrics), folds = bind_cols(id, cv$folds),
       oof = mutate(cv$oof,
                    group = if (is.null(sf$group)) NA else sf$group[row]))

})

# Keys of the stored out-of-fold tables
names(res) <- paste(runs$target, runs$scheme,
                    ifelse(runs$alpha == 0, "ridge", "lasso"), runs$seed,
                    sep = "_")
runs_metrics <- mutate(bind_rows(lapply(res, `[[`, "metrics")),
                       rule = ifelse(rule == "p_1se", "lambda_1se",
                                     "lambda_min"))
runs_folds <- bind_rows(lapply(res, `[[`, "folds"))
write.csv(runs_metrics, "revision/results/E1_runs.csv", row.names = FALSE)
write.csv(runs_folds, "revision/results/E1_folds.csv", row.names = FALSE)

}

## Random forest under character and composer folds
{

# Replicates the per-fold loop of cv_oof(): recipe prepped on the training
# fold, inner folds grouped (and, for characters, stratified) like the outer
# ones, mtry tuned by ROC as in the qmd's rf-fit chunk
rf_oof <- function(d, scheme, seed) {

  sf <- scheme_folds(d = d, scheme = scheme, seed = seed)
  d_x <- d[sf$keep, c(feats, "y"), drop = FALSE]
  fold <- sf$fold
  run_fold <- function(f) {

    in_train <- fold != f
    train <- d_x[in_train, , drop = FALSE]
    test <- d_x[!in_train, , drop = FALSE]
    prep_f <- prep(preprocess_recipe(data = train))
    X_train <- as.matrix(select(bake(prep_f, new_data = NULL), -y))
    X_test <- as.matrix(select(bake(prep_f, new_data = test), -y))

    # Inner grouped folds as caret index lists. caret scores a one-class
    # held-out fold with ROC = NA and averages over the rest, so count them
    strata <- if (scheme == "character") train$y else NULL
    fid <- group_folds(g = sf$group[in_train], k = k, strata = strata,
                       seed = seed_inner + f)
    index <- lapply(sort(unique(fid)), function(j) which(fid != j))
    one_class <- sapply(index, function(i) length(unique(train$y[-i])) < 2)

    # caret seeds as in the qmd: one vector per resample plus the final fit
    rf_seeds <- c(lapply(seq_along(index), function(i) rep(i, n_tune)),
                  list(999L))
    ctrl <- trainControl(method = "cv", index = index, classProbs = TRUE,
                         summaryFunction = twoClassSummary, seeds = rf_seeds,
                         returnResamp = "all", allowParallel = FALSE)
    rf <- suppressWarnings(train(x = X_train, y = train$y, method = "rf",
                                 metric = "ROC", trControl = ctrl,
                                 tuneLength = n_tune, ntree = n_tree))
    p_rf <- predict(rf, newdata = X_test, type = "prob")[, levels(train$y)[2]]
    list(oof = tibble(row = which(!in_train), fold = f, y = test$y,
                      p_rf = p_rf),
         info = tibble(fold = f, mtry = rf$bestTune$mtry,
                       n_inner = length(index),
                       n_inner_one_class = sum(one_class),
                       n_na_roc = sum(is.na(rf$resample$ROC))))

  }
  out <- parallel::mclapply(sort(unique(fold)), run_fold,
                            mc.cores = mc_cores)
  oof <- mutate(arrange(bind_rows(lapply(out, `[[`, "oof")), row),
                group = sf$group[row])
  info <- bind_rows(lapply(out, `[[`, "info"))
  message("rf_oof (", scheme, "): ntree = ", n_tree, "; inner one-class ",
          "held-out folds: ", sum(info$n_inner_one_class), " of ",
          sum(info$n_inner), "; NA ROC resamples (all mtry): ",
          sum(info$n_na_roc))

  # Result
  return(list(oof = oof, info = info))

}

t_rf <- Sys.time()
rf_res <- lapply(c(character = "character", composer = "composer"),
                 function(s) rf_oof(d = data_cs1, scheme = s, seed = 1))
t_rf <- difftime(Sys.time(), t_rf, units = "mins")
rf_metrics <- bind_rows(lapply(names(rf_res), function(s) {

  mutate(oof_metrics(oof = rf_res[[s]]$oof, rule = "p_rf")$summary,
         target = "Gender", scheme = s, model = "rf", seed = 1,
         rule = "none",
         n_prior = n_prior(oof = rf_res[[s]]$oof, col = "p_rf"),
         n_null_1se = NA, n_folds = k,
         n_one_class = 0L)

}))
rf_folds <- bind_rows(lapply(names(rf_res), function(s) {

  mutate(rf_res[[s]]$info, scheme = s, .before = 1)

}))
write.csv(rf_folds, "revision/results/E1_rf_folds.csv", row.names = FALSE)
message("Random forest time: ", round(t_rf, 1), " min")

}

## Summary over repeats
{

metrics <- summarise(group_by(bind_rows(runs_metrics, rf_metrics), target,
                              scheme, model, rule),
                     n_rep = n(),
                     acc_sd = sd(acc), bal_acc_sd = sd(bal_acc),
                     macro_f1_sd = sd(macro_f1), auc_sd = sd(auc),
                     acc_mc_sd = sd(acc_mc),
                     acc = mean(acc), bal_acc = mean(bal_acc),
                     macro_f1 = mean(macro_f1), auc = mean(auc),
                     acc_mc = mean(acc_mc),
                     n_prior = sum(n_prior), n_null_1se = sum(n_null_1se),
                     n_folds = sum(n_folds), n_one_class = sum(n_one_class),
                     .groups = "drop")
metrics <- mutate(select(metrics, target, scheme, model, rule, n_rep, acc,
                         acc_sd, bal_acc, bal_acc_sd, macro_f1, macro_f1_sd,
                         auc, auc_sd, acc_mc, acc_mc_sd, n_prior, n_null_1se,
                         n_folds, n_one_class),
                  scheme = factor(scheme, levels = schemes_cs1),
                  model = factor(model, levels = c("ridge", "lasso", "rf")))
metrics <- mutate(arrange(metrics, target, scheme, model, rule),
                  scheme = as.character(scheme), model = as.character(model))
write.csv(metrics, "revision/results/E1_metrics.csv", row.names = FALSE)
print(as.data.frame(metrics), digits = 3)

}

## Character-level permutation test
{

# Leave-character-out ridge, fold seed 1. The recipe never uses y, so it is
# prepped once per fold and only cv.glmnet is refitted per permutation, with
# the inner folds of cv_oof()
t_perm <- Sys.time()
d_x <- data_cs1[, c(feats, "y")]
sf <- scheme_folds(d = data_cs1, scheme = "character", seed = 1)
chars <- unique(sf$group)
gender_char <- d_x$y[match(chars, sf$group)]
fold_char <- sf$fold[match(chars, sf$group)]
stopifnot(length(chars) == 32, sum(gender_char == "Masculine") == 20)
design <- lapply(seq_len(k), function(f) {

  in_train <- sf$fold != f
  prep_f <- prep(preprocess_recipe(data = d_x[in_train, ]))
  list(in_train = in_train,
       X_train = as.matrix(select(bake(prep_f, new_data = NULL), -y)),
       X_test = as.matrix(select(bake(prep_f, new_data = d_x[!in_train, ]),
                                 -y)),
       foldid = group_folds(g = sf$group[in_train], k = k,
                            seed = seed_inner + f))

})

# Pooled out-of-fold accuracy and fold-averaged AUC (as in oof_metrics()) at
# both rules for character-level labels. Accuracy is the requested
# statistic; the AUC is added because accuracy under grouped folds is driven
# by the fold intercepts, which permutation moves too
perm_stat <- function(lab_char) {

  y <- factor(lab_char[match(sf$group, chars)], levels = levels(d_x$y))
  hit_min <- hit_1se <- logical(nrow(d_x))
  auc_min <- auc_1se <- rep(NA_real_, k)
  n_null <- 0
  for (f in seq_len(k)) {

    dsg <- design[[f]]
    cv <- cv.glmnet(x = dsg$X_train, y = y[dsg$in_train],
                    family = "binomial", alpha = 0, foldid = dsg$foldid)
    y_test <- y[!dsg$in_train] == "Masculine"
    p_min <- drop(predict(cv, newx = dsg$X_test, s = "lambda.min",
                          type = "response"))
    p_1se <- drop(predict(cv, newx = dsg$X_test, s = "lambda.1se",
                          type = "response"))
    hit_min[!dsg$in_train] <- (p_min > 0.5) == y_test
    hit_1se[!dsg$in_train] <- (p_1se > 0.5) == y_test
    if (any(y_test) && !all(y_test)) {

      y_fac <- factor(y_test, levels = c(FALSE, TRUE))
      auc_min[f] <- auc_binary(y = y_fac, p_hat = p_min)
      auc_1se[f] <- auc_binary(y = y_fac, p_hat = p_1se)

    }
    n_null <- n_null + (cv$lambda.1se >= max(cv$lambda))

  }
  c(acc_1se = mean(hit_1se), acc_min = mean(hit_min),
    auc_1se = mean(auc_1se, na.rm = TRUE),
    auc_min = mean(auc_min, na.rm = TRUE), n_null_1se = n_null,
    n_auc_na = sum(is.na(auc_1se)), share_masc = mean(y == "Masculine"))

}

# The observed labels reproduce the cv_oof() run exactly
obs <- perm_stat(lab_char = gender_char)
obs_run <- filter(runs_metrics, target == "Gender", scheme == "character",
                  model == "ridge", seed == 1)
for (r in c("1se", "min")) {

  o_r <- obs_run[obs_run$rule == paste0("lambda_", r), ]
  stopifnot(abs(obs[paste0("acc_", r)] - o_r$acc) < 1e-12,
            abs(obs[paste0("auc_", r)] - o_r$auc) < 1e-12)

}

# Two permutation schemes, B each:
# - "free": the 20/12 labels permuted among all 32 characters, folds fixed
#   (as requested). Not exact: the observed folds are stratified by the true
#   gender, while permuted labels are spread unevenly over the folds (and a
#   test fold may then hold one gender: its AUC is undefined and skipped).
# - "within_fold": labels permuted among the characters of each fold, which
#   keeps 2 masculine characters per fold. Given folds assigned at random
#   within gender, this is the exact conditional permutation distribution
set.seed(seed_perm)
perm_free <- replicate(B_perm, sample(gender_char), simplify = FALSE)
perm_within <- replicate(B_perm, {

  lab <- gender_char
  for (f in seq_len(k)) {

    i <- which(fold_char == f)
    lab[i] <- lab[i][sample.int(length(i))]

  }
  lab

}, simplify = FALSE)
stat_perm <- bind_rows(lapply(c(free = "free", within_fold = "within_fold"),
                              function(v) {

  labs <- if (v == "free") perm_free else perm_within
  out <- parallel::mclapply(labs, perm_stat, mc.cores = mc_cores)
  mutate(as_tibble(do.call(rbind, out)), variant = v, b = seq_along(out),
         .before = 1)

}))
write.csv(stat_perm, "revision/results/E1_permutation.csv", row.names = FALSE)
perm_summary <- arrange(bind_rows(lapply(c("acc_1se", "acc_min", "auc_1se",
                                           "auc_min"), function(st) {

  summarise(group_by(stat_perm, variant),
            statistic = st, B = n(), observed = obs[st],
            perm_mean = mean(.data[[st]]),
            perm_q95 = quantile(.data[[st]], probs = 0.95, names = FALSE),
            p_value = (1 + sum(.data[[st]] >= obs[st])) / (n() + 1),
            mean_null_1se_folds = mean(n_null_1se),
            total_auc_na_folds = sum(n_auc_na),
            .groups = "drop")

})), statistic, variant)
write.csv(perm_summary, "revision/results/E1_permutation_summary.csv",
          row.names = FALSE)
print(as.data.frame(perm_summary), digits = 3)
t_perm <- difftime(Sys.time(), t_perm, units = "mins")
message("Permutation test time: ", round(t_perm, 1), " min")

}

## Mean out-of-fold P(masculine) per character
{

# Character scheme, fold seed 1, ridge. Under grouped folds the training
# share of masculine arias moves with the held-out fold, and a shrunken
# model predicts close to it: p - train_prev is the feature-driven shift
oof_ch <- res[["Gender_character_ridge_1"]]$oof
train_prev <- sapply(seq_len(k), function(f) {

  mean(oof_ch$y[oof_ch$fold != f] == "Masculine")

})
# Modal rank tier of each character
tier_char <- tapply(as.character(data_cs1$rank3), data_cs1$Character,
                    function(x) names(which.max(table(x))))
char_probs <- arrange(mutate(summarise(group_by(oof_ch, Character = group,
                                                gender = y, fold),
                                       n_arias = n(),
                                       mean_p_1se = mean(p_1se),
                                       mean_p_min = mean(p_min),
                                       .groups = "drop"),
                             tier = tier_char[Character],
                             train_prev = train_prev[fold],
                             shift_1se = mean_p_1se - train_prev,
                             shift_min = mean_p_min - train_prev),
                      desc(mean_p_1se))
write.csv(char_probs, "revision/results/E1_character_probs.csv",
          row.names = FALSE)
print(as.data.frame(char_probs), digits = 3)

}

## E8: cluster bootstrap of accuracy differences
{

# Out-of-fold correctness per aria for each model (fold seed 1), the per-fold
# majority class (majority of the training folds, as in oof_metrics()), and
# the global majority class (Masculine, the paper's MC reference)
boot_scheme <- function(scheme) {

  o_r <- res[[paste0("Gender_", scheme, "_ridge_1")]]$oof
  o_l <- res[[paste0("Gender_", scheme, "_lasso_1")]]$oof
  o_f <- rf_res[[scheme]]$oof
  stopifnot(identical(o_r$row, o_l$row), identical(o_r$row, o_f$row),
            identical(o_r$fold, o_f$fold))
  y_pos <- o_r$y == "Masculine"
  mc_fold <- sapply(seq_len(k), function(f) mean(y_pos[o_r$fold != f]) > 0.5)
  correct <- cbind(ridge_1se = (o_r$p_1se > 0.5) == y_pos,
                   ridge_min = (o_r$p_min > 0.5) == y_pos,
                   lasso_1se = (o_l$p_1se > 0.5) == y_pos,
                   lasso_min = (o_l$p_min > 0.5) == y_pos,
                   rf = (o_f$p_rf > 0.5) == y_pos,
                   mc_fold = mc_fold[o_r$fold] == y_pos,
                   mc_global = (mean(y_pos) > 0.5) == y_pos)

  # Resample whole groups (characters or composers) with replacement; the
  # same draws serve every comparison
  S <- rowsum(correct * 1, group = o_r$group)
  N <- drop(rowsum(rep(1, nrow(correct)), group = o_r$group))
  set.seed(seed_boot)
  counts <- t(replicate(B_boot, tabulate(sample.int(nrow(S), replace = TRUE),
                                         nbins = nrow(S))))
  acc_b <- (counts %*% S) / drop(counts %*% N)
  comps <- rbind(c("ridge_1se", "mc_fold"), c("ridge_min", "mc_fold"),
                 c("lasso_1se", "mc_fold"), c("lasso_min", "mc_fold"),
                 c("rf", "mc_fold"),
                 c("ridge_1se", "mc_global"), c("ridge_min", "mc_global"),
                 c("lasso_1se", "mc_global"), c("lasso_min", "mc_global"),
                 c("rf", "mc_global"),
                 c("rf", "ridge_1se"), c("rf", "ridge_min"))
  bind_rows(lapply(seq_len(nrow(comps)), function(j) {

    a <- comps[j, 1]
    b <- comps[j, 2]
    diff_b <- acc_b[, a] - acc_b[, b]
    tibble(scheme = scheme, comparison = paste(a, "-", b),
           n_groups = nrow(S),
           acc_a = mean(correct[, a]), acc_b = mean(correct[, b]),
           diff_pts = 100 * (acc_a - acc_b),
           ci_low_pts = 100 * quantile(diff_b, probs = 0.025, names = FALSE),
           ci_up_pts = 100 * quantile(diff_b, probs = 0.975, names = FALSE),
           p_one_sided = (1 + sum(diff_b <= 0)) / (B_boot + 1))

  }))

}
boot_res <- bind_rows(lapply(c("character", "composer"), boot_scheme))
write.csv(boot_res, "revision/results/E1_bootstrap.csv", row.names = FALSE)
print(as.data.frame(boot_res), digits = 3)

}

## Summary
{

t_total <- difftime(Sys.time(), t_start, units = "mins")
fmt <- function(m, s) {

  ifelse(is.na(s), sprintf("%.3f", m), sprintf("%.3f (%.3f)", m, s))

}
tab <- select(mutate(metrics, rule = sub("lambda_", "", rule),
                     acc = fmt(acc, acc_sd),
                     bal_acc = fmt(bal_acc, bal_acc_sd),
                     macro_f1 = fmt(macro_f1, macro_f1_sd),
                     auc = fmt(auc, auc_sd),
                     acc_mc = fmt(acc_mc, acc_mc_sd),
                     prior = paste0(n_prior, "/", n_folds),
                     null_1se = ifelse(model == "rf", "",
                                       paste0(n_null_1se, "/", n_folds))),
              target, scheme, model, rule, reps = n_rep, auc, acc, bal_acc,
              macro_f1, acc_mc, prior, null_1se)
tab_perm <- select(perm_summary, statistic, variant, B, observed, perm_mean,
                   perm_q95, p_value, mean_null_1se_folds)
tab_boot <- select(boot_res, scheme, comparison, diff_pts, ci_low_pts,
                   ci_up_pts, p_one_sided)

# Key numbers for the bullets
get <- function(tg, sc, mo, ru, col = "acc") {

  metrics[[col]][metrics$target == tg & metrics$scheme == sc &
                   metrics$model == mo & metrics$rule == ru]

}

# AUC by scheme, and its change from random folds, for a target and rule
auc_line <- function(tg, ru) {

  a <- filter(metrics, target == tg, model == "ridge", rule == ru)
  a$delta <- a$auc - a$auc[a$scheme == "random"]
  worst <- a$scheme[which.min(a$delta)]
  paste0(paste0(a$scheme, " ", sprintf("%.3f", a$auc),
                ifelse(a$scheme == "random", "",
                       sprintf(" (%+.3f)", a$delta)), collapse = ", "),
         "; largest drop: ", worst)

}
lam_med <- summarise(group_by(filter(runs_folds, target == "Gender",
                                     model == "ridge"), scheme),
                     med = median(lambda_1se), .groups = "drop")
n_null_ch <- filter(metrics, target == "Gender", scheme == "character",
                    model == "ridge", rule == "lambda_1se")
p_get <- function(st, v) {

  perm_summary$p_value[perm_summary$statistic == st &
                         perm_summary$variant == v]

}
b_line <- function(sc, cmp) {

  b <- boot_res[boot_res$scheme == sc & boot_res$comparison == cmp, ]
  sprintf("%+.1f points (95%% CI %.1f to %.1f; p = %.3f)", b$diff_pts,
          b$ci_low_pts, b$ci_up_pts, b$p_one_sided)

}
char_against <- filter(char_probs,
                       sign(shift_min) != ifelse(gender == "Masculine", 1, -1))
against_txt <- paste0(char_against$Character, " (", char_against$gender,
                      ", ", char_against$tier, ", ", char_against$n_arias,
                      " arias)", collapse = "; ")
bullets <- c(paste0("Character gender, ridge fold-averaged AUC (mean over ",
                    "repeats; change from random folds). lambda_1se: ",
                    auc_line(tg = "Gender", ru = "lambda_1se"),
                    ". lambda_min: ",
                    auc_line(tg = "Gender", ru = "lambda_min"), "."),
             sprintf(paste0("Headline for leave-character-out (ridge): ",
                            "fold-averaged AUC %.3f (lambda_min) / %.3f ",
                            "(lambda_1se) and lambda_min accuracy %.3f ",
                            "(balanced %.3f). The paper's lambda_1se rule ",
                            "reaches accuracy %.3f (balanced %.3f), %s ",
                            "chance, against %.3f for the per-fold majority ",
                            "class and %.3f for always-Masculine. The gender ",
                            "is constant within character and characters ",
                            "differ in size, so holding out masculine-heavy ",
                            "characters lowers the training share of ",
                            "masculine arias (and vice versa): the training ",
                            "prior moves against the held-out characters' ",
                            "gender, and a heavily shrunken model predicts ",
                            "that prior. ",
                            "lambda_1se was the null model in %d of %d folds, ",
                            "and the predictions collapsed onto the training ",
                            "prior (>= 95%% of held-out arias in the training ",
                            "majority class) in %d of %d folds at lambda_1se ",
                            "vs. %d at lambda_min; median lambda_1se %.2f vs. ",
                            "%.2f under random folds. The AUC is immune to ",
                            "the prior shift; the balanced accuracy only ",
                            "partly (threshold 0.5)."),
                     get("Gender", "character", "ridge", "lambda_min", "auc"),
                     get("Gender", "character", "ridge", "lambda_1se", "auc"),
                     get("Gender", "character", "ridge", "lambda_min"),
                     get("Gender", "character", "ridge", "lambda_min",
                         "bal_acc"),
                     get("Gender", "character", "ridge", "lambda_1se"),
                     get("Gender", "character", "ridge", "lambda_1se",
                         "bal_acc"),
                     ifelse(get("Gender", "character", "ridge",
                                "lambda_1se") < 0.5, "below", "not below"),
                     get("Gender", "character", "ridge", "lambda_1se",
                         "acc_mc"),
                     mean(data_cs1$y == "Masculine"),
                     n_null_ch$n_null_1se, n_null_ch$n_folds,
                     get("Gender", "character", "ridge", "lambda_1se",
                         "n_prior"),
                     n_null_ch$n_folds,
                     get("Gender", "character", "ridge", "lambda_min",
                         "n_prior"),
                     lam_med$med[lam_med$scheme == "character"],
                     lam_med$med[lam_med$scheme == "random"]),
             sprintf(paste0("Character-level permutation test ",
                            "(leave-character-out ridge, fold seed 1, B = %d ",
                            "per variant). Within-fold (exact) permutation: ",
                            "accuracy p = %.3f (lambda_1se) and %.3f ",
                            "(lambda_min); AUC p = %.3f and %.3f. Free ",
                            "permutation with fixed folds: accuracy p = %.3f ",
                            "and %.3f; AUC p = %.3f and %.3f. Accuracy is not ",
                            "a valid permutation statistic here: characters ",
                            "differ in size, so permuting their labels moves ",
                            "the aria-level masculine share (%.2f-%.2f over ",
                            "the permutations, %.2f observed), and with it ",
                            "the null accuracy (lambda_min: mean %.3f, ",
                            "observed %.3f). The AUC ignores the class ",
                            "balance and is the test to report."),
                     B_perm,
                     p_get("acc_1se", "within_fold"),
                     p_get("acc_min", "within_fold"),
                     p_get("auc_1se", "within_fold"),
                     p_get("auc_min", "within_fold"),
                     p_get("acc_1se", "free"), p_get("acc_min", "free"),
                     p_get("auc_1se", "free"), p_get("auc_min", "free"),
                     min(stat_perm$share_masc), max(stat_perm$share_masc),
                     obs["share_masc"], mean(stat_perm$acc_min),
                     obs["acc_min"]),
             paste0("Singer's sex, ridge fold-averaged AUC. lambda_1se: ",
                    auc_line(tg = "Sex", ru = "lambda_1se"), ". lambda_min: ",
                    auc_line(tg = "Sex", ru = "lambda_min"), "."),
             paste0("E8 (cluster bootstrap over characters/composers). ",
                    "RF minus ridge: character folds ",
                    b_line("character", "rf - ridge_1se"),
                    " vs. lambda_1se and ",
                    b_line("character", "rf - ridge_min"),
                    " vs. lambda_min; composer folds ",
                    b_line("composer", "rf - ridge_1se"), " and ",
                    b_line("composer", "rf - ridge_min"), ". Ridge minus ",
                    "always-Masculine: character folds ",
                    b_line("character", "ridge_1se - mc_global"),
                    " (lambda_1se) and ",
                    b_line("character", "ridge_min - mc_global"),
                    " (lambda_min); composer folds ",
                    b_line("composer", "ridge_1se - mc_global"), " and ",
                    b_line("composer", "ridge_min - mc_global"), ". The ",
                    "paper's \"competitive\" must become the test result ",
                    "quoted with its CI (\"no significant difference\" only ",
                    "where the CI covers 0): non-significance is not ",
                    "equivalence."),
             sprintf(paste0("Characters whose mean out-of-fold P(masculine) ",
                            "at lambda_min moves against their gender ",
                            "relative to the fold's training share of ",
                            "masculine arias: %s."),
                     ifelse(nrow(char_against) == 0, "none", against_txt)))
md <- c("# E1: grouped cross-validation (and E8)",
        "",
        paste0("Generated by `revision/E1_grouped_cv.R` on ", Sys.Date(),
               "; run time ", round(t_total, 1), " min."),
        "",
        "## Tuning choices",
        "",
        paste0("- ", tuning),
        "",
        "## Performance by target, fold scheme, model, and lambda rule",
        "",
        paste0("Mean (sd over repeats). auc, bal_acc, and macro_f1 averaged ",
               "over folds (AUC never pooled across grouped folds); acc and ",
               "acc_mc pooled over folds. acc_mc: per-fold majority class of ",
               "the training folds. prior: folds where at least 95% of the ",
               "held-out arias get the training majority class (predictions ",
               "collapsed onto the training prior) / folds run. null_1se: ",
               "folds with lambda_1se at the top of the path (null model) / ",
               "folds run. For grouped schemes the fold-averaged AUC is the ",
               "metric to lead with: the accuracies, and partly the balanced ",
               "accuracy (threshold 0.5), move with the training prior, which ",
               "grouped folds shift against the held-out groups."),
        "",
        knitr::kable(tab, format = "pipe"),
        "",
        paste0("## Character-level permutation test ",
               "(leave-character-out ridge, seed 1)"),
        "",
        knitr::kable(tab_perm, format = "pipe", digits = 3),
        "",
        "## E8: cluster bootstrap of accuracy differences (fold seed 1)",
        "",
        paste0("Differences in accuracy points; percentile 95% CI over ",
               "B = ", B_boot, " resamples of whole characters/composers; ",
               "one-sided p (H1: first model better). mc_fold: per-fold ",
               "majority class; mc_global: always Masculine."),
        "",
        knitr::kable(tab_boot, format = "pipe", digits = 3),
        "",
        "## Conclusions",
        "",
        paste0("- ", bullets))
writeLines(md, "revision/results/E1_summary.md")
message("E1 done in ", round(t_total, 1), " min")

}
