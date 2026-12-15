
# helpers.R: shared machinery of case_studies.qmd and of the revision
# analyses (revision/E*.R). Source it from the repository root:
#   source("revision/helpers.R")
#
# auc_binary(), logistic_ridge_ci(), alt(), drop_terms, categorical_terms,
# select_sop_features(), f1(), boot_acc(), and preprocess_recipe() are the
# former "functions" and "recipes" chunks of case_studies.qmd, which now
# sources this file; logistic_ridge_ci() gained the cluster-robust covariance
# of the revision. load_corpus(), group_folds(), check_folds(), cv_oof(), and
# oof_metrics() were written for the revision analyses (phase 1,
# 2026-10-08). The functions from scheme_folds() on are extracted from
# E1_grouped_cv.R (Case study 1), E2_disentangle.R, and E3_contrasts.R (Case
# study 2) for case_studies.qmd: the global settings of the E-scripts became
# arguments, with the E-script values as defaults. The E-scripts keep their
# own definitions and are not modified, so that they rerun as in phase 1.

suppressPackageStartupMessages({

  library(dplyr)
  library(recipes)
  library(rsample)
  library(yardstick)
  library(glmnet)
  library(caret)
  library(tibble)

})


# Compute the AUC of a binary classifier.
auc_binary <- function(y, p_hat) {

  roc_auc_vec(truth = y, estimate = drop(p_hat), event_level = "second")

}


# Confidence intervals for the coefficients of a logistic ridge fit.
#
# X: design matrix (n x p), WITHOUT an intercept column (added internally)
# beta_hat: vector of coefficients (length p + 1), intercept first
# lambda: penalty parameter in "theory" scale: (X'X + 2 * lambda * I)
#         If the input of lambda is that from glmnet, then set
#         lambda = n * lambda_glmnet / 2
# level: confidence level, default 0.95
# m: Bonferroni family size for the slope intervals; NULL (default) gives
#    marginal intervals. The intercept is not a tested hypothesis and always
#    receives the marginal interval.
# y: response (factor with the positive class second, or 0/1), only needed
#    for the cluster-robust covariance (ADDITION, see below)
# cluster: cluster id per row for a cluster-robust covariance; NULL (default)
#          gives the model-based covariance of the qmd (ADDITION)
# Value: a tibble with one row per coefficient, intercept first
#
# Note: the recipe standardizes every baked column (numerics and dummy
# indicators alike) to unit sample sd, so glmnet's internal standardization
# (1 / n variance) rescales all columns by the same sqrt((n - 1) / n) factor
# and the uniform 2 * lambda penalty below matches glmnet's effective
# per-column penalty up to that common, asymptotically negligible factor.
logistic_ridge_ci <- function(X, beta_hat, lambda, level = 0.95, m = NULL,
                              y = NULL, cluster = NULL) {

  p <- ncol(X)

  # Design matrix with intercept column, matching beta_hat
  X1 <- cbind("(Intercept)" = 1, X)

  # Binomial weights of the Fisher information
  eta_hat <- drop(X1 %*% beta_hat)
  p_hat <- 1 / (1 + exp(-eta_hat))
  w_hat <- p_hat * (1 - p_hat)

  # Asymptotic covariance from Le Cessie & Van Houwelingen (1992, p. 194;
  # https://www.jstor.org/stable/2347628)
  # with the 2 * lambda ridge penalty and the intercept unpenalized.
  # crossprod(X1 * sqrt(w_hat)) avoids the dense n x n weight matrix
  XtWX <- crossprod(X1 * sqrt(w_hat))
  pen <- diag(c(0, rep(2 * lambda, p)))
  XtWX_lambda_inv <- solve(XtWX + pen)

  # ADDITION (revision, E5): the "meat" of the sandwich. Model-based, it is
  # the information XtWX (as in the qmd). Cluster-robust, it is the outer
  # product of the cluster-summed per-aria estimating functions of the
  # penalized problem, with the usual G / (G - 1) factor. At the ridge
  # solution the likelihood scores x_i (y_i - p_i) sum to the penalty
  # gradient 2 lambda (0, beta_{-1}), which does not vanish at fixed lambda
  # (on this scale, lambda = n * lambda_glmnet / 2 grows with n). So each
  # aria's score is centred at its share of that gradient,
  # 2 lambda (0, beta_{-1}) / n; uncentred, the meat would be inflated by
  # sum_g n_g^2 c c', with c the per-aria share. The centred scores sum to
  # zero up to glmnet's (n - 1) / n standardization factor (see the note
  # above) and its convergence tolerance
  if (is.null(cluster)) {

    meat <- XtWX

  } else {

    stopifnot(!is.null(y), length(y) == nrow(X), length(cluster) == nrow(X))
    y_num <- if (is.factor(y)) as.numeric(y == levels(y)[2]) else as.numeric(y)
    pen_grad <- c(0, 2 * lambda * as.numeric(beta_hat)[-1]) / nrow(X)
    scores <- rowsum(sweep(X1 * (y_num - p_hat), 2, pen_grad),
                     group = as.character(cluster))
    n_cl <- nrow(scores)
    meat <- crossprod(scores) * n_cl / (n_cl - 1)
    message("logistic_ridge_ci: cluster-robust covariance with ", n_cl,
            " clusters")

    # The meat has rank at most n_cl, so with no more clusters than
    # coefficients the covariance is singular (E5: 32 characters for 34
    # coefficients) and the standard errors are not usable.
    if (n_cl <= p + 1) {

      warning("logistic_ridge_ci: ", n_cl, " clusters for ", p + 1,
              " coefficients; the cluster-robust covariance is singular.")

    }

  }
  asymp_var <- XtWX_lambda_inv %*% meat %*% XtWX_lambda_inv

  # z-based CIs; slope intervals Bonferroni-adjusted when m is given
  se <- sqrt(diag(asymp_var))
  alpha <- 1 - level
  alpha_slopes <- if (is.null(m)) alpha else alpha / m
  zcrit <- qnorm(1 - c(alpha, rep(alpha_slopes, p)) / 2)
  est <- as.numeric(beta_hat)
  ci_low <- est - zcrit * se
  ci_up <- est + zcrit * se

  # Adjusted p-values are Bonferroni on the slopes, NA for the intercept
  slope_names <- colnames(X) %||% paste0("x", seq_len(p))

  # Return a tibble
  tibble(term = c("(Intercept)", slope_names),
         estimate = est,
         std_error = se,
         ci_low = ci_low,
         ci_up = ci_up,
         z_value = estimate / std_error,
         p_value = 2 * pnorm(-abs(z_value)),
         p_value_adj = c(NA, pmin(1, (if (is.null(m)) 1 else m) *
                                    p_value[-1])))

}


# Collapse a set of regex alternatives into a single pattern
alt <- function(...) paste(c(...), collapse = "|")

# Windowed, count/sum, note-name, and syllable columns to exclude
drop_terms <- c("_win_", "Count", "Sum", "Notes", "SoundingMeasures",
                "PartSop_Syllables")

# Categorical or degenerate interval columns excluded from the feature set
categorical_terms <- c("PartSop_Degree", "PartSop_IntervalM",
                       "PartSop_IntervalP", "PartSop_Intervald",
                       "PartSop_Intervalm", "PartSop_MeanInterval",
                       "PartSop_SmallestIntervalAsc",
                       "PartSop_LargestIntervalDesc",
                       "PartSop_IntervalA.2_Per", "PartSop_IntervalA.4_Per",
                       "PartSop_IntervalA.5_Per", "PartSop_IntervalA1_Per",
                       "PartSop_IntervalA11_Per", "PartSop_IntervalA2_Per",
                       "PartSop_IntervalA3_Per", "PartSop_IntervalA4_Per",
                       "PartSop_IntervalA5_Per", "PartSop_IntervalA6_Per",
                       "PartSop_IntervalA8_Per", "PartSop_IntervalA.8_Per",
                       "PartSop_IntervalA9_Per")


# Columns first extracted in the 2026-11-14 musif run and never part of the
# study's feature set: the per-quarter variants, the dynamics gradients, the
# smallest semitone counts, the augmented eleventh, and the categorical
# names of the largest/smallest intervals. Kept out so that the feature set
# is the study's original one minus the 13 descriptors that the new
# extraction no longer computes (acceleration, speed at steps 0.125, 0.5, 4,
# and 8, and the trimmed intervallic difference/ratio)
unstudied_terms <- c("Quarters$", "PartSop_DynAbruptness", "PartSop_DynGrad",
                     "PartSop_SmallestSemitones(Asc|Desc)$",
                     "PartSop_IntervalA.11_Per", "PartSop_LargestIntervalAll",
                     "PartSop_LargestIntervalAsc",
                     "PartSop_SmallestIntervalDesc")


# Names of the non-categorical soprano features considered in the study:
# the PartSop_* columns minus the windowed/count/note-name/syllable columns,
# the note-name variants of the highest/lowest notes, the categorical
# interval descriptors, and the columns never studied (73 features).
select_sop_features <- function(df) {

  feats <- grep("^PartSop_", colnames(df), value = TRUE)
  feats <- feats[!grepl(alt(drop_terms), feats)]
  feats <- feats[!grepl("^PartSop_HighestNote($|_)|^PartSop_LowestNote($|_)",
                        feats)]
  feats <- feats[!grepl(alt(unstudied_terms), feats)]
  feats[!grepl(alt(categorical_terms), feats)]

}


# Compute the aggregated F1 score of a classifier
f1 <- function(y, y_hat, average = c("macro", "weighted")) {

  # Ensure same factor levels
  y <- factor(y)
  y_hat <- factor(y_hat, levels = levels(y))
  classes <- levels(y)
  n <- length(y)
  f1_per_class <- numeric(length(classes))
  weights <- numeric(length(classes))

  # Compute F1 score for each class
  for (i in seq_along(classes)) {

    cls <- classes[i]
    tp <- sum(y_hat == cls & y == cls)
    fp <- sum(y_hat == cls & y != cls)
    fn <- sum(y_hat != cls & y == cls)
    precision <- ifelse(tp + fp == 0, 0, tp / (tp + fp))
    recall <- ifelse(tp + fn == 0, 0, tp / (tp + fn))
    f1_cls <- ifelse(precision + recall == 0,
                     0,
                     2 * precision * recall / (precision + recall))
    f1_per_class[i] <- f1_cls
    weights[i] <- sum(y == cls) / n

  }

  # Aggregation of F1 scores
  average <- match.arg(average)
  if (average == "macro") {

    return(mean(f1_per_class))

  } else {

    return(sum(weights * f1_per_class))

  }

}


# Bootstrap distribution of the accuracy of a classifier
boot_acc <- function(true_labels, pred_labels, n_boot = 1000, seed = 123) {

  # It is key to ensure the same bootstrap samples are used
  # for different applications of the function for different models
  set.seed(seed)
  n <- length(true_labels)
  acc <- numeric(n_boot)
  for (i in seq_len(n_boot)) {

    indices <- sample(1:n, size = n, replace = TRUE)
    acc[i] <- mean(true_labels[indices] == pred_labels[indices])

  }
  return(acc)

}


# Preprocessing recipe
preprocess_recipe <- function(data) {

  rec <- recipe(y ~ ., data = data)

  # Filter and impute all predictors BEFORE dummying
  rec <- step_zv(rec, all_predictors())
  rec <- step_nzv(rec, all_predictors())
  rec <- step_filter_missing(rec, all_predictors(), threshold = 0.05)
  rec <- step_impute_knn(rec, all_predictors(), neighbors = 5)

  # Collapse rare factor levels (BEFORE dummy creation)
  rec <- step_other(rec, all_nominal_predictors(), threshold = 0.10)

  # Decorrelate numeric predictors only
  rec <- step_corr(rec, all_numeric_predictors(), threshold = 0.80)
  rec <- step_lincomb(rec, all_numeric_predictors(), max_steps = 20)

  # Create dummy variables. With one_hot = TRUE every level surviving
  # step_other() gets an indicator; dropping "_other" below then makes the
  # pooled rare levels the reference
  rec <- step_dummy(rec, all_nominal_predictors(), one_hot = TRUE)

  # Drop the dummies for the "other" level, making it the reference
  rec <- step_rm(rec, ends_with("_other"))

  # Post-dummy cleanup
  rec <- step_zv(rec, all_predictors())
  rec <- step_nzv(rec, all_predictors())
  rec <- step_lincomb(rec, all_predictors(), max_steps = 20)

  # Standardize LAST so the dummy indicators are standardized too and every
  # column enters glmnet on unit-sd scale
  rec <- step_normalize(rec, all_numeric_predictors())

  # Result
  return(rec)

}


# ADDITION: corpus loader. Reads the 2026-11-21 musif extraction (repeats
# unfolded, corrected metadata) and keeps the arias of the study's dramas,
# the AriaOpera codes of the original corpus: the five Metastasio libretti
# plus the three arias coded Las and Sir. The 34 arias of other dramas in
# the file (Antigono, L'Olimpiade, Zenobia, and Angelica e Medoro) are out
# of scope. Every in-scope aria has a single character gender (the former
# duet attribution of aria 0735 was corrected to Feminine). Adds the
# grouping variables and covariates used by the analyses. None of the added
# columns starts with "PartSop_", so select_sop_features() never picks them
# up.
#
# file, md5: the extraction file and its checksum, as in the qmd
# Value: a data frame with 1,899 arias and the added columns composer_id,
#        singer_id, production, text_id, rank3, and passion
load_corpus <- function(file = "sopranovoices_2026_11_21.csv",
                        md5 = "fc61faa37e83c8c81f8364e80ef5a344") {

  # Guarantee the same extraction file as case_studies.qmd
  stopifnot(identical(unname(tools::md5sum(file)), md5))
  df <- read.csv(file, stringsAsFactors = TRUE, na.strings = c("NA", ""))
  stopifnot(nrow(df) == 1933, ncol(df) == 489)

  # Keep the arias of the study's dramas
  scope <- c("Adr", "Ale", "Art", "Dem", "Did", "Las", "Sir")
  df <- droplevels(filter(df, AriaOpera %in% scope))
  stopifnot(nrow(df) == 1899, !anyNA(df$Gender), nlevels(df$Gender) == 2,
            !anyDuplicated(df$AriaId))

  # Grouping variables. Anonymous composers and unknown singers become one
  # singleton group per aria, so that they never link two arias
  df$composer_id <- as.character(df$Composer)
  anon <- is.na(df$Composer) | df$Composer == "Unknown Composer"
  stopifnot(sum(anon) == 19)
  df$composer_id[anon] <- paste0("anon_", df$AriaId[anon])
  df$singer_id <- as.character(df$Singer)
  unknown <- is.na(df$Singer)
  df$singer_id[unknown] <- paste0("unknown_", df$AriaId[unknown])
  df$production <- paste(df$Composer, df$AriaOpera, df$Year, df$City,
                         sep = "|")
  df$text_id <- as.character(df$AriaLabel)

  # Dramatic rank collapsed to three tiers: the fine RoleType categories are
  # defined by gender (Prima donna vs. Primo soprano), so only the tier is a
  # usable covariate. "other" pools Parte ultima, Settima parte, and Tenore
  primo <- c("Prima donna", "Primo soprano")
  secondo <- c("Seconda donna", "Secondo uomo")
  df$rank3 <- factor(ifelse(df$RoleType %in% primo, "primo",
                            ifelse(df$RoleType %in% secondo, "secondo",
                                   "other")),
                     levels = c("other", "primo", "secondo"))

  # Affect with the unlabelled arias as "other" and "joy" (0 feminine vs. 14
  # masculine arias, a perfectly separated level) merged into it
  df$passion <- as.character(df$Basic_passion)
  df$passion[is.na(df$passion) | df$passion == "joy"] <- "other"
  df$passion <- factor(df$passion)

  # Result
  return(df)

}


# ADDITION: fold ids for grouped cross-validation. Whole groups are assigned
# to folds, so no group appears in two folds.
#
# g: group id per row (character or factor)
# k: number of folds; with k groups or fewer, each group is its own fold
#    (leave-one-group-out)
# strata: optional label per row, constant within group (e.g., the character
#         gender); folds are then assigned within each stratum so that every
#         fold contains all classes
# seed: seed for the assignment
# Value: an integer vector of fold ids per row
group_folds <- function(g, k = 10, strata = NULL, seed = 1) {

  set.seed(seed)
  g <- as.character(g)
  groups <- unique(g)
  n_g <- length(groups)

  # Leave-one-group-out
  if (n_g <= k) {

    return(match(g, groups))

  }

  # Random assignment of groups, globally or within strata
  if (is.null(strata)) {

    fold_g <- sample(rep_len(seq_len(k), n_g))

  } else {

    stopifnot(all(tapply(strata, g, function(x) length(unique(x))) == 1))
    s_g <- strata[match(groups, g)]
    fold_g <- integer(n_g)
    for (s in unique(s_g)) {

      ind_s <- which(s_g == s)
      fold_g[ind_s] <- sample(rep_len(seq_len(k), length(ind_s)))

    }

  }

  # Result
  return(fold_g[match(g, groups)])

}


# ADDITION: assert that no group appears in two folds
check_folds <- function(fold, g) {

  stopifnot(all(tapply(fold, as.character(g),
                       function(x) length(unique(x))) == 1))
  invisible(TRUE)

}


# ADDITION: grouped out-of-fold cross-validation for a glmnet logistic fit
# with the preprocessing recipe prepped inside each training fold.
#
# df: data frame with the predictors and the response y (factor whose second
#     level is the positive class). Covariates that must enter unpenalized
#     are passed as numeric 0/1 indicator columns (k - 1 per factor), so that
#     step_other() does not pool their levels, under a common name prefix.
# fold: outer fold id per row (from group_folds() or caret::createFolds())
# alpha: 0 (ridge) or 1 (lasso)
# inner_group: group id per row for the inner cv.glmnet folds; NULL gives
#              y-stratified random inner folds as in case_studies.qmd
# penalty_free: name prefixes of the baked columns that enter with
#               penalty.factor = 0; NULL penalizes everything
# n_inner: inner folds
# seed: base seed; fold f uses seed + f
# mc_cores: cores for parallel::mclapply() over the outer folds
# Value: a list with oof (one row per aria: row, fold, y, p_min, p_1se),
#        folds (one row per fold: selected lambdas and the safeguard flags),
#        and cols (the baked column names retained in each fold)
cv_oof <- function(df, fold, alpha = 0, inner_group = NULL,
                   penalty_free = NULL, n_inner = 10, seed = 42,
                   mc_cores = 1) {

  stopifnot(is.factor(df$y), nlevels(df$y) == 2, length(fold) == nrow(df))
  folds <- sort(unique(fold))

  run_fold <- function(f) {

    in_train <- fold != f
    train <- df[in_train, , drop = FALSE]
    test <- df[!in_train, , drop = FALSE]

    # Recipe prepped on the training fold only
    prep_f <- prep(preprocess_recipe(data = train))
    X_train <- as.matrix(select(bake(prep_f, new_data = NULL), -y))
    X_test <- as.matrix(select(bake(prep_f, new_data = test), -y))

    # Inner folds grouped like the outer ones, or y-stratified as in the qmd
    set.seed(seed + f)
    if (is.null(inner_group)) {

      foldid <- caret::createFolds(train$y, k = n_inner, list = FALSE)

    } else {

      foldid <- group_folds(inner_group[in_train], k = n_inner,
                            seed = seed + f)

    }

    # Unpenalized covariates
    pf <- rep(1, ncol(X_train))
    if (!is.null(penalty_free)) {

      free <- grepl(paste0("^(", paste(penalty_free, collapse = "|"), ")"),
                    colnames(X_train))
      pf[free] <- 0

    }

    # Fit and predict at both lambda rules
    cv <- cv.glmnet(x = X_train, y = train$y, family = "binomial",
                    alpha = alpha, foldid = foldid, penalty.factor = pf)
    p_min <- drop(predict(cv, newx = X_test, s = "lambda.min",
                          type = "response"))
    p_1se <- drop(predict(cv, newx = X_test, s = "lambda.1se",
                          type = "response"))

    # Safeguard flags: lambda.1se (or lambda.min) at the top of the path is
    # the null model; a test fold with one class has no AUC.
    list(oof = tibble(row = which(!in_train), fold = f, y = test$y,
                      p_min = p_min, p_1se = p_1se),
         info = tibble(fold = f, n_train = nrow(train), n_test = nrow(test),
                       n_pos_test = sum(test$y == levels(test$y)[2]),
                       p_cols = ncol(X_train), n_free = sum(pf == 0),
                       lambda_min = cv$lambda.min, lambda_1se = cv$lambda.1se,
                       null_1se = cv$lambda.1se >= max(cv$lambda),
                       null_min = cv$lambda.min >= max(cv$lambda),
                       one_class_test = length(unique(test$y)) < 2),
         cols = colnames(X_train))

  }

  res <- parallel::mclapply(folds, run_fold, mc.cores = mc_cores)
  oof <- arrange(bind_rows(lapply(res, `[[`, "oof")), row)
  info <- bind_rows(lapply(res, `[[`, "info"))

  # Loud report of the safeguards that fired
  message("cv_oof: ", length(folds), " folds, alpha = ", alpha,
          "; null model at lambda.1se in ", sum(info$null_1se),
          " folds, at lambda.min in ", sum(info$null_min),
          " folds; one-class test folds: ", sum(info$one_class_test),
          "; unpenalized columns per fold: ",
          paste(unique(info$n_free), collapse = "/"))

  # Result
  return(list(oof = oof, folds = info, cols = lapply(res, `[[`, "cols")))

}


# ADDITION: per-fold metrics of an out-of-fold prediction table and their
# fold averages. The AUC is computed within each fold and then averaged:
# pooling grouped folds shifts the fold intercepts and biases the pooled AUC.
# The majority-class baseline predicts, in each fold, the majority class of
# the remaining folds. Accuracies are weighted by fold size, i.e., pooled.
#
# oof: the oof table returned by cv_oof()
# rule: which probability columns to score
# Value: a list with per_fold and summary tibbles
oof_metrics <- function(oof, rule = c("p_min", "p_1se")) {

  pos <- levels(oof$y)[2]
  per_fold <- bind_rows(lapply(rule, function(r) {

    ungroup(group_modify(group_by(oof, fold), function(d, key) {

      p <- d[[r]]
      y <- d$y == pos
      y_hat <- p > 0.5
      mc <- mean(oof$y[oof$fold != key$fold] == pos) > 0.5
      two_classes <- any(y) && !all(y)
      tibble(rule = r,
             acc = mean(y_hat == y),
             acc_mc = mean(mc == y),
             bal_acc = if (two_classes) {

               (mean(y_hat[y]) + mean(!y_hat[!y])) / 2

             } else {

               NA_real_

             },
             macro_f1 = f1(factor(y, levels = c(FALSE, TRUE)),
                           factor(y_hat, levels = c(FALSE, TRUE))),
             auc = if (two_classes) {

               auc_binary(factor(y, levels = c(FALSE, TRUE)), p)

             } else {

               NA_real_

             },
             n = length(y))

    }))

  }))

  # Fold-averaged summary (AUC over the folds where it is defined). The
  # derived AUC columns come first: summarise() lets later expressions see the
  # already-reassigned scalar auc
  summary <- select(summarise(group_by(per_fold, rule),
                              auc_sd = sd(auc, na.rm = TRUE),
                              n_folds_auc = sum(!is.na(auc)),
                              auc = mean(auc, na.rm = TRUE),
                              acc = weighted.mean(acc, n),
                              acc_mc = weighted.mean(acc_mc, n),
                              bal_acc = mean(bal_acc, na.rm = TRUE),
                              macro_f1 = mean(macro_f1),
                              .groups = "drop"),
                    rule, acc, acc_mc, bal_acc, macro_f1, auc, auc_sd,
                    n_folds_auc)

  # Result
  return(list(per_fold = per_fold, summary = summary))

}


# Minutes elapsed since t0
mins_since <- function(t0) {

  return(as.numeric(difftime(Sys.time(), t0, units = "mins")))

}


# Mean (sd) as text, or the mean alone when the sd is NA (a single repeat)
fmt_sd <- function(m, s) {

  return(ifelse(is.na(s), sprintf("%.3f", m), sprintf("%.3f (%.3f)", m, s)))

}


# One row of a reproducibility check: maximum absolute difference between
# reproduced values x and reference values ref (logicals count as 0/1), and
# whether it is within tol with the NAs in the same places. A length
# mismatch fails the check.
check_agree <- function(check, x, ref, tol = 1e-6) {

  x <- as.numeric(x)
  ref <- as.numeric(ref)
  same_na <- length(x) == length(ref) && identical(is.na(x), is.na(ref))
  d <- if (same_na && any(!is.na(x))) max(abs(x - ref), na.rm = TRUE) else 0

  # Result
  return(tibble(check = check, n = length(x), max_abs_diff = d, tol = tol,
                pass = same_na && length(x) > 0 && d <= tol))

}


# Random 70/30 split stratified by y (seed 123), recipe prepped on the
# training part, and ridge at lambda.1se with 10 y-stratified cv.glmnet folds
# (seed 42): the ridge of the random-split chunks of case_studies.qmd (and of
# E0_fidelity.R), reduced to its held-out accuracy. Case study 2 uses it for
# the inputs of the expected-accuracy arithmetic (E9).
#
# df: data frame with the predictors and the response y
# Value: a named vector with the held-out accuracy and the test size
split_ridge_acc <- function(df) {

  set.seed(123)
  split_obj <- initial_split(df, prop = 0.70, strata = y)
  train <- training(split_obj)
  test <- testing(split_obj)
  prep_train <- prep(preprocess_recipe(data = train))
  X_train <- as.matrix(select(bake(prep_train, new_data = NULL), -y))
  X_test <- as.matrix(select(bake(prep_train, new_data = test), -y))
  set.seed(42)
  foldid <- caret::createFolds(train$y, k = 10, list = FALSE)
  cv0 <- cv.glmnet(x = X_train, y = train$y, family = "binomial", alpha = 0,
                   foldid = foldid)
  y_hat <- predict(cv0, newx = X_test, s = "lambda.1se", type = "class")

  # Result
  return(c(acc = mean(test$y == drop(y_hat)), n_test = nrow(test)))

}


# E1: outer folds of a fold scheme: the rows kept (all but the 3 imported
# Las/Sir arias for the drama scheme), the fold ids, and the grouping
# variable that also groups the inner folds (NULL for random folds).
# Character folds are assigned within the class of y, so that every fold
# holds both genders.
#
# d: rows of load_corpus() with the response y
# scheme: "random", "composer", "character", "drama", "production",
#         "singer", or "text"
# seed: seed of the fold assignment
# k: number of folds; leave-one-group-out with k groups or fewer (drama)
# Value: a list with keep, fold, and group
scheme_folds <- function(d, scheme, seed, k = 10) {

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

  # Result
  return(list(keep = keep, fold = fold, group = g))

}


# E1: folds whose predictions are, in effect, the training-fold prior: at
# least 95% of the held-out arias get the training majority class (the
# per-fold majority-class baseline of oof_metrics()). Catches lambda_1se at or
# near the null model, and any other collapse onto the intercept.
n_prior <- function(oof, col) {

  pos <- levels(oof$y)[2]
  at_prior <- sapply(split(seq_len(nrow(oof)), oof$fold), function(i) {

    mc <- mean(oof$y[-i] == pos) > 0.5
    mean((oof[[col]][i] > 0.5) == mc) >= 0.95

  })
  return(sum(at_prior))

}


# E1: one grouped cross-validation of a glmnet logistic fit (one target,
# fold scheme, model, and fold seed), scored by oof_metrics() with the
# safeguard counts.
#
# d: rows of load_corpus() with the response y
# scheme, seed, k: passed to scheme_folds()
# alpha: 0 (ridge) or 1 (lasso)
# feats: predictor names
# seed_inner: cv_oof() seed; the inner folds of outer fold f use
#             seed_inner + f, grouped like the outer ones (y-stratified for
#             random folds)
# mc_cores: cores over the outer folds
# Value: a list with metrics (one row per lambda rule), folds (cv_oof() fold
#        info), and oof (out-of-fold table with the group of each aria)
grouped_cv_run <- function(d, scheme, alpha, seed, feats, k = 10,
                           seed_inner = 42, mc_cores = 1) {

  sf <- scheme_folds(d = d, scheme = scheme, seed = seed, k = k)
  d_x <- d[sf$keep, c(feats, "y"), drop = FALSE]
  cv <- cv_oof(df = d_x, fold = sf$fold, alpha = alpha,
               inner_group = sf$group, seed = seed_inner, mc_cores = mc_cores)
  id <- tibble(scheme = scheme, model = ifelse(alpha == 0, "ridge", "lasso"),
               seed = seed)
  metrics <- mutate(oof_metrics(oof = cv$oof)$summary,
                    n_prior = ifelse(rule == "p_1se",
                                     n_prior(oof = cv$oof, col = "p_1se"),
                                     n_prior(oof = cv$oof, col = "p_min")),
                    n_null_1se = sum(cv$folds$null_1se),
                    n_null_min = sum(cv$folds$null_min),
                    n_folds = nrow(cv$folds),
                    n_one_class = sum(cv$folds$one_class_test))

  # Result
  return(list(metrics = bind_cols(id, metrics),
              folds = bind_cols(id, cv$folds),
              oof = mutate(cv$oof, group = if (is.null(sf$group)) NA else
                             sf$group[row])))

}


# E1: mean and sd over the fold-assignment repeats of the metrics returned by
# grouped_cv_run() (and of the random-forest rows), safeguard counts summed.
summarise_repeats <- function(metrics) {

  select(summarise(group_by(metrics, scheme, model, rule),
                   n_rep = n(),
                   acc_sd = sd(acc), bal_acc_sd = sd(bal_acc),
                   macro_f1_sd = sd(macro_f1), auc_sd = sd(auc),
                   acc_mc_sd = sd(acc_mc),
                   acc = mean(acc), bal_acc = mean(bal_acc),
                   macro_f1 = mean(macro_f1), auc = mean(auc),
                   acc_mc = mean(acc_mc),
                   n_prior = sum(n_prior), n_null_1se = sum(n_null_1se),
                   n_null_min = sum(n_null_min), n_folds = sum(n_folds),
                   n_one_class = sum(n_one_class), .groups = "drop"),
         scheme, model, rule, n_rep, acc, acc_sd, bal_acc, bal_acc_sd,
         macro_f1, macro_f1_sd, auc, auc_sd, acc_mc, acc_mc_sd, n_prior,
         n_null_1se, n_null_min, n_folds, n_one_class)

}


# E1: out-of-fold random forest under a grouped fold scheme. Replicates the
# per-fold loop of cv_oof(): recipe prepped on the training fold, inner folds
# grouped (and, for characters, stratified) like the outer ones, mtry tuned
# by ROC as in the random-split forest of case_studies.qmd. Inner folds come
# from group_folds(): caret::groupKFold() assigns groups to folds with
# replacement and, in an E1 trial run, left 42 of 98 inner held-out folds
# with a single gender under character folds, where the ROC is undefined.
#
# d, scheme, seed, k: passed to scheme_folds()
# feats: predictor names
# n_tree: trees per forest
# n_tune: mtry values tried
# seed_inner: inner folds of outer fold f use seed_inner + f
# mc_cores: cores over the outer folds
# Value: a list with oof (row, fold, y, p_rf, group) and info (one row per
#        fold: tuned mtry and the inner safeguard counts)
rf_oof <- function(d, scheme, seed, feats, k = 10, n_tree = 1000, n_tune = 5,
                   seed_inner = 42, mc_cores = 1) {

  sf <- scheme_folds(d = d, scheme = scheme, seed = seed, k = k)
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
    # held-out fold with ROC = NA and averages over the rest, so count them.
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
    rf <- suppressWarnings(caret::train(x = X_train, y = train$y,
                                        method = "rf", metric = "ROC",
                                        trControl = ctrl, tuneLength = n_tune,
                                        ntree = n_tree))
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


# E1: character-level permutation test of the leave-character-out ridge, in
# E1's within-fold variant: the labels are permuted among the characters of
# each outer fold, which keeps the number of characters of each gender per
# fold. Given folds assigned at random within gender, this is the exact
# conditional permutation distribution. The recipe never uses y, so it is
# prepped once per fold and only cv.glmnet is refitted per permutation, with
# the inner folds of cv_oof(). E1 drew B free permutations (labels permuted
# among all characters) before the within-fold ones from the same seed; they
# are drawn and discarded here, so that the within-fold draws match E1's.
#
# d: rows of load_corpus() with the response y (character gender)
# feats: predictor names
# seed_folds: seed of the character folds (scheme_folds())
# B, seed: permutations and their seed
# k, seed_inner: outer folds, and seed_inner + f for the inner folds
# mc_cores: cores over the permutations
# Value: a list with obs (observed statistics) and null (B x statistics):
#        pooled accuracy and fold-averaged AUC at lambda.1se and lambda.min,
#        folds with lambda.1se at the null model, folds without an AUC, and
#        the aria-level share of the positive class
perm_test_character <- function(d, feats, seed_folds = 1, B = 500,
                                seed = 987202226, k = 10, seed_inner = 42,
                                mc_cores = 1) {

  d_x <- d[, c(feats, "y")]
  pos <- levels(d_x$y)[2]
  sf <- scheme_folds(d = d, scheme = "character", seed = seed_folds, k = k)
  chars <- unique(sf$group)
  gender_char <- d_x$y[match(chars, sf$group)]
  fold_char <- sf$fold[match(chars, sf$group)]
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

  # Pooled out-of-fold accuracy and fold-averaged AUC (as in oof_metrics())
  # at both rules for character-level labels.
  perm_stat <- function(lab_char) {

    y <- factor(lab_char[match(sf$group, chars)], levels = levels(d_x$y))
    hit_min <- hit_1se <- logical(nrow(d_x))
    auc_min <- auc_1se <- rep(NA_real_, k)
    n_null <- 0
    for (f in seq_len(k)) {

      dsg <- design[[f]]
      cv <- cv.glmnet(x = dsg$X_train, y = y[dsg$in_train],
                      family = "binomial", alpha = 0, foldid = dsg$foldid)
      y_test <- y[!dsg$in_train] == pos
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
      n_auc_na = sum(is.na(auc_1se)), share_masc = mean(y == pos))

  }

  # E1's free permutations, discarded (see above), then the within-fold ones
  set.seed(seed)
  for (b in seq_len(B)) {

    sample.int(length(chars))

  }
  perm_within <- replicate(B, {

    lab <- gender_char
    for (f in seq_len(k)) {

      i <- which(fold_char == f)
      lab[i] <- lab[i][sample.int(length(i))]

    }
    lab

  }, simplify = FALSE)
  obs <- perm_stat(lab_char = gender_char)
  null <- do.call(rbind, parallel::mclapply(perm_within, perm_stat,
                                            mc.cores = mc_cores))
  stopifnot(nrow(null) == B)

  # Result
  return(list(obs = obs, null = null))

}


# E8 (in E1): cluster bootstrap of out-of-fold accuracy differences. Per aria,
# the out-of-fold correctness of each model, of the per-fold majority class
# (majority of the training folds, as in oof_metrics()), and of the global
# majority class (the paper's MC reference). Whole groups (characters or
# composers) are resampled with replacement; the same draws serve every
# comparison.
#
# o_r, o_l: oof tables of ridge and lasso from grouped_cv_run() (same folds)
# o_f: oof table of the random forest from rf_oof() (same folds)
# scheme: label of the fold scheme
# B, seed: resamples and their seed
# Value: a tibble with one row per comparison: accuracy difference in points,
#        percentile 95% CI, and one-sided p-value (H1: first model better)
cluster_boot_acc <- function(o_r, o_l, o_f, scheme, B = 2000, seed = 123) {

  stopifnot(identical(o_r$row, o_l$row), identical(o_r$row, o_f$row),
            identical(o_r$fold, o_f$fold))
  y_pos <- o_r$y == levels(o_r$y)[2]
  folds <- sort(unique(o_r$fold))
  mc_fold <- sapply(folds, function(f) mean(y_pos[o_r$fold != f]) > 0.5)
  correct <- cbind(ridge_1se = (o_r$p_1se > 0.5) == y_pos,
                   ridge_min = (o_r$p_min > 0.5) == y_pos,
                   lasso_1se = (o_l$p_1se > 0.5) == y_pos,
                   lasso_min = (o_l$p_min > 0.5) == y_pos,
                   rf = (o_f$p_rf > 0.5) == y_pos,
                   mc_fold = mc_fold[match(o_r$fold, folds)] == y_pos,
                   mc_global = (mean(y_pos) > 0.5) == y_pos)
  S <- rowsum(correct * 1, group = o_r$group)
  N <- drop(rowsum(rep(1, nrow(correct)), group = o_r$group))
  set.seed(seed)
  counts <- t(replicate(B, tabulate(sample.int(nrow(S), replace = TRUE),
                                    nbins = nrow(S))))
  acc_b <- (counts %*% S) / drop(counts %*% N)
  comps <- rbind(c("ridge_1se", "mc_fold"), c("ridge_min", "mc_fold"),
                 c("lasso_1se", "mc_fold"), c("lasso_min", "mc_fold"),
                 c("rf", "mc_fold"),
                 c("ridge_1se", "mc_global"), c("ridge_min", "mc_global"),
                 c("lasso_1se", "mc_global"), c("lasso_min", "mc_global"),
                 c("rf", "mc_global"),
                 c("rf", "ridge_1se"), c("rf", "ridge_min"))
  res <- bind_rows(lapply(seq_len(nrow(comps)), function(j) {

    a <- comps[j, 1]
    b <- comps[j, 2]
    diff_b <- acc_b[, a] - acc_b[, b]
    tibble(scheme = scheme, comparison = paste(a, "-", b),
           n_groups = nrow(S),
           acc_a = mean(correct[, a]), acc_b = mean(correct[, b]),
           diff_pts = 100 * (acc_a - acc_b),
           ci_low_pts = 100 * quantile(diff_b, probs = 0.025, names = FALSE),
           ci_up_pts = 100 * quantile(diff_b, probs = 0.975, names = FALSE),
           p_one_sided = (1 + sum(diff_b <= 0)) / (B + 1))

  }))

  # Result
  return(res)

}


# E2: subset of the known-singer arias with target as y (levels Female/Male
# or Feminine/Masculine, so the positive class is second). In every subset of
# the stratified designs the minority class is exactly the cross-cast cell.
subset_y <- function(dat, target, by, level) {

  d <- dat[dat[[by]] == level, ]
  d$y <- droplevels(d[[target]])
  minority <- names(which.min(table(d$y)))
  stopifnot(identical(d$y == minority, d$cross))
  return(d)

}


# E2: outer fold ids for one scheme of the stratified designs. Grouped folds
# are stratified by whether the group holds any cross-cast (minority) aria,
# so that every test fold has both classes; random folds are y-stratified.
cross_folds <- function(d, scheme, seed, k = 10) {

  if (scheme == "random") {

    set.seed(seed)
    return(caret::createFolds(d$y, k = k, list = FALSE))

  }
  g <- switch(scheme, singer = d$singer_id, composer = d$composer_id)
  has_cross <- ave(d$cross, g, FUN = any)
  fold <- group_folds(g = g, k = k, strata = has_cross, seed = seed)
  check_folds(fold = fold, g = g)
  return(fold)

}


# E2: out-of-fold ridge for one subset, scheme, and seed; per-fold metrics
# with the safeguard flags of cv_oof() (null_1se, null_min: the selected
# lambda at the top of the path, i.e., the null model with AUC 0.5 by
# construction). The inner folds of outer fold f use seed + f.
run_cv <- function(d, scheme, seed, labels, feats, k = 10, n_inner = 10,
                   mc_cores = 1) {

  fold <- cross_folds(d = d, scheme = scheme, seed = seed, k = k)
  inner <- switch(scheme, singer = d$singer_id, composer = d$composer_id,
                  random = NULL)
  cv <- cv_oof(df = d[, c(feats, "y")], fold = fold, alpha = 0,
               inner_group = inner, n_inner = n_inner, seed = seed,
               mc_cores = mc_cores)
  per_fold <- left_join(oof_metrics(oof = cv$oof)$per_fold, cv$folds,
                        by = "fold")
  return(bind_cols(labels[rep(1, nrow(per_fold)), ], per_fold))

}


# E2: run the designs (rows: analysis, subset, target, by, level) on dat for
# the given schemes and fold seeds.
run_designs <- function(dat, designs, schemes, seeds, feats, k = 10,
                        n_inner = 10, mc_cores = 1) {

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
                                                   seed = s, labels = labels,
                                                   feats = feats, k = k,
                                                   n_inner = n_inner,
                                                   mc_cores = mc_cores)

      }
    }

  }

  # Result
  return(list(per_fold = bind_rows(per_fold), info = bind_rows(info)))

}


# E2: fold-averaged metrics per repeat, then mean over repeats. auc_sd is the
# sd of the fold-averaged AUC across repeats; auc_se_fold is the sd of the
# fold AUCs over sqrt(#folds), i.e., the group-clustered SE of the
# fold-averaged AUC within a repeat, averaged over repeats. Safeguard counts
# are summed over all folds of all repeats.
summarise_runs <- function(per_fold) {

  per_rep <- summarise(group_by(per_fold, analysis, subset, scheme, rule,
                                seed),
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


# E2: singer-clustered SE of a mean (CR0)
se_cluster <- function(x, g) {

  return(sqrt(sum(rowsum(x - mean(x), group = g)^2)) / length(x))

}


# E2: per-fold deviance (per aria) and AUC of a pooled conditional model,
# overall and within each stratum level: auc_in_fem is within feminine roles
# (Sex model) or female singers (Gender model), auc_in_masc within masculine
# roles or male singers.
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


# E2 (d) and (d'): singer-level permutation test of the fold-averaged AUC of
# a ridge on singer-grouped folds (cross_folds()). Statistic: mean over the
# fold assignments of the fold-averaged AUC at lambda.min and lambda.1se,
# and, as a diagnostic only, at the smallest lambda of the default glmnet
# path (lambda.min.ratio = 0.01), which is not tuned on the outcome and never
# collapses to the null model. The singer-level labels are permuted
# - within_fold = TRUE ((d), one fold assignment): among the singers of each
#   outer fold, which keeps the class counts of the stratum and of every fold
#   (fixed by the stratified fold assignment), so the observed labelling is
#   exchangeable with the permuted ones;
# - within_fold = FALSE ((d'), several assignments): among all the singers of
#   the stratum, with the fold assignments held fixed. A within-fold
#   permutation cannot keep the per-fold counts of several assignments at
#   once, so the permuted labellings are less balanced across folds than the
#   observed one, and the test is conservative.
# The recipe never uses y: it is prepped once per fold and seed, and only
# glmnet is refitted.
#
# d: subset_y() output (singer-constant y)
# feats: predictor names
# seeds: fold assignments (cross_folds() seeds); inner folds use seed + f
# B, seed: permutations and their seed
# within_fold: permutation scheme, see above (needs one fold assignment)
# k, n_inner: outer and inner folds
# mc_cores: cores over the permutations
# Value: a list with obs (observed statistics) and null (B x statistics);
#        *_seed1 are the statistics on the first assignment only, n_null_*
#        and n_one_class are summed over all folds of all assignments
perm_test_singer <- function(d, feats, seeds, B, seed, within_fold = FALSE,
                             k = 10, n_inner = 10, mc_cores = 1) {

  stopifnot(!within_fold || length(seeds) == 1)
  x <- d[, c(feats, "y")]
  baked <- list()
  for (s in seeds) {

    fold <- cross_folds(d = d, scheme = "singer", seed = s, k = k)
    for (f in sort(unique(fold))) {

      in_train <- fold != f
      prep_f <- prep(preprocess_recipe(data = x[in_train, ]))
      baked[[length(baked) + 1]] <-
        list(seed = s, in_train = in_train,
             X_train = as.matrix(select(bake(prep_f, new_data = NULL), -y)),
             X_test = as.matrix(select(bake(prep_f, new_data = x[!in_train, ]),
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

    # Fold-averaged AUC per assignment (one-class folds dropped, and counted)
    min_s <- tapply(res["auc_min", ], seed_b, mean, na.rm = TRUE)
    one_s <- tapply(res["auc_1se", ], seed_b, mean, na.rm = TRUE)
    end_s <- tapply(res["auc_end", ], seed_b, mean, na.rm = TRUE)
    c(auc_min = mean(min_s), auc_1se = mean(one_s), auc_end = mean(end_s),
      auc_min_seed1 = unname(min_s[1]), auc_end_seed1 = unname(end_s[1]),
      n_null_min = sum(res["null_min", ]),
      n_null_1se = sum(res["null_1se", ]),
      n_one_class = sum(is.na(res["auc_min", ])))

  }

  # Singer-level labels, constant within singer inside a stratum
  stopifnot(all(tapply(d$y, d$singer_id, function(v) length(unique(v))) == 1))
  singers <- unique(d$singer_id)
  y_s <- d$y[match(singers, d$singer_id)]
  set.seed(seed)
  if (within_fold) {

    fold_s <- fold[match(singers, d$singer_id)]
    y_perm <- lapply(seq_len(B), function(b) {

      for (f in sort(unique(fold))) {

        i <- which(fold_s == f)
        y_s[i] <- y_s[i][sample.int(length(i))]

      }
      y_s[match(d$singer_id, singers)]

    })

  } else {

    y_perm <- lapply(seq_len(B), function(b) {

      y_s[sample.int(length(y_s))][match(d$singer_id, singers)]

    })

  }
  obs <- stat(d$y)
  null <- do.call(rbind, parallel::mclapply(y_perm, stat,
                                            mc.cores = mc_cores))
  stopifnot(nrow(null) == B, !anyNA(null[, c("auc_min", "auc_end")]))

  # Result
  return(list(obs = obs, null = null))

}


# E3: linear combination L'beta of a fitted lm with covariance V. L is a
# named vector over coefficient names; df gives the t reference distribution.
lincom <- function(fit, V, L, df) {

  b <- coef(fit)[names(L)]
  stopifnot(!anyNA(b))
  est <- sum(L * b)
  se <- sqrt(drop(t(L) %*% V[names(L), names(L), drop = FALSE] %*% L))
  t_val <- est / se

  # Result
  return(tibble(estimate = est, se = se, t = t_val, df = df,
                p = 2 * pt(-abs(t_val), df = df)))

}


# E3: fit lm(z ~ rhs) on the arias with non-missing z and return the listed
# contrasts. se_type is "cluster" (by singer: sandwich::vcovCL(type = "HC1"),
# t with G - 1 df), "HC1", or "iid" (conventional OLS SEs, only to show what
# clustering changes).
fit_contrasts <- function(d, rhs, contrasts, se_type = "cluster") {

  d <- d[!is.na(d$z), , drop = FALSE]
  fit <- lm(as.formula(paste("z ~", rhs)), data = d)
  n_cl <- length(unique(d$singer_id))
  if (se_type == "cluster") {

    V <- sandwich::vcovCL(fit, cluster = d$singer_id, type = "HC1")
    df <- n_cl - 1

  } else if (se_type == "HC1") {

    V <- sandwich::vcovHC(fit, type = "HC1")
    df <- fit$df.residual

  } else {

    V <- vcov(fit)
    df <- fit$df.residual

  }
  res <- lapply(names(contrasts), function(nm) {

    mutate(lincom(fit = fit, V = V, L = contrasts[[nm]], df = df),
           contrast = nm, se_type = se_type, n = nrow(d), n_singers = n_cl,
           .before = 1)

  })

  # Result
  return(bind_rows(res))

}


# ADDITION (2026-12-14): numbers of the paper, ported from the Galuppi paper
# (paper_galuppi/code/methods.R). paper_numbers.R collects every number the
# paper quotes with num() and writes them as \sv<Name> macros with
# write_paper_macros(), so that no number is typed by hand in the LaTeX
# sources.
#
# name: snake_case names of the numbers
# value: their values
# digits: decimals of the formatted string
# Value: a tibble with the columns name, value, and tex (the formatted
#        string, with {,} as the thousands separator and "--" for NA)
num <- function(name, value, digits = 3) {

  value <- as.numeric(value)

  # Adding 0 turns the -0 of round() into 0; formatC() takes one digits
  digits <- rep_len(digits, length(value))
  tex <- mapply(function(v, d) formatC(v, format = "f", digits = d,
                                       big.mark = "{,}"),
                round(value, digits) + 0, digits)
  tex[is.na(value)] <- "--"

  # Result
  return(tibble(name = name, value = value, tex = unname(tex)))

}


# Name of the macro of a number: "sv" and the CamelCase of its name, with
# the digits spelled out, since macro names must be alphabetic
tex_name <- function(name) {

  digit_words <- c("Zero", "One", "Two", "Three", "Four", "Five", "Six",
                   "Seven", "Eight", "Nine")
  for (d in 0:9) {

    name <- gsub(as.character(d), paste0("_", digit_words[d + 1], "_"), name,
                 fixed = TRUE)

  }
  out <- sapply(strsplit(name, "[^A-Za-z]+"), function(parts) {

    parts <- parts[parts != ""]
    paste0("sv", paste0(toupper(substring(parts, 1, 1)), substring(parts, 2),
                        collapse = ""))

  })
  stopifnot(grepl("^sv[A-Za-z]+$", out))

  # Result
  return(unname(out))

}


# Write one \newcommand per number to file, for \input{paper_numbers}
write_paper_macros <- function(numbers, file) {

  # Check uniqueness of the names and of the macros
  stopifnot(!anyDuplicated(numbers$name),
            !anyDuplicated(tex_name(numbers$name)))
  writeLines(sprintf("\\newcommand{\\%s}{%s}", tex_name(numbers$name),
                     numbers$tex), con = file)
  invisible(numbers)

}
