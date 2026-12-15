
# E4_confounders.R: Case study 1 (character gender) with dramatic rank,
# affect, decade, and drama entering as unpenalized covariates; movement of
# the Bonferroni-significant slopes; gender models within each rank tier.
# Answers Reviewer #2, major comment 6.
#
# Run from the repository root: Rscript revision/E4_confounders.R
# Outputs: revision/results/E4_*.csv and revision/results/E4_summary.md

source("revision/helpers.R")

## Setup
{

t_start <- Sys.time()
dir.create("revision/results", showWarnings = FALSE)

# Outer folds: 10, grouped by character (within gender; primary) or by
# composer, with 3 repeats of the assignment (seeds 1-3). Inner cv.glmnet
# folds grouped like the outer ones, seeded 42 + fold (as in cv_oof())
k <- 10
seeds_rep <- 1:3
seed_inner <- 42
mc_cores <- 3
schemes <- c("character", "composer")

# Within-tier models: 5 outer folds, not 10. Each tier holds 10 characters
# (5 feminine, 5 masculine), so 10 folds would be leave-one-character-out
# with one gender per test fold and no AUC; 5 folds stratified by gender
# pair one feminine and one masculine character per fold
k_tier <- 5

tuning <- c(paste0("Outer folds: k = ", k, ", grouped by character ",
                   "(within gender) or composer; repeats with seeds ",
                   paste(seeds_rep, collapse = ", ")),
            paste0("Inner cv.glmnet: 10 folds grouped like the outer ",
                   "ones, seed ", seed_inner, " + fold; ridge; rules ",
                   "lambda.1se and lambda.min"),
            paste0("Covariates: 0/1 indicators (k - 1 per factor) appended ",
                   "AFTER the recipe, which is prepped on the features of the ",
                   "training fold only, and unpenalized (penalty.factor = 0). ",
                   "Entering them before the recipe (cv_oof()'s penalty_free ",
                   "route) let step_corr() drop cov_rank_primo (|r| > 0.8 ",
                   "with cov_rank_secondo) and step_nzv() drop the rare ",
                   "decades, and changed the retained feature set in 63 of ",
                   "100 folds of a trial run on the previous (1,878-aria) ",
                   "extraction"),
            paste0("Covariate sets: rank3, passion, decade, drama, ",
                   "confounders (rank3 + decade + drama: all but the passion ",
                   "mediator), and all"),
            paste0("Covariates-only models: unpenalized glm() (glmnet refuses ",
                   "an all-zero penalty factor)"),
            paste0("Decade: reference = largest decade; 1810s (1 aria) merged ",
                   "into 1790s (1790s_1810s); unknown decade its own ",
                   "indicator"),
            paste0("The 3 imported arias (AriaOpera Las/Sir) are dropped from ",
                   "every E4 model: they belong to none of the 5 dramas. n = ",
                   "1,896, 31 characters"),
            paste0("Within-tier models: k = ", k_tier, " character folds ",
                   "stratified by gender (10 characters per tier), features ",
                   "only, cv_oof()"),
            paste0("Final fits: recipe on all arias, set.seed(42), stratified ",
                   "10-fold cv.glmnet (caret::createFolds), lambda.1se, ",
                   "Bonferroni over the feature slopes, as in the qmd's ",
                   "ridge-inf-fit chunk"),
            paste0("Cores: ", mc_cores))
message(paste0("Tuning choices:\n  ", paste(tuning, collapse = "\n  ")))

# Data
df_all <- load_corpus()
feats <- select_sop_features(df_all)
d <- mutate(droplevels(filter(df_all, !(AriaOpera %in% c("Las", "Sir")))),
            y = Gender)
stopifnot(nrow(d) == 1896, length(unique(d$Character)) == 31)

}

## Covariate indicators
{

# 0/1 indicators, one per level but the reference, with NA as its own level
ind <- function(x, ref, prefix) {

  x <- as.character(x)
  x[is.na(x)] <- "NA"
  lev <- setdiff(sort(unique(x)), ref)
  out <- sapply(lev, function(l) as.numeric(x == l))
  colnames(out) <- paste0(prefix, lev)
  return(out)

}

# References: tier "other", passion "other", the largest decade, and the
# largest drama (Alessandro nell'Indie). Sets: each factor alone,
# "confounders" (rank, decade, drama: all but the passion mediator), and all
decade <- as.character(d$Decade)
decade[decade %in% c("1790s", "1810s")] <- "1790s_1810s"
decade_ref <- names(which.max(table(decade)))
cov_sets <- list(rank = ind(x = d$rank3, ref = "other", prefix = "cov_rank_"),
                 passion = ind(x = d$passion, ref = "other",
                               prefix = "cov_passion_"),
                 decade = ind(x = decade, ref = decade_ref,
                              prefix = "cov_decade_"),
                 drama = ind(x = d$AriaOpera, ref = "Ale",
                             prefix = "cov_drama_"))
cov_sets$confounders <- cbind(cov_sets$rank, cov_sets$decade,
                              cov_sets$drama)
cov_sets$all <- cbind(cov_sets$confounders, cov_sets$passion)
message("Decade reference: ", decade_ref, "; indicators per set: ",
        paste(names(cov_sets), sapply(cov_sets, ncol), sep = " = ",
              collapse = ", "))
print(colSums(cov_sets$all))

}

## Cross-validated models
{

# Out-of-fold predictions with the covariates kept out of the recipe.
# features = TRUE: ridge on the baked features plus the unpenalized
# covariates, with the per-fold loop and inner folds of cv_oof(); also the
# out-of-fold feature score X_feat beta_feat, the covariate-adjusted feature
# part of the linear predictor. features = FALSE: glm() on the covariates.
# Covariates constant in a training fold are left out, and warnings (e.g.,
# glmnet non-convergence) are counted, not hidden. Separation by a covariate
# need not warn (glm() stops at fitted probabilities of 1 - 1e-8), so a fold
# with an unpenalized coefficient or intercept above 10 in absolute value
# (lambda.min for ridge) is counted as separated
cv_cov_oof <- function(cov, fold, inner_group, features = TRUE) {

  run_fold <- function(f) {

    in_train <- fold != f
    n_warn <- 0
    count_warn <- function(w) {

      n_warn <<- n_warn + 1
      invokeRestart("muffleWarning")

    }
    keep_c <- apply(cov[in_train, , drop = FALSE], 2,
                    function(x) length(unique(x)) > 1)
    C_train <- cov[in_train, keep_c, drop = FALSE]
    C_test <- cov[!in_train, keep_c, drop = FALSE]
    y_train <- d$y[in_train]
    oof <- tibble(row = which(!in_train), fold = f, y = d$y[!in_train])
    info <- tibble(fold = f, n_cov_kept = sum(keep_c))
    if (features) {

      prep_f <- prep(preprocess_recipe(data = d[in_train, c(feats, "y")]))
      F_train <- as.matrix(select(bake(prep_f, new_data = NULL), -y))
      F_test <- as.matrix(select(bake(prep_f,
                                      new_data = d[!in_train, c(feats, "y")]),
                                 -y))
      foldid <- group_folds(g = inner_group[in_train], k = k,
                            seed = seed_inner + f)
      pf <- c(rep(1, ncol(F_train)), rep(0, ncol(C_train)))
      cv <- withCallingHandlers(cv.glmnet(x = cbind(F_train, C_train),
                                          y = y_train, family = "binomial",
                                          alpha = 0, foldid = foldid,
                                          penalty.factor = pf),
                                warning = count_warn)
      X_test <- cbind(F_test, C_test)
      ind_f <- 1 + seq_len(ncol(F_train))
      for (r in c("min", "1se")) {

        s <- paste0("lambda.", r)
        oof[[paste0("p_", r)]] <- drop(predict(cv, newx = X_test, s = s,
                                               type = "response"))
        # At the top of the path glmnet's ridge slopes are about 1e-37:
        # null for the probabilities, yet still directional in a bare score,
        # so they are zeroed to make the score match the fitted model
        at_top <- cv[[s]] >= max(cv$lambda)
        b_f <- as.numeric(coef(cv, s = s))[ind_f] * !at_top
        oof[[paste0("s_", r)]] <- drop(F_test %*% b_f)

      }
      b_free <- as.numeric(coef(cv, s = "lambda.min"))[-ind_f]
      info <- mutate(info, lambda_min = cv$lambda.min,
                     lambda_1se = cv$lambda.1se,
                     null_1se = cv$lambda.1se >= max(cv$lambda),
                     separated = any(abs(b_free) > 10))
      cols <- colnames(F_train)

    } else {

      fit <- withCallingHandlers(glm(y ~ ., family = binomial,
                                     data = data.frame(C_train, y = y_train)),
                                 warning = count_warn)
      oof$p_glm <- drop(predict(fit, newdata = data.frame(C_test),
                                type = "response"))
      info$separated <- any(abs(coef(fit)) > 10, na.rm = TRUE)
      cols <- character(0)

    }
    list(oof = oof, info = mutate(info, n_warn = n_warn), cols = cols)

  }
  res <- parallel::mclapply(sort(unique(fold)), run_fold,
                            mc.cores = mc_cores)
  oof <- arrange(bind_rows(lapply(res, `[[`, "oof")), row)
  info <- bind_rows(lapply(res, `[[`, "info"))
  message("cv_cov_oof: ", length(res), " folds, features = ", features,
          ", covariates kept per fold: ",
          paste(unique(info$n_cov_kept), collapse = "/"),
          "; warnings: ", sum(info$n_warn), "; separated folds: ",
          sum(info$separated),
          ifelse(features, paste0("; lambda.1se at the null model in ",
                                  sum(info$null_1se), " folds"), ""))

  # Result
  return(list(oof = oof, folds = info, cols = lapply(res, `[[`, "cols")))

}

# The local loop reproduces cv_oof() for the features-only model
fold_chk <- group_folds(g = as.character(d$Character), k = k,
                        strata = d$y, seed = 1)
chk_local <- cv_cov_oof(cov = cov_sets$all[, 0], fold = fold_chk,
                        inner_group = as.character(d$Character))
chk_helper <- cv_oof(df = d[, c(feats, "y")], fold = fold_chk, alpha = 0,
                     inner_group = as.character(d$Character),
                     seed = seed_inner, mc_cores = mc_cores)
stopifnot(max(abs(chk_local$oof$p_1se - chk_helper$oof$p_1se)) < 1e-12,
          max(abs(chk_local$oof$p_min - chk_helper$oof$p_min)) < 1e-12)

# Metrics of one run: oof_metrics() on the predicted probabilities, plus the
# fold-averaged AUC of the adjusted feature score (accuracy is meaningless
# for a score, so only its AUC is kept)
run_metrics <- function(cv, features) {

  if (!features) {

    m <- mutate(oof_metrics(oof = cv$oof, rule = "p_glm")$summary,
                rule = "none", auc_score = NA_real_)

  } else {

    m <- mutate(oof_metrics(oof = cv$oof, rule = c("p_1se", "p_min"))$summary,
                rule = sub("p_", "lambda_", rule))
    m_s <- oof_metrics(oof = cv$oof, rule = c("s_1se", "s_min"))$summary
    m$auc_score <- m_s$auc[match(sub("lambda_", "s_", m$rule), m_s$rule)]

  }
  mutate(m, n_cov_kept_min = min(cv$folds$n_cov_kept),
         n_cov_kept_max = max(cv$folds$n_cov_kept),
         n_null_1se = if (features) sum(cv$folds$null_1se) else NA,
         n_warn = sum(cv$folds$n_warn),
         n_separated = sum(cv$folds$separated))

}

runs <- list()
for (sc in schemes) {

  for (s in seeds_rep) {

    g <- if (sc == "character") as.character(d$Character) else d$composer_id
    strata <- if (sc == "character") d$y else NULL
    fold <- group_folds(g = g, k = k, strata = strata, seed = s)
    check_folds(fold = fold, g = g)
    message("== ", sc, " folds, seed ", s)

    # Features only
    cv_f <- cv_cov_oof(cov = cov_sets$all[, 0], fold = fold, inner_group = g)
    runs[[length(runs) + 1]] <- mutate(run_metrics(cv = cv_f, features = TRUE),
                                       scheme = sc, seed = s, set = "none",
                                       model = "features", n_cov = 0L)
    for (cs in names(cov_sets)) {

      # Covariates only (glm), and features plus unpenalized covariates
      for (with_f in c(FALSE, TRUE)) {

        cv_r <- cv_cov_oof(cov = cov_sets[[cs]], fold = fold, inner_group = g,
                           features = with_f)
        runs[[length(runs) + 1]] <-
          mutate(run_metrics(cv = cv_r, features = with_f),
                 scheme = sc, seed = s, set = cs,
                 model = ifelse(with_f, "features+covariates", "covariates"),
                 n_cov = ncol(cov_sets[[cs]]))

      }

    }

  }

}
runs <- select(bind_rows(runs), scheme, seed, set, model, rule, everything())
write.csv(runs, "revision/results/E4_runs.csv", row.names = FALSE)

# Gain of the features beyond the covariates, per repeat, then averaged.
# auc_feat_adj: AUC of the covariate-adjusted feature score
cov_only <- select(filter(runs, model == "covariates"), scheme, seed, set,
                   auc_cov = auc, acc_cov = acc, n_warn_glm = n_warn,
                   n_sep_glm = n_separated)
feat_only <- select(filter(runs, model == "features"), scheme, seed, rule,
                    auc_feat = auc, acc_feat = acc)
gain <- select(filter(runs, model == "features+covariates"), scheme, seed,
               set, rule, auc_fc = auc, auc_feat_adj = auc_score,
               acc_fc = acc, acc_mc, n_cov, n_cov_kept_min, n_cov_kept_max,
               n_null_1se, n_warn_ridge = n_warn, n_sep_ridge = n_separated)
gain <- mutate(left_join(left_join(gain, cov_only,
                                   by = c("scheme", "seed", "set")),
                         feat_only, by = c("scheme", "seed", "rule")),
               gain_auc = auc_fc - auc_cov, gain_acc = acc_fc - acc_cov)
gain_summary <- summarise(group_by(gain, scheme, set, rule), n_rep = n(),
                          gain_auc_sd = sd(gain_auc),
                          gain_acc_sd = sd(gain_acc),
                          across(c(auc_feat, auc_cov, auc_fc, gain_auc,
                                   auc_feat_adj, acc_feat, acc_cov, acc_fc,
                                   gain_acc, acc_mc), mean),
                          n_cov = first(n_cov),
                          n_cov_kept_min = min(n_cov_kept_min),
                          n_cov_kept_max = max(n_cov_kept_max),
                          n_null_1se = sum(n_null_1se),
                          n_warn_ridge = sum(n_warn_ridge),
                          n_warn_glm = sum(n_warn_glm),
                          n_sep_ridge = sum(n_sep_ridge),
                          n_sep_glm = sum(n_sep_glm), .groups = "drop")
gain_summary <- mutate(gain_summary,
                       set = factor(set, levels = names(cov_sets)))
gain_summary <- mutate(arrange(gain_summary, scheme, set, rule),
                       set = as.character(set))
write.csv(gain_summary, "revision/results/E4_gain.csv", row.names = FALSE)
print(as.data.frame(gain_summary), digits = 3)

}

## Movement of the Bonferroni-significant slopes
{

# logistic_ridge_ci() (model-based covariance) with per-slope penalty
# factors: glmnet rescales penalty.factor to sum to the number of columns,
# so the penalized slopes carry lambda * p / (p - #unpenalized). helpers.R
# applies one penalty to every slope and needs this argument for E4
ridge_ci_pf <- function(X, beta_hat, lambda, pf, level = 0.95, m) {

  pf_eff <- pf * length(pf) / sum(pf)
  X1 <- cbind("(Intercept)" = 1, X)
  p_hat <- drop(1 / (1 + exp(-X1 %*% beta_hat)))
  XtWX <- crossprod(X1 * sqrt(p_hat * (1 - p_hat)))
  XtWX_lambda_inv <- solve(XtWX + diag(c(0, 2 * lambda * pf_eff)))
  se <- sqrt(diag(XtWX_lambda_inv %*% XtWX %*% XtWX_lambda_inv))
  alpha <- 1 - level
  zcrit <- qnorm(1 - c(alpha, rep(alpha / m, ncol(X))) / 2)
  est <- as.numeric(beta_hat)

  # Result
  return(tibble(term = colnames(X1), estimate = est, std_error = se,
                ci_low = est - zcrit * se, ci_up = est + zcrit * se))

}

# Final ridge on all rows: recipe on the features of all rows, covariates
# appended after baking and unpenalized, set.seed(42), stratified 10-fold
# cv.glmnet, lambda_1se, as in the qmd's ridge-inf-fit chunk
fit_final <- function(df_fit, cov = NULL) {

  all_bake <- bake(prep(preprocess_recipe(data = df_fit)), new_data = NULL)
  set.seed(42)
  X <- cbind(as.matrix(select(all_bake, -y)), cov)
  foldid <- caret::createFolds(all_bake$y, k = 10, list = FALSE)
  pf <- ifelse(grepl("^cov_", colnames(X)), 0, 1)
  cv <- cv.glmnet(x = X, y = all_bake$y, family = "binomial", alpha = 0,
                  foldid = foldid, penalty.factor = pf)
  beta <- as.numeric(coef(cv, s = cv$lambda.1se))
  m <- sum(pf == 1)
  ci <- ridge_ci_pf(X = X, beta_hat = beta,
                    lambda = nrow(X) * cv$lambda.1se / 2, pf = pf, m = m)

  # Check the penalty rescaling on the ridge stationarity condition:
  # X'(y - p) / n = lambda * pf_eff * beta for the penalized slopes (up to
  # glmnet's 1 / n standardization, (n - 1) / n)
  y_num <- as.numeric(all_bake$y == levels(all_bake$y)[2])
  p_hat <- drop(1 / (1 + exp(-cbind(1, X) %*% beta)))
  ratio <- drop(crossprod(X, y_num - p_hat)) / nrow(X) / beta[-1]
  ratio <- median(ratio[pf == 1]) / (cv$lambda.1se * length(pf) / sum(pf))
  stopifnot(abs(ratio - 1) < 0.01)
  message("fit_final: n = ", nrow(X), ", ", m, " feature slopes, ",
          sum(pf == 0), " unpenalized covariates, lambda_1se = ",
          signif(cv$lambda.1se, 4), ", stationarity ratio = ",
          round(ratio, 4))

  # Result
  return(list(ci = ci, X = X, beta = beta, cv = cv, m = m, y = all_bake$y,
              pf = pf))

}

# The paper's fit (all 1,899 arias), the same on the 1,896 E4 arias, and
# one fit per covariate set, unpenalized
fits <- list(paper = fit_final(df_fit = select(mutate(df_all, y = Gender),
                                               all_of(feats), y)),
             same_rows = fit_final(df_fit = d[, c(feats, "y")]))
for (cs in names(cov_sets)) {

  fits[[cs]] <- fit_final(df_fit = d[, c(feats, "y")], cov = cov_sets[[cs]])

}

# ridge_ci_pf() reproduces logistic_ridge_ci() when every slope is penalized
fit_nocov <- fits$same_rows
ci_check <- logistic_ridge_ci(X = fit_nocov$X, beta_hat = fit_nocov$beta,
                              lambda = nrow(fit_nocov$X) *
                                fit_nocov$cv$lambda.1se / 2,
                              m = fit_nocov$m)
stopifnot(max(abs(ci_check$ci_low - fit_nocov$ci$ci_low)) < 1e-10)

# The paper's Bonferroni-significant slopes, from the paper's fit refitted
# here: the reference set whose movement under the covariates is tracked
is_sig <- function(ci) {

  ci$term[!grepl("^cov_|Intercept", ci$term) & ci$ci_low * ci$ci_up > 0]

}
sig_paper <- is_sig(fits$paper$ci)
n_paper <- length(sig_paper)
message("The paper's fit: ", n_paper, " Bonferroni-significant slopes (",
        paste(sub("^PartSop_", "", sig_paper), collapse = ", "), ")")

# Feature slopes significant in any fit, in long format
terms <- unlist(lapply(fits, function(f) is_sig(f$ci)))
slopes <- bind_rows(lapply(names(fits), function(fn) {

  mutate(filter(fits[[fn]]$ci, term %in% terms), fit = fn,
         n = nrow(fits[[fn]]$X), m = fits[[fn]]$m,
         lambda_1se = fits[[fn]]$cv$lambda.1se,
         lambda_slope = lambda_1se * length(fits[[fn]]$pf) / fits[[fn]]$m,
         sig = ci_low * ci_up > 0, .before = 1)

}))
slopes <- mutate(slopes, term = sub("^PartSop_", "", term))
write.csv(slopes, "revision/results/E4_slopes.csv", row.names = FALSE)

# ADDITION (revision of 2026-11-12): matched-penalty refits. Each fit above
# selects its own lambda_1se, and glmnet rescales penalty.factor to sum to
# the number of columns, so the effective penalty on the m feature slopes of
# a fit with k unpenalized covariates is lambda_slope = lambda_1se (m + k) / m
# (lambda_slope above): the columns of the slope table differ in their
# penalty as well as in their covariates. Each covariate model is refitted
# at lambda = lambda_rows m / (m + k), so that its slopes carry the
# effective penalty lambda_rows = lambda_1se of the no-covariate fit on the
# same arias (same_rows). Off-path lambdas are inserted into the cv.glmnet
# path, as in E5's coef_at(). Model-based Bonferroni intervals over the m
# feature slopes, as above
lambda_rows <- fits$same_rows$cv$lambda.1se
refit_matched <- function(f) {

  s <- lambda_rows * f$m / length(f$pf)
  path <- sort(unique(c(f$cv$lambda, s)), decreasing = TRUE)
  fit <- glmnet(x = f$X, y = f$y, family = "binomial", alpha = 0,
                lambda = path, penalty.factor = f$pf)
  beta <- as.numeric(coef(fit, s = s))
  ci <- ridge_ci_pf(X = f$X, beta_hat = beta, lambda = nrow(f$X) * s / 2,
                    pf = f$pf, m = f$m)

  # Stationarity: X'(y - p) / n = lambda_rows beta on the penalized slopes
  # (up to glmnet's (n - 1) / n standardization factor)
  y_num <- as.numeric(f$y == levels(f$y)[2])
  p_hat <- drop(1 / (1 + exp(-cbind(1, f$X) %*% beta)))
  ratio <- drop(crossprod(f$X, y_num - p_hat)) / nrow(f$X) / beta[-1]
  ratio <- median(ratio[f$pf == 1]) / lambda_rows

  # Result
  return(list(ci = ci, lambda = s, ratio = ratio))

}
fits_matched <- lapply(fits[c("same_rows", names(cov_sets))], refit_matched)

# The derivation reproduces the no-covariate fit (k = 0), and every matched
# fit is stationary at the effective slope penalty lambda_rows
stopifnot(max(abs(fits_matched$same_rows$ci$estimate -
                    fits$same_rows$ci$estimate)) < 1e-8,
          max(abs(fits_matched$same_rows$ci$ci_low -
                    fits$same_rows$ci$ci_low)) < 1e-8,
          all(abs(sapply(fits_matched, `[[`, "ratio") - 1) < 0.01))
message("Matched-penalty refits: effective slope penalty ",
        signif(lambda_rows, 4), "; stationarity ratios ",
        paste(names(fits_matched),
              round(sapply(fits_matched, `[[`, "ratio"), 4), sep = " = ",
              collapse = ", "))
terms_matched <- union(terms, unlist(lapply(fits_matched, function(f) {

  is_sig(f$ci)

})))
slopes_matched <- bind_rows(lapply(names(fits_matched), function(fn) {

  mutate(filter(fits_matched[[fn]]$ci, term %in% terms_matched), fit = fn,
         n = nrow(fits[[fn]]$X), m = fits[[fn]]$m,
         lambda = fits_matched[[fn]]$lambda, lambda_slope = lambda_rows,
         sig = ci_low * ci_up > 0, .before = 1)

}))
slopes_matched <- mutate(slopes_matched, term = sub("^PartSop_", "", term))

# Significance counts per column, own and matched penalty
count_sig <- function(ci, fn, penalty, lambda, lambda_slope) {

  # Columns n_sig7 and sig7 keep their names: the paper's significant
  # slopes kept in this fit, however many the paper's fit has
  sig_fn <- is_sig(ci)
  kept <- paste(sub("^PartSop_", "", intersect(sig_paper, sig_fn)),
                collapse = ", ")
  other <- paste(sub("^PartSop_", "", setdiff(sig_fn, sig_paper)),
                 collapse = ", ")
  tibble(fit = fn, penalty = penalty, k = sum(grepl("^cov_", ci$term)),
         lambda = lambda, lambda_slope = lambda_slope,
         n_sig7 = sum(sig_paper %in% sig_fn), n_sig = length(sig_fn),
         sig7 = kept, sig_other = other)

}
slope_counts <- bind_rows(lapply(names(fits), function(fn) {

  f <- fits[[fn]]
  count_sig(ci = f$ci, fn = fn, penalty = "own", lambda = f$cv$lambda.1se,
            lambda_slope = f$cv$lambda.1se * length(f$pf) / f$m)

}), lapply(names(fits_matched), function(fn) {

  count_sig(ci = fits_matched[[fn]]$ci, fn = fn, penalty = "matched",
            lambda = fits_matched[[fn]]$lambda, lambda_slope = lambda_rows)

}))
write.csv(slope_counts, "revision/results/E4_slope_counts.csv",
          row.names = FALSE)
print(as.data.frame(slope_counts), digits = 3)

# Change of the interval-type slopes (interval-class percentages) among the
# paper's significant ones at matched penalty, relative to the no-covariate
# fit on the same arias
interval_terms <- sub("^PartSop_", "",
                      grep("^PartSop_Intervals", sig_paper, value = TRUE))
est_rows <- slopes_matched$estimate[slopes_matched$fit == "same_rows"]
names(est_rows) <- slopes_matched$term[slopes_matched$fit == "same_rows"]
slopes_matched$pct_vs_rows <- 100 * (slopes_matched$estimate /
                                       est_rows[slopes_matched$term] - 1)
write.csv(slopes_matched, "revision/results/E4_slopes_matched.csv",
          row.names = FALSE)

# Covariate coefficients of the fit with all covariates (log-odds of
# masculine against the reference level; marginal model-based SEs)
cov_coefs <- select(filter(fits$all$ci, grepl("^cov_", term)), term,
                    estimate, std_error)
write.csv(cov_coefs, "revision/results/E4_covariate_coefs.csv",
          row.names = FALSE)
print(as.data.frame(cov_coefs), digits = 3)

}

## Gender within each rank tier
{

tiers <- list()
for (tr in c("primo", "secondo")) {

  d_t <- filter(d, rank3 == tr)
  g_t <- as.character(d_t$Character)

  # The k_tier folds stratified by gender pair one feminine and one
  # masculine character per fold only if the tier holds k_tier characters
  # of each gender.
  stopifnot(all(table(d_t$y[!duplicated(g_t)]) == k_tier))
  for (s in seeds_rep) {

    fold <- group_folds(g = g_t, k = k_tier, strata = d_t$y, seed = s)
    check_folds(fold = fold, g = g_t)
    message("== tier ", tr, ", seed ", s, ": ", length(unique(g_t)),
            " characters, ", nrow(d_t), " arias")
    cv_t <- cv_oof(df = d_t[, c(feats, "y")], fold = fold, alpha = 0,
                   inner_group = g_t, seed = seed_inner, mc_cores = mc_cores)
    tiers[[length(tiers) + 1]] <-
      mutate(oof_metrics(oof = cv_t$oof)$summary, tier = tr, seed = s,
             n = nrow(d_t), n_masc = sum(d_t$y == "Masculine"),
             n_char = length(unique(g_t)),
             n_null_1se = sum(cv_t$folds$null_1se),
             n_one_class = sum(cv_t$folds$one_class_test))

  }

}
tiers <- mutate(bind_rows(tiers),
                rule = ifelse(rule == "p_1se", "lambda_1se", "lambda_min"))
tier_summary <- select(summarise(group_by(tiers, tier, rule), n_rep = n(),
                                 n = first(n), n_masc = first(n_masc),
                                 n_char = first(n_char),
                                 acc_sd = sd(acc), auc_sd_rep = sd(auc),
                                 acc = mean(acc), bal_acc = mean(bal_acc),
                                 auc = mean(auc), acc_mc = mean(acc_mc),
                                 n_null_1se = sum(n_null_1se),
                                 n_folds = n_rep * k_tier,
                                 n_one_class = sum(n_one_class),
                                 .groups = "drop"),
                       tier, rule, n, n_masc, n_char, n_rep, acc, acc_sd,
                       bal_acc, auc, auc_sd_rep, acc_mc, n_null_1se, n_folds,
                       n_one_class)
write.csv(tiers, "revision/results/E4_tiers_runs.csv", row.names = FALSE)
write.csv(tier_summary, "revision/results/E4_tiers.csv", row.names = FALSE)
print(as.data.frame(tier_summary), digits = 3)

}

## Summary
{

t_total <- difftime(Sys.time(), t_start, units = "mins")
tab_gain <- select(mutate(gain_summary, rule = sub("lambda_", "", rule),
                          gain_auc = sprintf("%+.3f (%.3f)", gain_auc,
                                             gain_auc_sd),
                          gain_acc = sprintf("%+.3f (%.3f)", gain_acc,
                                             gain_acc_sd),
                          null_1se = paste0(n_null_1se, "/", n_rep * k),
                          warn = paste0(n_warn_ridge, "/", n_warn_glm),
                          sep = paste0(n_sep_ridge, "/", n_sep_glm)),
                   scheme, set, rule, auc_feat, auc_cov, auc_fc, gain_auc,
                   auc_feat_adj, acc_feat, acc_cov, acc_fc, gain_acc,
                   null_1se, warn, sep)
fmt_ci <- function(est, lo, up, sig) {

  sprintf("%.3f [%.3f, %.3f]%s", est, lo, up, ifelse(sig, " *", ""))

}
tab_slopes <- mutate(slopes, cell = sprintf("%.3f%s", estimate,
                                            ifelse(sig, " *", "")))
tab_slopes <- tidyr::pivot_wider(select(tab_slopes, term, fit, cell),
                                 names_from = fit, values_from = cell)
tab_matched <- mutate(slopes_matched, cell = sprintf("%.3f%s", estimate,
                                                     ifelse(sig, " *", "")))
tab_matched <- tidyr::pivot_wider(select(tab_matched, term, fit, cell),
                                  names_from = fit, values_from = cell)
tab_counts <- select(slope_counts, fit, penalty, k, lambda, lambda_slope,
                     n_sig7, n_sig)
shrink_line <- function(fn) {

  d <- slopes_matched[slopes_matched$fit == fn &
                        slopes_matched$term %in% interval_terms, ]
  if (nrow(d) == 0) return(paste0(fn, " none"))
  paste0(fn, " ", paste0(d$term, " ", sprintf("%+.0f%%", d$pct_vs_rows),
                         collapse = ", "))

}
tab_slopes_ci <- mutate(filter(slopes,
                               fit %in% c("paper", "confounders", "all")),
                        cell = fmt_ci(estimate, ci_low, ci_up, sig))
tab_slopes_ci <- tidyr::pivot_wider(select(tab_slopes_ci, term, fit, cell),
                                    names_from = fit, values_from = cell)
print(as.data.frame(tab_slopes))

# Key numbers for the bullets
g_get <- function(sc, st, ru, col) {

  gain_summary[[col]][gain_summary$scheme == sc & gain_summary$set == st &
                        gain_summary$rule == ru]

}
set_line <- function(sc, ru, col) {

  v <- sapply(names(cov_sets), function(st) {

    g_get(sc = sc, st = st, ru = ru, col = col)

  })
  paste0(names(v), " ", sprintf("%.3f", v), collapse = ", ")

}
sig_line <- function(fn) {

  sig_fn <- sub("^PartSop_", "", is_sig(fits[[fn]]$ci))
  s_p <- sub("^PartSop_", "", sig_paper)
  gained <- setdiff(sig_fn, s_p)
  paste0(fn, ": ", sum(s_p %in% sig_fn), " of ", n_paper, " (kept: ",
         paste(intersect(s_p, sig_fn), collapse = ", "), "; new: ",
         ifelse(length(gained) == 0, "none", paste(gained, collapse = ", ")),
         ")")

}
warn_tab <- filter(gain_summary, rule == "lambda_1se")
t_get <- function(tr, ru, col) {

  tier_summary[[col]][tier_summary$tier == tr & tier_summary$rule == ru]

}
bullets <- c(sprintf(paste0("Composer folds, lambda_min: features alone AUC ",
                            "%.3f; all covariates alone %.3f; features + ",
                            "covariates %.3f, a gain of %+.3f (sd %.3f over ",
                            "repeats) from the features beyond the ",
                            "covariates; the covariate-adjusted feature score ",
                            "alone has AUC %.3f. Per covariate set, adjusted ",
                            "feature-score AUC: %s."),
                     g_get("composer", "all", "lambda_min", "auc_feat"),
                     g_get("composer", "all", "lambda_min", "auc_cov"),
                     g_get("composer", "all", "lambda_min", "auc_fc"),
                     g_get("composer", "all", "lambda_min", "gain_auc"),
                     g_get("composer", "all", "lambda_min", "gain_auc_sd"),
                     g_get("composer", "all", "lambda_min", "auc_feat_adj"),
                     set_line(sc = "composer", ru = "lambda_min",
                              col = "auc_feat_adj")),
             sprintf(paste0("Character folds, lambda_min: features alone AUC ",
                            "%.3f; covariates alone %.3f (per set: %s); ",
                            "features + covariates %.3f; adjusted feature ",
                            "score %.3f (per set: %s). Drama and tier are ",
                            "(nearly) constant within character, so out of ",
                            "character their effects are learned from the ",
                            "other characters of the same drama/tier, whose ",
                            "gender mix is pushed against the held-out one: ",
                            "covariate-only AUCs can fall below 0.5, and the ",
                            "full-model gain is not interpretable there. The ",
                            "adjusted feature score is the quantity to read ",
                            "under character folds."),
                     g_get("character", "all", "lambda_min", "auc_feat"),
                     g_get("character", "all", "lambda_min", "auc_cov"),
                     set_line(sc = "character", ru = "lambda_min",
                              col = "auc_cov"),
                     g_get("character", "all", "lambda_min", "auc_fc"),
                     g_get("character", "all", "lambda_min", "auc_feat_adj"),
                     set_line(sc = "character", ru = "lambda_min",
                              col = "auc_feat_adj")),
             sprintf(paste0("Affect alone (passion, fixed by the libretto): ",
                            "covariate-only AUC %.3f (composer folds) and ",
                            "%.3f (character folds) vs. %.3f and %.3f for the ",
                            "features. The features adjusted for affect have ",
                            "AUC %.3f and %.3f (lambda_min)."),
                     g_get("composer", "passion", "lambda_min", "auc_cov"),
                     g_get("character", "passion", "lambda_min", "auc_cov"),
                     g_get("composer", "passion", "lambda_min", "auc_feat"),
                     g_get("character", "passion", "lambda_min", "auc_feat"),
                     g_get("composer", "passion", "lambda_min",
                           "auc_feat_adj"),
                     g_get("character", "passion", "lambda_min",
                           "auc_feat_adj")),
             paste0("Final ridge (lambda_1se, Bonferroni over the feature ",
                    "slopes), slopes of the paper's ", n_paper,
                    " that stay significant: ",
                    paste(sapply(setdiff(names(fits), "paper"), sig_line),
                          collapse = "; "), "."),
             paste0("Effective slope penalty lambda_1se (m + k) / m of the ",
                    "own-lambda fits: ",
                    paste0(slope_counts$fit[slope_counts$penalty == "own"],
                           " ",
                           sprintf("%.3f",
                                   slope_counts$lambda_slope[
                                     slope_counts$penalty == "own"]),
                           collapse = ", "),
                    ". At the matched penalty of same_rows (",
                    sprintf("%.3f", lambda_rows), "), slopes of the paper's ",
                    n_paper, " that stay significant: ",
                    paste0(slope_counts$fit[slope_counts$penalty == "matched"],
                           " ", slope_counts$n_sig7[slope_counts$penalty ==
                                                      "matched"],
                           "/", n_paper, collapse = ", "),
                    ". Interval-type slopes at matched penalty vs. same_rows: ",
                    shrink_line("rank"), "; ", shrink_line("passion"), "."),
             sprintf(paste0("Within a rank tier (character folds, k = %d, ",
                            "mean of %d repeats): primo AUC %.3f (lambda_min) ",
                            "/ %.3f (lambda_1se), secondo AUC %.3f / %.3f; ",
                            "lambda_1se was the null model in %d of %d primo ",
                            "folds and %d of %d secondo folds. Each tier ",
                            "holds only %d characters (%d + %d)."),
                     k_tier, length(seeds_rep),
                     t_get("primo", "lambda_min", "auc"),
                     t_get("primo", "lambda_1se", "auc"),
                     t_get("secondo", "lambda_min", "auc"),
                     t_get("secondo", "lambda_1se", "auc"),
                     t_get("primo", "lambda_1se", "n_null_1se"),
                     t_get("primo", "lambda_1se", "n_folds"),
                     t_get("secondo", "lambda_1se", "n_null_1se"),
                     t_get("secondo", "lambda_1se", "n_folds"),
                     2 * k_tier, k_tier, k_tier),
             sprintf(paste0("Safeguards: warnings / separated folds in the ",
                            "covariate runs (ridge, glm; all folds and ",
                            "repeats): %s; covariates constant in a training ",
                            "fold and left out: kept per fold ranges %s."),
                     paste0(warn_tab$scheme, "/", warn_tab$set, " ",
                            warn_tab$n_warn_ridge, "/", warn_tab$n_sep_ridge,
                            ", ", warn_tab$n_warn_glm, "/", warn_tab$n_sep_glm,
                            collapse = "; "),
                     paste0(unique(paste0(gain_summary$set, " ",
                                          gain_summary$n_cov_kept_min, "-",
                                          gain_summary$n_cov_kept_max, "/",
                                          gain_summary$n_cov)),
                            collapse = ", ")))
fem_other <- d[d$rank3 == "other" & d$y == "Feminine", ]
chars_other <- paste(unique(as.character(fem_other$Character)),
                     collapse = ", ")
n_joy <- table(d$y[d$Basic_passion %in% "joy"])
limits <- c(paste0("RoleType beyond the tier is defined by gender ",
                   "(Prima donna vs. Primo soprano), so only the tier (primo, ",
                   "secondo, other) can be adjusted for; tier is fixed per ",
                   "character, and the 'other' tier is all masculine except ",
                   chars_other, "'s ", nrow(fem_other), " arias, so holding ",
                   chars_other, " out separates the tier covariate."),
            paste0("Basic_passion is fixed per aria text by the libretto, ",
                   "upstream of the music: adjusting for it estimates the ",
                   "gender effect not mediated by affect. It is a mediator ",
                   "(or a feature of the dramatic role), not a confounder, ",
                   "and the adjusted model answers a different question."),
            paste0("\"joy\" (", n_joy[["Feminine"]], " feminine vs. ",
                   n_joy[["Masculine"]], " masculine arias) was merged into ",
                   "\"other\" to avoid perfect separation."),
            paste0("Drama and tier are (nearly) constant within character, so ",
                   "under leave-character-out folds they are character-level ",
                   "attributes learned from the other characters."))
md <- c("# E4: structured covariates (rank, affect, decade, drama)",
        "",
        paste0("Generated by `revision/E4_confounders.R` on ", Sys.Date(),
               "; run time ", round(t_total, 1), " min."),
        "",
        "## Tuning choices",
        "",
        paste0("- ", tuning),
        "",
        "## Gain of the features beyond the covariates",
        "",
        paste0("Fold-averaged AUC and pooled accuracy, mean over ",
               length(seeds_rep), " repeats. auc_feat: features only; ",
               "auc_cov: covariates only (glm); auc_fc: features + ",
               "unpenalized covariates; gain = fc minus covariates only (sd ",
               "over repeats); auc_feat_adj: AUC of the covariate-adjusted ",
               "feature score X_feat beta_feat from the fc model (0.5 in a ",
               "fold where the rule's lambda is the null model). null_1se: ",
               "folds with lambda_1se at the null model. warn, sep: warnings ",
               "and separated folds in the ridge/glm fits, over all repeats."),
        "",
        knitr::kable(tab_gain, format = "pipe", digits = 3),
        "",
        "## Bonferroni-significant slopes with and without covariates",
        "",
        paste0("Estimate, * = Bonferroni 95% CI excludes 0 (m = ",
               fits$all$m, " feature slopes). paper: all ",
               nrow(fits$paper$X), " arias (qmd fit); same_rows: the ",
               nrow(d), " E4 arias, no covariates; ",
               "other columns: plus that covariate set, unpenalized. Full CIs ",
               "in `E4_slopes.csv`; covariate coefficients in ",
               "`E4_covariate_coefs.csv`."),
        "",
        knitr::kable(tab_slopes, format = "pipe"),
        "",
        paste0("Estimate [Bonferroni 95% CI] for the paper's fit and the two ",
               "adjusted fits:"),
        "",
        knitr::kable(tab_slopes_ci, format = "pipe"),
        "",
        "## Matched-penalty refits",
        "",
        paste0("Each covariate model refitted at glmnet lambda = lambda_rows ",
               "m / (m + k), so that its feature slopes carry the effective ",
               "penalty lambda_rows = ",
               sprintf("%.4f", lambda_rows), " of same_rows (glmnet rescales ",
               "penalty.factor to sum to the number of columns). ",
               "Estimate, * = Bonferroni 95% CI excludes 0. Full CIs in ",
               "`E4_slopes_matched.csv`; counts in `E4_slope_counts.csv`."),
        "",
        knitr::kable(tab_matched, format = "pipe"),
        "",
        paste0("Penalties and Bonferroni-significant slopes per column ",
               "(n_sig7: of the paper's ", n_paper, "; n_sig: all feature ",
               "slopes):"),
        "",
        knitr::kable(tab_counts, format = "pipe", digits = 4),
        "",
        "## Gender within rank tiers",
        "",
        knitr::kable(tier_summary, format = "pipe", digits = 3),
        "",
        "## Conclusions",
        "",
        paste0("- ", bullets),
        "",
        "## Limits",
        "",
        paste0("- ", limits))
writeLines(md, "revision/results/E4_summary.md")
message("E4 done in ", round(t_total, 1), " min")

}
