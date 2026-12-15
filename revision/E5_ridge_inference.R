
# E5_ridge_inference.R: inferential target and robustness of the ridge
# confidence intervals of case_studies.qmd (Reviewer #2, major comment 7)
# and a cheap misspecification check (Reviewer #2, minor comment 5).
#
# Estimand. The intervals of the paper (main_plosone.tex, Eqs. asympvar,
# asympbias, and cis) target the population ridge projection beta_lambda:
# the minimizer of the expected logistic loss plus lambda ||beta_{-1}||^2 at
# the selected lambda, on the standardized baked features. They target
# neither the unpenalized logistic coefficients nor any causal effect, and
# each slope is a partial association given the other retained features.
# If the logistic model is misspecified, beta_lambda is still well defined,
# but the model-based (Fisher information) meat of the sandwich is wrong and
# is replaced by the empirical outer product of the per-aria estimating
# functions (likelihood scores centred at their share of the penalty
# gradient, so that they sum to zero at the ridge solution; revision of
# 2026-11-12, the phase-1 run left them uncentred); if arias are dependent
# within composers, productions, characters, or singers, they are summed
# within clusters first. No covariance below accounts for
# the data-driven lambda (cv.glmnet, lambda.1se) or feature set (name-based
# selection, zv/nzv/missingness filters, kNN imputation, |r| > 0.8
# correlation filter, all prepped on the full data): every interval is
# conditional on both. Steps 3 and 4 measure how much those two choices
# move.
#
# Steps: (0) reproduce the paper's final fits; (1) cluster-robust intervals;
# (2) lambda sensitivity; (3) composer cluster bootstrap with lambda
# re-selected; (4) feature-filter instability over the same replicates;
# (5) comparison and summary; (6) quadratic-terms misspecification check.
# Out-of-fold ridge vs. random forest under grouped validation is E1's job.
#
# Run from the repository root: Rscript revision/E5_ridge_inference.R

source("revision/helpers.R")
t_start <- Sys.time()

## Setup
{

# Confidence level, with Bonferroni over the p slopes of each case study as
# in case_studies.qmd (the intercept keeps a marginal interval)
level <- 0.95

# Folds of cv.glmnet and fold seed of the qmd final fit (lambda.1se rule)
n_folds <- 10
seed_qmd <- 42

# Composer cluster bootstrap: replicates and seed of the composer draws;
# replicate b seeds its inner folds with seed_boot + b
B <- 200
seed_boot <- 987202226

# Cores for parallel::mclapply()
mc_cores <- 3

# Correlation filter threshold of preprocess_recipe(), and the lower edge of
# the band of raw-feature pairs tracked for filter flips
corr_threshold <- 0.80
corr_band <- 0.70

# Clusterings for the sandwich. "aria" makes every aria its own cluster:
# the heteroskedasticity-robust (misspecification) sandwich. Anonymous
# composers and unknown singers are singletons (see load_corpus())
clusterings <- c(aria = "AriaId", composer = "composer_id",
                 production = "production", character = "Character",
                 singer = "singer_id")

message("E5 tuning: level = ", level, ", Bonferroni over the p slopes; ",
        n_folds, "-fold y-stratified cv.glmnet, lambda.1se, fold seed ",
        seed_qmd, "; composer bootstrap B = ", B, ", seed ", seed_boot,
        "; correlation filter ", corr_threshold, "; mc_cores = ", mc_cores)

dir.create("revision/results", showWarnings = FALSE, recursive = TRUE)
df_all <- load_corpus()
feats <- select_sop_features(df_all)
stopifnot(length(feats) == 73)

# Case study subsets and targets, as in the qmd (positive class second)
aligned <- (df_all$Gender == "Feminine" & df_all$Sex %in% "Female") |
  (df_all$Gender == "Masculine" & df_all$Sex %in% "Male")
cs_def <- list("1" = list(rows = rep(TRUE, nrow(df_all)), y = "Gender"),
               "2" = list(rows = aligned, y = "Gender"),
               "3" = list(rows = !is.na(df_all$Sex), y = "Sex"))

}

## Functions
{

# Ridge coefficients at the glmnet-scale penalty s. On-path values are read
# off the cv.glmnet path; off-path values refit the path with s inserted,
# which is what coef(exact = TRUE) does, without its fragile update() call
coef_at <- function(cv, X, y, s) {

  if (s %in% cv$lambda) {

    return(drop(as.matrix(coef(cv, s = s))))

  }
  path <- sort(unique(c(cv$lambda, s)), decreasing = TRUE)
  fit <- glmnet(x = X, y = y, family = "binomial", alpha = 0, lambda = path)
  return(drop(as.matrix(coef(fit, s = s))))

}


# Long table of slope intervals from estimates, standard errors, and a
# critical value; the scalar labels go through ...
ci_long <- function(term, est, se, crit, ...) {

  tibble(..., term = term, estimate = unname(est), std_error = unname(se),
         ci_low = estimate - crit * std_error,
         ci_up = estimate + crit * std_error,
         sig = ci_low * ci_up > 0)

}


# Squares and pairwise products of the columns of X, standardized
quad_terms <- function(X) {

  ij <- which(upper.tri(diag(ncol(X)), diag = TRUE), arr.ind = TRUE)
  Q <- X[, ij[, 1], drop = FALSE] * X[, ij[, 2], drop = FALSE]
  colnames(Q) <- paste0(colnames(X)[ij[, 1]], ":", colnames(X)[ij[, 2]])
  Q <- scale(Q)
  stopifnot(all(is.finite(Q)))
  return(Q)

}


# Out-of-fold ridge predictions of several designs on the same y-stratified
# outer folds, with lambda chosen by an inner y-stratified cv.glmnet
oof_compare <- function(designs, y, seed) {

  set.seed(seed)
  fold <- caret::createFolds(y, k = n_folds, list = FALSE)
  run_fold <- function(f) {

    tr <- fold != f
    set.seed(seed + f)
    inner <- caret::createFolds(y[tr], k = n_folds, list = FALSE)
    bind_rows(lapply(names(designs), function(d) {

      X <- designs[[d]]
      cv <- cv.glmnet(x = X[tr, ], y = y[tr], family = "binomial",
                      alpha = 0, foldid = inner)
      p <- predict(cv, newx = X[!tr, , drop = FALSE],
                   s = c(cv$lambda.min, cv$lambda.1se), type = "response")
      tibble(design = d, fold = f, row = which(!tr), p_min = p[, 1],
             p_1se = p[, 2], null_1se = cv$lambda.1se >= max(cv$lambda))

    }))

  }
  return(bind_rows(parallel::mclapply(seq_len(n_folds), run_fold,
                                      mc.cores = mc_cores)))

}

}

## Case studies
{

ci_all <- list()
cl_info <- list()
boot_draws <- list()
boot_info <- list()
retention <- list()
pair_flips <- list()
quad_check <- list()
headlines <- list()
timing <- list()

for (cs in names(cs_def)) {

  message("\n=== Case study ", cs)
  t_cs <- Sys.time()
  meta <- df_all[cs_def[[cs]]$rows, ]
  df_cs <- droplevels(select(mutate(meta, y = .data[[cs_def[[cs]]$y]]),
                             all_of(feats), y))
  stopifnot(nlevels(df_cs$y) == 2)

  ## Step 0: reproduce the qmd final fit (ridge-inf-fit, ridge-inf-coefs)
  {

  # Recipe prepped on all arias of the case study, as in the qmd
  prep_cs <- prep(preprocess_recipe(data = df_cs))
  bk <- bake(prep_cs, new_data = NULL)
  stopifnot(identical(bk$y, df_cs$y))
  X <- as.matrix(select(bk, -y))
  y <- df_cs$y
  n <- nrow(X)
  p <- ncol(X)
  slopes <- colnames(X)
  set.seed(seed_qmd)
  foldid <- caret::createFolds(y, k = n_folds, list = FALSE)
  cv <- cv.glmnet(x = X, y = y, family = "binomial", alpha = 0,
                  foldid = foldid)
  l1se <- cv$lambda.1se
  stopifnot(l1se < max(cv$lambda))
  beta <- coef_at(cv = cv, X = X, y = y, s = l1se)
  ci_model <- logistic_ridge_ci(X = X, beta_hat = beta, lambda = n * l1se / 2,
                                level = level, m = p)

  # Headline slopes: Bonferroni-significant under the model-based covariance.
  # The agreement with the paper's CS1 fit is checked in case_studies.qmd,
  # which runs after this script and reads E5_ci_long.csv.
  headline <- slopes[ci_model$ci_low[-1] * ci_model$ci_up[-1] > 0]
  headlines[[cs]] <- headline
  message("Fitted CS", cs, ": n = ", n, ", p = ", p,
          ", lambda.1se = ", signif(l1se, 4), " (paper scale ",
          signif(l1se / 2, 4), "), lambda.min = ", signif(cv$lambda.min, 4),
          "; ", length(headline), " Bonferroni-significant slopes")

  }

  ## Step 1: cluster-robust intervals at lambda.1se
  {

  z_bonf <- qnorm(1 - (1 - level) / (2 * p))
  ci_cs <- list(ci_long(case_study = cs, method = "model",
                        lambda_rule = "lambda_1se", lambda = l1se,
                        term = slopes, est = beta[-1],
                        se = ci_model$std_error[-1], crit = z_bonf))
  X1 <- cbind(1, X)
  y01 <- as.numeric(y == levels(y)[2])
  p_hat <- drop(1 / (1 + exp(-X1 %*% beta)))
  se_cl <- list()
  for (k in c(names(clusterings), "composer_x_singer")) {

    g <- if (k == "composer_x_singer") {

      paste(meta$composer_id, meta$singer_id, sep = "|")

    } else {

      as.character(meta[[clusterings[k]]])

    }
    ci_k <- logistic_ridge_ci(X = X, beta_hat = beta, lambda = n * l1se / 2,
                              level = level, m = p, y = y, cluster = g)
    se_cl[[k]] <- ci_k$std_error[-1]
    if (k == "composer_x_singer") next

    # Rank of the cluster-summed scores, centred as in logistic_ridge_ci()
    # (2 lambda / n = l1se): with fewer clusters than coefficients the
    # cluster-robust covariance is singular
    G <- length(unique(g))
    rank_meat <- qr(rowsum(sweep(X1 * (y01 - p_hat), 2, c(0, l1se * beta[-1])),
                           group = g))$rank
    cl_info[[length(cl_info) + 1]] <-
      tibble(case_study = cs, clustering = k, G = G, n = n, coefs = p + 1,
             rank_meat = rank_meat, singular = rank_meat < p + 1)
    ci_cs[[length(ci_cs) + 1]] <-
      ci_long(case_study = cs, method = paste0("cluster_", k),
              lambda_rule = "lambda_1se", lambda = l1se, term = slopes,
              est = beta[-1], se = ci_k$std_error[-1], crit = z_bonf)

    # Few clusters: conservative t quantile with G - 1 degrees of freedom
    if (k == "character") {

      ci_cs[[length(ci_cs) + 1]] <-
        ci_long(case_study = cs, method = "cluster_character_t",
                lambda_rule = "lambda_1se", lambda = l1se, term = slopes,
                est = beta[-1], se = ci_k$std_error[-1],
                crit = qt(1 - (1 - level) / (2 * p), df = G - 1))

    }

  }

  # Two-way clustering by the crossed composer and singer (Cameron, Gelbach,
  # and Miller, 2011, J. Bus. Econ. Stat. 29(2):238--249):
  # V = V_composer + V_singer - V_(composer x singer). A negative diagonal
  # gives NA, counted below
  var_2w <- se_cl$composer^2 + se_cl$singer^2 - se_cl$composer_x_singer^2
  if (any(var_2w < 0)) {

    message("Two-way clustering CS", cs, ": ", sum(var_2w < 0),
            " negative variances set to NA")

  }
  ci_cs[[length(ci_cs) + 1]] <-
    ci_long(case_study = cs, method = "cluster_composer_singer",
            lambda_rule = "lambda_1se", lambda = l1se, term = slopes,
            est = beta[-1], se = sqrt(replace(var_2w, var_2w < 0, NA)),
            crit = z_bonf)

  }

  ## Step 2: lambda sensitivity, model-based and composer-clustered
  {

  lambdas <- c(lambda_min = cv$lambda.min, half_1se = l1se / 2,
               double_1se = 2 * l1se)
  for (r in names(lambdas)) {

    s <- unname(lambdas[r])
    b_r <- coef_at(cv = cv, X = X, y = y, s = s)
    for (cov in c("model", "composer")) {

      g <- if (cov == "composer") meta$composer_id else NULL
      ci_r <- logistic_ridge_ci(X = X, beta_hat = b_r, lambda = n * s / 2,
                                level = level, m = p, y = y, cluster = g)
      ci_cs[[length(ci_cs) + 1]] <-
        ci_long(case_study = cs,
                method = if (cov == "model") "model" else "cluster_composer",
                lambda_rule = r, lambda = s, term = slopes, est = b_r[-1],
                se = ci_r$std_error[-1], crit = z_bonf)

    }

  }

  }

  ## Steps 3 and 4: composer cluster bootstrap and feature-filter flips
  {

  # Composers drawn with replacement, all their arias stacked
  rows_by_comp <- split(seq_len(n), meta$composer_id)
  G_comp <- length(rows_by_comp)
  set.seed(seed_boot + as.integer(cs))
  draws <- replicate(B, sample.int(G_comp, size = G_comp, replace = TRUE))

  # Raw-feature pairs near or above the correlation threshold, on all arias
  R_full <- suppressWarnings(cor(df_cs[, feats],
                                 use = "pairwise.complete.obs"))
  ij <- which(upper.tri(R_full) & abs(R_full) >= corr_band, arr.ind = TRUE)
  pairs <- tibble(a = feats[ij[, 1]], b = feats[ij[, 2]],
                  r_full = R_full[ij])
  pair_vars <- unique(c(pairs$a, pairs$b))

  # ponytail: the refit uses the baked design of the full data (filters,
  # kNN imputation, correlation step, and standardization fixed), only the
  # rows resampled. Re-running the pipeline would change the retained set
  # between replicates, so a slope would not keep its meaning (its partial
  # adjustment set) and its bootstrap distribution would mix different
  # estimands. The selection variability is measured apart below (prep on
  # each raw replicate). Upgrade path: full-pipeline bootstrap with NA for
  # dropped features, reported per retained set.
  boot_one <- function(b) {

    rows <- unlist(rows_by_comp[draws[, b]], use.names = FALSE)
    n_warn <- 0
    count_warn <- function(w) {

      n_warn <<- n_warn + 1
      invokeRestart("muffleWarning")

    }

    # Step 4: full recipe prepped on the raw replicate
    d_rows <- df_cs[rows, ]
    kept <- withCallingHandlers(colnames(bake(prep(preprocess_recipe(d_rows)),
                                              new_data = NULL)),
                                warning = count_warn)
    R_b <- suppressWarnings(cor(df_cs[rows, pair_vars],
                                use = "pairwise.complete.obs"))

    # Step 3: lambda re-selected by 10-fold y-stratified inner CV. The copies
    # of a resampled aria share an inner fold, as in CV on distinct arias;
    # split copies would make the CV loss optimistic and lambda too small
    X_b <- X[rows, , drop = FALSE]
    y_b <- y[rows]
    fold_b <- group_folds(g = rows, k = n_folds, strata = y_b,
                          seed = seed_boot + b)
    cv_b <- withCallingHandlers(cv.glmnet(x = X_b, y = y_b, family = "binomial",
                                          alpha = 0, foldid = fold_b),
                                warning = count_warn)
    list(info = tibble(case_study = cs, rep = b, n = length(rows),
                       n_composers = length(unique(draws[, b])),
                       lambda_1se = cv_b$lambda.1se,
                       lambda_min = cv_b$lambda.min,
                       null_1se = cv_b$lambda.1se >= max(cv_b$lambda),
                       n_zero_sd = sum(apply(X_b, 2, sd) == 0),
                       n_warn = n_warn),
         coef_sel = coef_at(cv = cv_b, X = X_b, y = y_b, s = cv_b$lambda.1se),
         coef_fixed = coef_at(cv = cv_b, X = X_b, y = y_b, s = l1se),
         kept = feats %in% kept,
         r = R_b[cbind(pairs$a, pairs$b)])

  }
  t_boot <- Sys.time()
  boot <- parallel::mclapply(seq_len(B), boot_one, mc.cores = mc_cores,
                             mc.set.seed = FALSE)
  stopifnot(!any(sapply(boot, inherits, what = "try-error")))
  t_boot <- difftime(Sys.time(), t_boot, units = "mins")
  info_b <- bind_rows(lapply(boot, `[[`, "info"))
  boot_info[[cs]] <- info_b
  sel <- t(sapply(boot, `[[`, "coef_sel"))[, -1, drop = FALSE]
  fixed <- t(sapply(boot, `[[`, "coef_fixed"))[, -1, drop = FALSE]
  stopifnot(identical(colnames(sel), slopes))
  message("Bootstrap CS", cs, ": B = ", B, " in ", round(t_boot, 2),
          " min; lambda.1se at the null model: ", sum(info_b$null_1se),
          "; columns with zero sd: ", sum(info_b$n_zero_sd > 0),
          " replicates; warnings: ", sum(info_b$n_warn))
  boot_draws[[cs]] <- bind_rows(tibble(case_study = cs, lambda = "reselected",
                                       rep = rep(seq_len(B), p),
                                       term = rep(slopes, each = B),
                                       estimate = c(sel)),
                                tibble(case_study = cs, lambda = "fixed_1se",
                                       rep = rep(seq_len(B), p),
                                       term = rep(slopes, each = B),
                                       estimate = c(fixed)))

  # Normal-approximation Bonferroni intervals from the bootstrap SEs, plus
  # percentile intervals. With B = 200 the Bonferroni percentile level
  # (1 - level) / (2 p) lies below 1 / B: those intervals are essentially
  # the sample range, so they exclude zero iff (almost) every replicate has
  # the same sign. The normal interval of the re-selected bootstrap is
  # centred at the lambda.1se estimate, but its spread mixes estimands (a
  # slope's shrinkage tracks the replicate's lambda), so it is reported and
  # not used as a significance check
  probs_bonf <- c((1 - level) / (2 * p), 1 - (1 - level) / (2 * p))
  probs_95 <- c((1 - level) / 2, 1 - (1 - level) / 2)
  for (bm in c("boot_fixed", "boot_reselect")) {

    draws_bm <- if (bm == "boot_fixed") fixed else sel
    ci_cs[[length(ci_cs) + 1]] <-
      ci_long(case_study = cs, method = bm,
              lambda_rule =
                if (bm == "boot_fixed") "lambda_1se" else "reselected",
              lambda = l1se, term = slopes, est = beta[-1],
              se = apply(draws_bm, 2, sd), crit = z_bonf)

  }
  for (pm in c("boot_pct_bonf", "boot_pct_95")) {

    q <- apply(sel, 2, quantile,
               probs = if (pm == "boot_pct_bonf") probs_bonf else probs_95)
    ci_cs[[length(ci_cs) + 1]] <-
      tibble(case_study = cs, method = pm, lambda_rule = "reselected",
             lambda = l1se, term = slopes, estimate = unname(beta[-1]),
             std_error = NA_real_, ci_low = q[1, ], ci_up = q[2, ],
             sig = ci_low * ci_up > 0)

  }
  ci_all[[cs]] <- bind_rows(ci_cs)

  # Feature retention over the replicates
  kept_mat <- sapply(boot, `[[`, "kept")
  retention[[cs]] <- tibble(case_study = cs, feature = feats,
                            kept_full = feats %in% slopes,
                            share_kept = rowMeans(kept_mat))
  r_mat <- sapply(boot, `[[`, "r")
  in_a <- match(pairs$a, feats)
  in_b <- match(pairs$b, feats)
  pair_flips[[cs]] <-
    mutate(pairs, case_study = cs,
           share_above = rowMeans(abs(r_mat) > corr_threshold),
           kept_full_a = a %in% slopes, kept_full_b = b %in% slopes,
           share_both = rowMeans(kept_mat[in_a, ] & kept_mat[in_b, ]),
           share_a_only = rowMeans(kept_mat[in_a, ] & !kept_mat[in_b, ]),
           share_b_only = rowMeans(!kept_mat[in_a, ] & kept_mat[in_b, ]),
           share_neither = rowMeans(!kept_mat[in_a, ] & !kept_mat[in_b, ]),
           flips = pmax(share_both, share_a_only, share_b_only,
                        share_neither) < 1)

  }

  ## Step 6: quadratic terms vs. main effects, out of fold
  {

  # ponytail: preprocessing fixed at the full-data prep (as in step 3); the
  # leak is the same for every design, so the paired gain is fair
  designs <- list(main = X,
                  quad_headline = cbind(X, quad_terms(X[, headline,
                                                         drop = FALSE])),
                  quad_all = cbind(X, quad_terms(X)))
  oof <- oof_compare(designs = designs, y = y, seed = seed_qmd)
  oof$y01 <- y01[oof$row]
  quad_check[[cs]] <- bind_rows(lapply(c("p_min", "p_1se"), function(r) {

    summarise(group_by(mutate(oof, p = .data[[r]],
                              dev = -2 * (y01 * log(p) +
                                            (1 - y01) * log(1 - p))),
                       design),
              case_study = cs, rule = r, deviance = mean(dev),
              auc = auc_binary(factor(y01, levels = c(0, 1)), p),
              acc = mean((p > 0.5) == (y01 == 1)),
              null_1se_folds = sum(tapply(null_1se, fold, any)),
              fold_dev = list(tapply(dev, fold, mean)), .groups = "drop")

  }))
  quad_check[[cs]] <-
    mutate(group_by(quad_check[[cs]], rule),
           p_cols = sapply(design, function(d) ncol(designs[[d]])),
           dev_gain = deviance[design == "main"] - deviance,
           auc_gain = auc - auc[design == "main"],
           folds_better = sapply(fold_dev, function(fd) {

             sum(fd < fold_dev[[which(design == "main")]])

           }))
  quad_check[[cs]] <- select(ungroup(quad_check[[cs]]), -fold_dev)

  }

  timing[[cs]] <- tibble(case_study = cs,
                         minutes = as.numeric(difftime(Sys.time(), t_cs,
                                                       units = "mins")),
                         boot_minutes = as.numeric(t_boot))

}

}

## Comparison tables
{

ci_all <- bind_rows(ci_all)
cl_info <- bind_rows(cl_info)
boot_info <- bind_rows(boot_info)
retention <- bind_rows(retention)
pair_flips <- bind_rows(pair_flips)
quad_check <- bind_rows(quad_check)
timing <- bind_rows(timing)

# Counts per method: significant slopes, headline slopes kept, and the
# median ratio of standard errors to the model-based ones at the same lambda
se_ref <- select(filter(ci_all, method == "model"), case_study, lambda_rule,
                 term, se_ref = std_error)
counts <-
  summarise(group_by(left_join(ci_all, rename(se_ref, lr = lambda_rule),
                               by = c("case_study", "term",
                                      "lambda_rule" = "lr")),
                     case_study, method, lambda_rule),
            n_slopes = n(), n_sig = sum(sig),
            n_headline = length(headlines[[case_study[1]]]),
            headline_kept = sum(sig[term %in% headlines[[case_study[1]]]]),
            new_sig = sum(sig[!term %in% headlines[[case_study[1]]]]),
            se_ratio_median = median(std_error / se_ref),
            .groups = "drop")

# The reselected bootstrap rows compare to the lambda.1se model-based SEs
counts$se_ratio_median[counts$lambda_rule == "reselected" &
                         counts$method == "boot_reselect"] <-
  sapply(names(cs_def), function(cs) {

    d <- filter(ci_all, case_study == cs,
                method %in% c("boot_reselect", "model"),
                lambda_rule %in% c("reselected", "lambda_1se"))
    median(d$std_error[d$method == "boot_reselect"] /
             d$std_error[d$method == "model"])

  })

# Wide per-feature comparison at lambda.1se, plus bootstrap sign stability,
# lambda sign stability, and retention by the re-run filter
main_methods <- c("model", "cluster_aria", "cluster_composer",
                  "cluster_production", "cluster_singer",
                  "cluster_composer_singer", "cluster_character",
                  "cluster_character_t", "boot_fixed", "boot_reselect",
                  "boot_pct_bonf", "boot_pct_95")

# Covariances judged reliable for the lambda.1se estimand: the character
# clusterings are not (fewer clusters than coefficients, singular meat), nor
# the normal re-selected bootstrap (its spread mixes estimands across the
# bootstrap lambdas)
reliable <- c("model", "cluster_aria", "cluster_composer",
              "cluster_production", "cluster_singer",
              "cluster_composer_singer", "boot_fixed")
comparison <- bind_rows(lapply(names(cs_def), function(cs) {

  d <- filter(ci_all, case_study == cs,
              lambda_rule %in% c("lambda_1se", "reselected"))
  w <- select(filter(d, method == "model"), case_study, term, estimate)
  for (m in main_methods) {

    dm <- d[d$method == m, ]
    w[[paste0("se_", m)]] <- dm$std_error[match(w$term, dm$term)]
    w[[paste0("width_", m)]] <- (dm$ci_up - dm$ci_low)[match(w$term,
                                                             dm$term)]
    w[[paste0("sig_", m)]] <- dm$sig[match(w$term, dm$term)]

  }
  bd <- filter(boot_draws[[cs]], lambda == "reselected")
  lam <- filter(ci_all, case_study == cs, method == "model",
                lambda_rule != "reselected")
  mutate(w, headline = term %in% headlines[[cs]],
         boot_sign_stab = sapply(seq_along(term), function(j) {

           mean(sign(bd$estimate[bd$term == term[j]]) == sign(estimate[j]))

         }),
         lambda_signs_stable = sapply(term, function(tt) {

           length(unique(sign(lam$estimate[lam$term == tt]))) == 1

         }),
         lambda_sig_composer = sapply(term, function(tt) {

           dl <- filter(ci_all, case_study == cs, method == "cluster_composer",
                        lambda_rule != "reselected", term == tt)
           paste0(sum(dl$sig), "/", nrow(dl))

         }),
         share_kept =
           retention$share_kept[retention$case_study == cs][match(term, feats)],
         agree_model_composer_boot = sig_model == sig_cluster_composer &
           sig_model == sig_boot_fixed,
         robust = apply(as.matrix(pick(all_of(paste0("sig_", reliable)))),
                        1, all) & boot_sign_stab == 1)

}))

# Bootstrap lambda.1se distribution, glmnet scale and paper scale (/ 2)
lambda_boot <- summarise(group_by(boot_info, case_study), B = n(),
                         q05 = quantile(lambda_1se, 0.05),
                         median = median(lambda_1se),
                         q95 = quantile(lambda_1se, 0.95),
                         null_1se = sum(null_1se),
                         zero_sd_reps = sum(n_zero_sd > 0),
                         warnings = sum(n_warn), n_median = median(n),
                         .groups = "drop")
lambda_boot$lambda_full <- sapply(lambda_boot$case_study, function(cs) {

  unique(ci_all$lambda[ci_all$case_study == cs &
                         ci_all$lambda_rule == "lambda_1se"])

})

write.csv(ci_all, "revision/results/E5_ci_long.csv", row.names = FALSE)
write.csv(counts, "revision/results/E5_counts.csv", row.names = FALSE)
write.csv(comparison, "revision/results/E5_comparison.csv",
          row.names = FALSE)
write.csv(cl_info, "revision/results/E5_cluster_info.csv", row.names = FALSE)
write.csv(bind_rows(boot_draws), "revision/results/E5_bootstrap_draws.csv",
          row.names = FALSE)
write.csv(boot_info, "revision/results/E5_bootstrap_info.csv",
          row.names = FALSE)
write.csv(retention, "revision/results/E5_feature_retention.csv",
          row.names = FALSE)
write.csv(pair_flips, "revision/results/E5_corr_pairs.csv",
          row.names = FALSE)
write.csv(quad_check, "revision/results/E5_quadratic_check.csv",
          row.names = FALSE)

print(as.data.frame(cl_info))
print(as.data.frame(counts), digits = 3)
print(as.data.frame(lambda_boot), digits = 3)
print(as.data.frame(quad_check), digits = 4)
print(as.data.frame(select(filter(comparison, headline), case_study, term,
                           estimate, sig_model, sig_cluster_composer,
                           sig_cluster_character_t, sig_boot_reselect,
                           boot_sign_stab, lambda_signs_stable,
                           lambda_sig_composer, share_kept)), digits = 3)
print(as.data.frame(filter(retention, share_kept > 0, share_kept < 1)),
      digits = 3)
print(as.data.frame(select(filter(pair_flips, flips), case_study, a, b,
                           r_full, share_above, share_both, share_a_only,
                           share_b_only)),
      digits = 3)
print(as.data.frame(timing), digits = 3)

}


## Summary
{

short <- function(x) sub(pattern = "^PartSop_", replacement = "", x = x)
cs_names <- names(cs_def)
get_count <- function(m, lr, cs, col) {

  counts[[col]][counts$method == m & counts$lambda_rule == lr &
                  counts$case_study == cs]

}
cell <- function(m, lr, cs, se = TRUE) {

  ratio <- get_count(m = m, lr = lr, cs = cs, col = "se_ratio_median")
  paste0(get_count(m = m, lr = lr, cs = cs, col = "n_sig"), " (",
         get_count(m = m, lr = lr, cs = cs, col = "headline_kept"), "/",
         get_count(m = m, lr = lr, cs = cs, col = "n_headline"), ")",
         if (se && !is.na(ratio)) sprintf("; SE x%.2f", ratio) else "")

}
cl_G <- function(k) {

  paste(cl_info$G[cl_info$clustering == k], collapse = "/")

}

# Character clusterings: singular meat (fewer clusters than coefficients)?
char_info <- cl_info[cl_info$clustering == "character", ]
char_why <- if (all(char_info$singular)) "singular meat" else "few clusters"

# Table 1: methods at lambda.1se
t1 <- c(model = "Model-based (paper)",
        cluster_aria = "Sandwich, aria (misspecification-robust)",
        cluster_composer = "Cluster: composer",
        cluster_production = "Cluster: production",
        cluster_singer = "Cluster: singer",
        cluster_composer_singer = "Two-way: composer + singer",
        cluster_character = paste0("Cluster: character, z (", char_why,
                                   ")"),
        cluster_character_t = paste0("Cluster: character, t(G - 1) (",
                                     char_why, ")"),
        boot_fixed = "Composer bootstrap, lambda fixed (normal)",
        boot_pct_bonf = paste("Composer bootstrap, lambda re-selected",
                              "(Bonferroni percentile = range)"))
tab1 <- data.frame(Method = unname(t1))
for (cs in cs_names) {

  tab1[[paste0("CS", cs)]] <- sapply(names(t1), function(m) {

    cell(m = m, lr = if (m == "boot_pct_bonf") "reselected" else "lambda_1se",
         cs = cs)

  })

}

# Table 2: lambda grid
t2 <- expand.grid(cov = c("model", "cluster_composer"),
                  lr = c("lambda_min", "half_1se", "lambda_1se",
                         "double_1se"), stringsAsFactors = FALSE)
tab2 <- data.frame(lambda = t2$lr,
                   Covariance = ifelse(t2$cov == "model", "Model-based",
                                       "Composer"))
for (cs in cs_names) {

  lam_cs <- sapply(t2$lr, function(lr) {

    unique(ci_all$lambda[ci_all$case_study == cs &
                           ci_all$lambda_rule == lr])

  })
  tab2[[paste0("CS", cs)]] <- paste0(sapply(seq_len(nrow(t2)), function(i) {

    cell(m = t2$cov[i], lr = t2$lr[i], cs = cs, se = FALSE)

  }), " [", signif(lam_cs / 2, 2), "]")

}

# Table 3: headline slopes of Case studies 1 and 3
flag <- function(x) ifelse(is.na(x), "NA", ifelse(x, "x", "."))
tab3 <- transmute(filter(comparison, headline, case_study %in% c("1", "3")),
                  CS = case_study, Feature = short(term),
                  Est. = sprintf("%.3f", estimate),
                  Model = flag(sig_model), Aria = flag(sig_cluster_aria),
                  Composer = flag(sig_cluster_composer),
                  Production = flag(sig_cluster_production),
                  Singer = flag(sig_cluster_singer),
                  `2-way` = flag(sig_cluster_composer_singer),
                  `Char. t` = flag(sig_cluster_character_t),
                  `Boot fixed` = flag(sig_boot_fixed),
                  `Sign stab.` = sprintf("%.3f", boot_sign_stab),
                  `Composer over lambda grid` = lambda_sig_composer,
                  `Kept by filter` = sprintf("%.2f", share_kept))

# Numbers quoted in the conclusions
hl <- filter(comparison, headline)
n_hl <- function(cs) length(headlines[[cs]])
ratio_hl <- function(cs, term, m) {

  d <- hl[hl$case_study == cs & hl$term == term, ]
  sprintf("x%.2f", d[[paste0("se_", m)]] / d$se_model)

}
lost <- function(cs, m) {

  d <- hl[hl$case_study == cs & !hl[[paste0("sig_", m)]], ]
  if (nrow(d) == 0) return("none")
  paste0(short(d$term), sprintf(" with |z| = %.3f",
                                abs(d$estimate / d[[paste0("se_", m)]])),
         collapse = ", ")

}
p_cs <- sapply(cs_names, function(cs) {

  sum(retention$kept_full[retention$case_study == cs])

})
kept_hl <- function(cs, m) {

  x <- short(hl$term[hl$case_study == cs & hl[[paste0("sig_", m)]]])
  if (length(x) == 0) "none" else paste(x, collapse = ", ")

}
robust_hl <- function(cs) {

  x <- short(hl$term[hl$case_study == cs & hl$robust])
  if (length(x) == 0) "none" else paste(x, collapse = ", ")

}
share <- function(cs, f) {

  sprintf("%.0f%%", 100 * retention$share_kept[retention$case_study == cs &
                                                  retention$feature == f])

}
z_bonf_cs <- function(cs) {

  qnorm(1 - (1 - level) /
          (2 * sum(retention$kept_full[retention$case_study == cs])))

}
lb <- lambda_boot[lambda_boot$case_study == "1", ]
lb3 <- lambda_boot[lambda_boot$case_study == "3", ]
bs_ratio <- with(comparison[comparison$case_study %in% c("1", "3"), ],
                 se_boot_fixed / se_cluster_composer)
q_hl <- filter(quad_check, design == "quad_headline")
q_all <- filter(quad_check, design == "quad_all")
lam_hl <- function(cs) {

  x <- short(hl$term[hl$case_study == cs & hl$lambda_sig_composer == "4/4"])
  if (length(x) == 0) "none" else paste(x, collapse = ", ")

}

ratio_cnt <- function(m, cs) {

  sprintf("x%.2f", get_count(m = m, lr = "lambda_1se", cs = cs,
                             col = "se_ratio_median"))

}
kept_cnt <- function(m, cs) {

  get_count(m = m, lr = "lambda_1se", cs = cs, col = "headline_kept")

}

# Headline slope whose SE grows most under method m, relative to the
# model-based SE
top_hl <- function(cs, m) {

  d <- hl[hl$case_study == cs, ]
  d$term[which.max(d[[paste0("se_", m)]] / d$se_model)]

}
top1 <- top_hl(cs = "1", m = "cluster_composer")
top3 <- top_hl(cs = "3", m = "cluster_composer")

# Largest CS1 headline slope in absolute value
big1 <- with(hl[hl$case_study == "1", ], term[which.max(abs(estimate))])

# Headline features of d kept by the re-run filter in fewer than 90% of the
# replicates, each with its most correlated raw partner (|r| >= corr_band)
low_kept <- function(cs, d = hl) {

  f <- d$term[d$case_study == cs & d$share_kept < 0.9]
  if (length(f) == 0) return("none")
  pf <- pair_flips[pair_flips$case_study == cs, ]
  paste(sapply(f, function(x) {

    px <- pf[pf$a == x | pf$b == x, ]
    if (nrow(px) == 0) return(paste0(short(x), " ", share(cs = cs, f = x)))
    k <- which.max(abs(px$r_full))
    y <- if (px$a[k] == x) px$b[k] else px$a[k]
    paste0(short(x), " ", share(cs = cs, f = x), " (", short(y),
           sprintf(", r = %.2f, ", px$r_full[k]), share(cs = cs, f = y), ")")

  }), collapse = "; ")

}

bullets <-
  c(paste0("**Composer clustering and the composer bootstrap.** Clustering ",
           "by composer (", cl_G("composer"), " clusters in CS1/CS2/CS3, ",
           "anonymous arias as singletons) scales the median slope SE by ",
           ratio_cnt("cluster_composer", "1"), " (CS1) and ",
           ratio_cnt("cluster_composer", "3"), " (CS3); the headline slope ",
           "whose SE it inflates most is ", short(top1), " (",
           ratio_hl("1", top1, "cluster_composer"), ") in CS1 and ",
           short(top3), " (", ratio_hl("3", top3, "cluster_composer"),
           ") in CS3. CS1 keeps ", kept_cnt("cluster_composer", "1"),
           " of its ", n_hl("1"), " Bonferroni-significant slopes (lost: ",
           lost("1", "cluster_composer"),
           sprintf(", critical %.3f", z_bonf_cs("1")), "); CS3 keeps ",
           kept_cnt("cluster_composer", "3"), " of ", n_hl("3"), " (",
           kept_hl("3", "cluster_composer"), "). The median SE ratio to the ",
           "model-based SE is ", ratio_cnt("boot_fixed", "1"), " for the ",
           "fixed-lambda composer bootstrap vs. ",
           ratio_cnt("cluster_composer", "1"), " for the composer sandwich ",
           "in CS1, and ", ratio_cnt("boot_fixed", "3"), " vs. ",
           ratio_cnt("cluster_composer", "3"), " in CS3; slope by slope, the ",
           "bootstrap SE is ",
           sprintf("%.2f--%.2f", min(bs_ratio), max(bs_ratio)),
           " times the sandwich SE in CS1 and CS3 (", short(top1),
           " in CS1: bootstrap ", ratio_hl("1", top1, "boot_fixed"),
           ", sandwich ", ratio_hl("1", top1, "cluster_composer"), ")."),
    paste0("**Singer and character dependence.** Singers are crossed with ",
           "composers. Clustering by singer (", cl_G("singer"),
           " clusters, unknown singers as singletons) scales the median SE ",
           "by ", ratio_cnt("cluster_singer", "1"), " (CS1) and ",
           ratio_cnt("cluster_singer", "3"), " (CS3), and the two-way ",
           "composer + singer covariance (Cameron, Gelbach, and Miller, 2011) ",
           "keeps ", kept_cnt("cluster_composer_singer", "1"), "/", n_hl("1"),
           " (CS1) and ", kept_cnt("cluster_composer_singer", "3"), "/",
           n_hl("3"), " (CS3) headline slopes. In CS3, where Sex is a singer ",
           "attribute, singer clustering drops ", lost("3", "cluster_singer"),
           ". Production clustering, nested in composer, keeps ",
           kept_cnt("cluster_production", "1"), "/", n_hl("1"), " (CS1) and ",
           kept_cnt("cluster_production", "3"), "/", n_hl("3"), " (CS3). ",
           "Character clustering is not usable: ",
           paste(char_info$G, collapse = "/"), " characters vs. ",
           paste(char_info$coefs, collapse = "/"), " coefficients give ",
           "cluster-summed scores of rank ",
           paste(char_info$rank_meat, collapse = "/"), ", ",
           if (all(char_info$singular)) {

             "a singular covariance"

           } else {

             "too few clusters for a reliable covariance"

           },
           " (CS1 keeps ", kept_cnt("cluster_character", "1"), "/", n_hl("1"),
           " with z, ", kept_cnt("cluster_character_t", "1"), "/", n_hl("1"),
           " with t(", char_info$G[1] - 1, ")). Character-level dependence ",
           "belongs to grouped validation (E1) and within-character ",
           "contrasts (E2/E3)."),
    paste0("**lambda sensitivity.** ",
           if (all(hl$lambda_signs_stable[hl$case_study %in% c("1", "3")])) {

             "Every CS1 and CS3 headline slope keeps its sign over "

           } else {

             "Not every CS1 and CS3 headline slope keeps its sign over "

           },
           "lambda_min, lambda_1se / 2, lambda_1se, and 2 lambda_1se; across ",
           "the re-selected composer-bootstrap replicates, the minimum sign ",
           "stability is ",
           sprintf("%.3f", min(hl$boot_sign_stab[hl$case_study == "1"])),
           " (CS1) and ",
           sprintf("%.3f", min(hl$boot_sign_stab[hl$case_study == "3"])),
           " (CS3). Composer-clustered Bonferroni significance over the ",
           "same grid, from lambda_min to 2 lambda_1se, keeps ",
           paste(sapply(c("lambda_min", "half_1se", "lambda_1se", "double_1se"),
                        function(lr) {

                          get_count("cluster_composer", lr, "1",
                                    "headline_kept")

                        }), collapse = "/"),
           " of the ", n_hl("1"), " CS1 headline slopes; each lambda ",
           "defines a different estimand with a different variance. ",
           "Composer-significant at all four: ", lam_hl("1"), " (CS1); ",
           lam_hl("3"), " (CS3). The bootstrap 5--95% range of the selected ",
           "lambda_1se is ",
           sprintf("%.3f--%.3f", lb$q05 / 2, lb$q95 / 2), " (paper scale; ",
           "full data ", sprintf("%.3f", lb$lambda_full / 2), ") in CS1 and ",
           sprintf("%.3f--%.3f", lb3$q05 / 2, lb3$q95 / 2), " (full data ",
           sprintf("%.3f", lb3$lambda_full / 2), ") in CS3. With lambda ",
           "re-selected, the bootstrap SD of the largest CS1 headline slope (",
           short(big1), ") is ", ratio_hl("1", big1, "boot_reselect"),
           " its model-based SE, since its shrinkage tracks lambda."),
    paste0("**Feature filter: claims are about correlated groups, not single ",
           "descriptors.** Re-running the recipe on the composer-bootstrap ",
           "replicates, the headline features kept in fewer than 90% of them ",
           "(share kept; in parentheses, the raw partner with the largest ",
           "|r| >= ", corr_band, " on all arias, r, and its share kept) are: ",
           "CS1 ", low_kept("1"), "; CS3 ", low_kept("3"), ". ",
           sum(retention$case_study == "1" & retention$kept_full &
                 retention$share_kept < 0.9), " of the ", p_cs["1"],
           " CS1 design features are retained in fewer than 90% of the ",
           "replicates. A feature-level statement should name the |r| > 0.8 ",
           "partners it stands for (E5_corr_pairs.csv)."),
    paste0("**Misspecification (minor comment 5).** Adding the squares and ",
           "pairwise products of each case study's headline features (",
           paste(sapply(headlines, function(h) {

             length(h) * (length(h) + 1) / 2

           }), collapse = "/"), " terms for ",
           paste(lengths(headlines), collapse = "/"), " features in ",
           "CS1/CS2/CS3) changes the ", n_folds, "-fold out-of-fold deviance ",
           "by ",
           sprintf("%+.4f to %+.4f", min(-q_hl$dev_gain), max(-q_hl$dev_gain)),
           " (positive is worse) and the AUC by ",
           sprintf("%+.4f to %+.4f", min(q_hl$auc_gain), max(q_hl$auc_gain)),
           " (lower deviance in ", min(q_hl$folds_better), "--",
           max(q_hl$folds_better), " of ", n_folds, " folds); the full ",
           "quadratic expansion changes the AUC by ",
           sprintf("%+.3f to %+.3f", min(q_all$auc_gain), max(q_all$auc_gain)),
           ". ",
           if (max(c(q_hl$dev_gain, q_all$dev_gain)) <= 0) {

             paste0("Neither expansion lowers the out-of-fold deviance: no ",
                    "quadratic signal is missed by the linear summary")

           } else {

             paste0("Some expansion lowers the out-of-fold deviance ",
                    "(E5_quadratic_check.csv): the linear summary may miss ",
                    "curvature")

           },
           "; the random-forest comparison under grouped validation is E1's."),
    paste0("**What survives, and what to report.** Significant under every ",
           "reliable covariance (model, aria, composer, production, singer, ",
           "two-way, fixed-lambda bootstrap) with sign stability 1: CS1 ",
           robust_hl("1"), "; CS3 ", robust_hl("3"), ". Of these, kept by ",
           "the re-run filter in fewer than 90% of the replicates: CS1 ",
           low_kept("1", d = hl[hl$robust %in% TRUE, ]), "; CS3 ",
           low_kept("3", d = hl[hl$robust %in% TRUE, ]), ". Recommendation: ",
           "two-way composer + singer Bonferroni intervals as the headline ",
           "(both crossed sources, enough clusters, and the singer is the ",
           "unit of the CS3 target); composer-only intervals (the expected ",
           "choice, compared with the fixed-lambda bootstrap above), the ",
           "lambda grid, and the filter retention in S3. State the estimand: ",
           "the lambda_1se ridge projection on the retained standardized ",
           "features, a partial association conditional on lambda and on the ",
           "filtered feature set."))

tuning <- paste0("Bonferroni over the p slopes (z = ",
                 paste(sprintf("%.3f", sapply(cs_names, z_bonf_cs)),
                       collapse = "/"), " for CS1/CS2/CS3); ", n_folds,
                 "-fold y-stratified cv.glmnet with lambda_1se, fold seed ",
                 seed_qmd, "; composer cluster bootstrap B = ", B, " (seed ",
                 seed_boot, ", ", round(sum(timing$boot_minutes), 1),
                 " min in all), preprocessing fixed at the full-data prep, ",
                 "lambda re-selected with inner folds that keep the copies of ",
                 "an aria together. Safeguard counts: bootstrap lambda_1se at ",
                 "the null model ", sum(boot_info$null_1se), "/",
                 nrow(boot_info), "; replicates with a zero-sd design column ",
                 sum(boot_info$n_zero_sd > 0), "; recipe/glmnet warnings ",
                 sum(boot_info$n_warn), "; negative two-way variances ",
                 sum(is.na(ci_all$std_error[ci_all$method ==
                                              "cluster_composer_singer"])),
                 "; out-of-fold folds at the null model ",
                 sum(quad_check$null_1se_folds), ". Clusters (CS1/CS2/CS3): ",
                 "composer ", cl_G("composer"), ", production ",
                 cl_G("production"), ", singer ", cl_G("singer"),
                 ", character ", cl_G("character"), ". With B = ", B,
                 ", the Bonferroni percentile interval is the sample range, ",
                 "and a sign flip rate below 1/", B, " cannot be resolved; a ",
                 "Bonferroni-level percentile check needs B > ",
                 ceiling(2 * max(p_cs) / (1 - level)), ".")

estimand <- paste0("The intervals of the paper (main_plosone.tex, Eqs. ",
                   "asympvar, asympbias, cis) target the population ridge ",
                   "projection beta_lambda at the selected lambda: the ",
                   "minimizer of the expected logistic loss plus lambda ",
                   "||beta_{-1}||^2, on the standardized features retained by ",
                   "the recipe. Each slope is a partial association given the ",
                   "other retained features; it is neither the unpenalized ",
                   "logistic coefficient nor a causal effect. Under ",
                   "misspecification beta_lambda is still well defined, but ",
                   "the information meat is replaced by the empirical meat of ",
                   "the per-aria estimating functions (likelihood scores ",
                   "centred at their share of the penalty gradient 2 lambda ",
                   "(0, beta_{-1}), so that they sum to zero at the ridge ",
                   "solution; aria sandwich); under clustered dependence they ",
                   "are summed within clusters. No covariance accounts for ",
                   "the data-driven lambda or feature set; Steps 3--4 measure ",
                   "how much these move.")

md <- c("# E5: inferential target and robustness of the ridge intervals", "",
        paste0("Script: `revision/E5_ridge_inference.R`. Reviewer #2, major ",
               "comment 7 and minor comment 5. Run time ",
               round(as.numeric(difftime(Sys.time(), t_start, units = "mins")),
                     1), " min."), "",
        "## Estimand", "", estimand, "",
        "## Tuning and safeguards", "", tuning, "",
        "## Table 1. Bonferroni-significant slopes at lambda_1se", "",
        paste0("Cell: number of significant slopes (headline slopes of the ",
               "paper kept / headline count; median SE ratio to the ",
               "model-based SE). case_studies.qmd checks its CS1 ",
               "model-based and composer-clustered intervals against ",
               "E5_ci_long.csv."), "",
        knitr::kable(tab1, format = "pipe", row.names = FALSE), "",
        "## Table 2. lambda sensitivity", "",
        paste0("Cell: significant slopes (headline kept / headline) ",
               "[lambda, paper scale]."),
        "", knitr::kable(tab2, format = "pipe", row.names = FALSE), "",
        "## Table 3. Headline slopes of CS1 and CS3", "",
        paste0("x = Bonferroni-significant at lambda_1se; sign stability over ",
               "the ", B, " re-selected composer-bootstrap replicates; ",
               "composer-significant count over the four lambdas; share of ",
               "replicates whose re-run filter keeps the feature."), "",
        knitr::kable(tab3, format = "pipe", row.names = FALSE), "",
        "## Conclusions", "", paste("-", bullets), "")
writeLines(md, "revision/results/E5_summary.md")
message("E5 done in ",
        round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 1),
        " min; summary in revision/results/E5_summary.md")

}
