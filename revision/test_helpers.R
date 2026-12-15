
# Unit tests of revision/helpers.R. Run from the repository root:
#   Rscript -e 'testthat::test_file("revision/test_helpers.R")'

# testthat::test_file() runs from revision/, Rscript from the repository root
library(testthat)
source(switch(file.exists("helpers.R") + 1, "revision/helpers.R", "helpers.R"))

# Simulated logistic data: unit-sd design, 20 clusters of 20 arias
set.seed(42)
n <- 400
p <- 5
X <- scale(matrix(rnorm(n * p), nrow = n, ncol = p))
colnames(X) <- paste0("x", seq_len(p))
y <- rbinom(n = n, size = 1, prob = 1 / (1 + exp(-(0.3 + X %*% (1:p) / 5))))
cl <- rep(seq_len(20), each = 20)

# Unpenalized fit, the lambda = 0 limit of the ridge
fit_glm <- glm(y ~ X, family = binomial())
b_glm <- unname(coef(fit_glm))

# Ridge fit with glmnet's penalty exactly on the scale of X
# (standardize = FALSE), at the theory-scale lambda = n * lambda_glmnet / 2
lambda_glmnet <- 0.05
fit_ridge <- glmnet(x = X, y = y, family = "binomial", alpha = 0,
                    lambda = lambda_glmnet, standardize = FALSE,
                    control = list(thresh = 1e-14))
b_ridge <- as.numeric(coef(fit_ridge))
lambda <- n * lambda_glmnet / 2

# Per-aria estimating functions of the penalized problem, written out from
# the penalized score: x_i (y_i - p_i) - I_lambda beta / n
psi <- function(X, y, beta, lambda) {

  X1 <- cbind(1, X)
  p_hat <- 1 / (1 + exp(-drop(X1 %*% beta)))
  pen_grad <- c(0, 2 * lambda * beta[-1]) / nrow(X)
  t(sapply(seq_len(nrow(X)), function(i) X1[i, ] * (y[i] - p_hat[i]) -
             pen_grad))

}

## logistic_ridge_ci()

test_that("Model-based SEs at lambda = 0 equal those of glm()", {

  ci <- logistic_ridge_ci(X = X, beta_hat = b_glm, lambda = 0)
  expect_equal(unname(ci$std_error), unname(sqrt(diag(vcov(fit_glm)))),
               tolerance = 1e-6)

})

test_that("Cluster-robust SEs at lambda = 0 equal sandwich::vcovCL()", {

  ci <- suppressMessages(logistic_ridge_ci(X = X, beta_hat = b_glm,
                                           lambda = 0, y = y, cluster = cl))
  V_cl <- sandwich::vcovCL(fit_glm, cluster = cl, type = "HC0",
                           cadjust = TRUE)
  expect_equal(unname(ci$std_error), unname(sqrt(diag(V_cl))),
               tolerance = 1e-6)

})

test_that("Penalized estimating functions sum to zero at the glmnet fit", {

  expect_equal(unname(colSums(psi(X = X, y = y, beta = b_ridge,
                                  lambda = lambda))),
               rep(0, p + 1), tolerance = 1e-6)

})

test_that("Cluster-robust SEs at lambda > 0 use the centred scores", {

  # Reference sandwich, cluster by cluster from psi(), which the previous
  # test ties to the glmnet solution; uncentred scores inflate the meat
  S <- rowsum(psi(X = X, y = y, beta = b_ridge, lambda = lambda), group = cl)
  G <- nrow(S)
  X1 <- cbind(1, X)
  p_hat <- 1 / (1 + exp(-drop(X1 %*% b_ridge)))
  bread <- solve(crossprod(X1 * sqrt(p_hat * (1 - p_hat))) +
                   diag(c(0, rep(2 * lambda, p))))
  V_ref <- bread %*% (crossprod(S) * G / (G - 1)) %*% bread
  ci <- suppressMessages(logistic_ridge_ci(X = X, beta_hat = b_ridge,
                                           lambda = lambda, y = y,
                                           cluster = cl))
  expect_equal(unname(ci$std_error), unname(sqrt(diag(V_ref))),
               tolerance = 1e-6)

})

test_that("Unit-sd design with standardize = TRUE leaves -lambda_glmnet beta", {

  # glmnet standardizes by the 1 / n sd, so its slope penalty on unit-sd
  # columns is (n - 1) / n times the theory-scale one: the centred scores
  # sum to -lambda_glmnet * beta, which is O(1 / n) of the penalty gradient
  fit_std <- glmnet(x = X, y = y, family = "binomial", alpha = 0,
                    lambda = lambda_glmnet, control = list(thresh = 1e-14))
  b_std <- as.numeric(coef(fit_std))
  expect_equal(unname(colSums(psi(X = X, y = y, beta = b_std,
                                  lambda = lambda)))[-1],
               -lambda_glmnet * b_std[-1], tolerance = 1e-5)

})

test_that("Bonferroni intervals use z_{1 - alpha / (2m)} on the slopes", {

  ci <- logistic_ridge_ci(X = X, beta_hat = b_ridge, lambda = lambda, m = p)
  z <- (ci$ci_up - ci$estimate) / ci$std_error
  expect_equal(unname(z), qnorm(1 - c(0.05, rep(0.05 / p, p)) / 2))
  expect_equal(ci$p_value_adj[-1], pmin(1, p * ci$p_value[-1]))

})

## auc_binary()

test_that("auc_binary() equals the Mann-Whitney AUC", {

  set.seed(42)
  y_f <- factor(sample(c("F", "M"), size = 200, replace = TRUE))
  p_hat <- runif(200) + 0.3 * (y_f == "M")
  r <- rank(p_hat)
  n1 <- sum(y_f == "M")
  n0 <- sum(y_f == "F")
  auc_mw <- (sum(r[y_f == "M"]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  expect_equal(auc_binary(y = y_f, p_hat = p_hat), auc_mw)

})

## group_folds()

test_that("group_folds() never splits a group across folds", {

  set.seed(42)
  g <- sample(paste0("g", 1:60), size = 500, replace = TRUE)
  s <- ifelse(as.integer(sub("g", "", g)) %% 3 == 0, "M", "F")
  for (strata in list(NULL, s)) {

    fold <- group_folds(g = g, k = 10, strata = strata, seed = 1)
    expect_true(check_folds(fold = fold, g = g))
    expect_equal(sort(unique(fold)), 1:10)

  }

})

test_that("Stratified group_folds() puts every class in every fold", {

  set.seed(42)
  g <- sample(paste0("g", 1:60), size = 500, replace = TRUE)
  s <- ifelse(as.integer(sub("g", "", g)) %% 3 == 0, "M", "F")
  fold <- group_folds(g = g, k = 10, strata = s, seed = 1)
  expect_true(all(table(fold, s) > 0))

})

test_that("group_folds() is leave-one-group-out with k groups or fewer", {

  g <- rep(c("a", "b", "c"), times = c(5, 3, 2))
  fold <- group_folds(g = g, k = 10)
  expect_equal(fold, match(g, unique(g)))

})
