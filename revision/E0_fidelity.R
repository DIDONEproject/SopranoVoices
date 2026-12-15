
# E0_fidelity.R: refit the Case study 1 ridge of case_studies.qmd through
# revision/helpers.R (same random 70/30 split, recipe, and y-stratified
# 10-fold cv.glmnet) and write its held-out accuracy to
# revision/results/E0_fidelity.csv, against which the qmd asserts its own
# random-split accuracy; check that the grouped fold builder keeps groups
# intact.
#
# Run from the repository root: Rscript revision/E0_fidelity.R
# Output: revision/results/E0_fidelity.csv

source("revision/helpers.R")

## Case study 1 through the helpers
{

df_all <- load_corpus()
df <- select(mutate(df_all, y = Gender),
             all_of(select_sop_features(df_all)), y)

# 73 study features plus y
stopifnot(ncol(df) == 74)

# Same split as the qmd: the stratified split depends on y and nrow only
set.seed(123)
split_obj <- initial_split(df, prop = 0.70, strata = y)
train <- training(split_obj)
test <- testing(split_obj)
stopifnot(nrow(train) == 1329, nrow(test) == 570)

# Same recipe, same stratified folds, same ridge
prep_train <- prep(preprocess_recipe(data = train))
X_train <- as.matrix(select(bake(prep_train, new_data = NULL), -y))
X_test <- as.matrix(select(bake(prep_train, new_data = test), -y))
set.seed(42)
foldid <- caret::createFolds(train$y, k = 10, list = FALSE)
cv0 <- cv.glmnet(x = X_train, y = train$y, family = "binomial", alpha = 0,
                 foldid = foldid)
y_hat <- predict(cv0, newx = X_test, s = "lambda.1se", type = "class")
fidelity <- tibble(acc = mean(test$y == y_hat),
                   n_correct = sum(test$y == y_hat), n_train = nrow(train),
                   n_test = nrow(test), n_predictors = ncol(X_train))
dir.create("revision/results", showWarnings = FALSE)
write.csv(fidelity, "revision/results/E0_fidelity.csv", row.names = FALSE)
message("Case study 1 ridge held-out accuracy: ", round(fidelity$acc, 4),
        " (", fidelity$n_correct, "/", fidelity$n_test, "); predictors: ",
        fidelity$n_predictors)

}

## Grouped folds keep groups intact
{

fold_ch <- group_folds(df_all$Character, k = 10, strata = df_all$Gender,
                       seed = 1)
check_folds(fold_ch, df_all$Character)
stopifnot(all(table(fold_ch, df_all$Gender) > 0))
fold_dr <- group_folds(df_all$AriaOpera, k = 10)
check_folds(fold_dr, df_all$AriaOpera)
stopifnot(length(unique(fold_dr)) == nlevels(df_all$AriaOpera))
fold_co <- group_folds(df_all$composer_id, k = 10, seed = 2)
check_folds(fold_co, df_all$composer_id)
message("group_folds: character folds have both genders; ",
        "drama folds are leave-one-drama-out (",
        length(unique(fold_dr)), " folds)")

}

## cv_oof smoke test on random stratified folds
{

set.seed(7)
fold_r <- caret::createFolds(df$y, k = 10, list = FALSE)
cv_r <- cv_oof(df, fold = fold_r, alpha = 0, mc_cores = 4)
m_r <- oof_metrics(cv_r$oof)
print(m_r$summary)
stopifnot(nrow(cv_r$oof) == nrow(df), all(m_r$summary$acc > 0.55))
message("E0_fidelity: all checks passed")

}
