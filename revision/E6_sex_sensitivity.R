
# E6_sex_sensitivity.R: sensitivity of the singer-sex analyses to the coding
# of singer sex (Reviewer #2, major comment 5 and minor comment 1).
#
# Scenarios on the arias with a known singer:
#   S0: Sex as coded in sopranovoices_2026_11_14.csv (load_corpus());
#   S2: S0 without the singers who sing a single aria in the corpus (least
#       documented, hardest to validate).
# The former S1 (Marianna Lombardi recoded to Female) is void: the corrected
# metadata code every singer's Sex consistently, and credit Lombardi's former
# masculine-role arias to Giovanni Manzoli. S2 keeps its label.
# Under each scenario:
#   (i)   singer sex classified within masculine roles and within feminine
#         roles (Reviewer #4's subsets);
#   (ii)  singer sex classified on all known-singer arias (Case study 3 type);
#   (iii) the E3 additive contrasts lm(z ~ Gender + Sex) for nine key
#         features, singer-clustered SEs.
#
# Tuning choices, stated loudly:
#   - Ridge (alpha = 0) on the study features of select_sop_features(),
#     preprocess_recipe() prepped in each training fold (cv_oof() in
#     helpers.R).
#   - Outer folds: 10, grouped by singer, assigned within the singer-level
#     majority sex so that every fold holds both sexes; inner cv.glmnet folds:
#     10, grouped by singer, not stratified.
#   - 3 repeats of the fold assignment, seeds 1-3 (outer folds and cv_oof()
#     base seed alike).
#   - Metrics: fold-averaged AUC and balanced accuracy at lambda.min and
#     lambda.1se; folds where the selected lambda is the null model (top of
#     the path) are counted; at the null model the AUC is 0.5 by construction.
#   - Contrasts: raw features standardized with scale() within each scenario's
#     sample; sandwich::vcovCL(type = "HC1") by singer, t with G - 1 df.
#
# Run from the repository root: Rscript revision/E6_sex_sensitivity.R

source("revision/helpers.R")
stopifnot(requireNamespace("sandwich", quietly = TRUE))
t0 <- Sys.time()
dir.create("revision/results", showWarnings = FALSE)
mc_cores <- 2
seeds <- 1:3

## Data checks
{

df_all <- load_corpus()
feats <- select_sop_features(df_all)
known0 <- filter(df_all, !is.na(Sex))
stopifnot(nrow(known0) == 1615)

# No singer's coded Sex varies across their arias
stopifnot(all(tapply(known0$Sex, known0$singer_id, n_distinct) == 1))

# Marianna Lombardi, the one inconsistent singer of the superseded
# extraction: her arias in the corrected metadata
lombardi <- known0$Singer %in% "Marianna Lombardi"

# Singers with a single aria in the corpus
single <- pull(filter(count(known0, singer_id), n == 1), singer_id)
single_tab <- arrange(select(filter(known0, singer_id %in% single), Singer,
                             Sex, Character, Gender, AriaOpera, Composer, Year,
                             City),
                      Sex, Singer)
write.csv(single_tab, "revision/results/E6_single_aria_singers.csv",
          row.names = FALSE)
message("E6: ", length(single), " single-aria singers (",
        paste(names(table(single_tab$Sex)), table(single_tab$Sex),
              sep = " = ", collapse = ", "), "); their cells: ",
        paste(apply(table(single_tab$Gender, single_tab$Sex), 1, paste,
                    collapse = "/"), collapse = " | "),
        " (Feminine F/M | Masculine F/M)")
stopifnot(length(single) == 56)

}

## Scenarios
{

known2 <- filter(known0, !singer_id %in% single)
scen <- list(S0 = known0, S2 = known2)

# Arias and distinct singers per Gender x Sex cell (a singer who sang both
# genders counts in both cells)
cells <- bind_rows(lapply(names(scen), function(s) {

  mutate(summarise(group_by(scen[[s]], Gender, Sex), n_arias = n(),
                   n_singers = n_distinct(singer_id), .groups = "drop"),
         scenario = s, .before = 1)

}))
write.csv(cells, "revision/results/E6_cells.csv", row.names = FALSE)
print(as.data.frame(cells))

# Hook for the historians' validation. When sopranovoices.csv gains a
# SexSource column ("documented", "name-only", "ambiguous"), restrict to
# documented singers as one more scenario, e.g.:
#
#   scen$S3 <- filter(known0, SexSource == "documented")
#   scen$S4 <- filter(known0, SexSource != "ambiguous")
#
# and report the number of singers and arias per SexSource level and cell.
# The column does not exist yet: nothing here invents it.
stopifnot(!"SexSource" %in% colnames(df_all))

}

## Classification of singer sex, singer-grouped folds
{

# One cross-validation run: singer sex on the arias of d
run_cv <- function(d, seed) {

  dd <- select(mutate(d, y = Sex), all_of(feats), y)

  # Singer-level majority sex as fold strata (Sex is constant within singer,
  # checked above, so this is the singer's sex)
  strata <- ave(as.numeric(d$Sex == "Male"), d$singer_id) > 0.5
  fold <- group_folds(d$singer_id, k = 10, strata = strata, seed = seed)
  check_folds(fold, d$singer_id)
  cv <- cv_oof(dd, fold = fold, alpha = 0, inner_group = d$singer_id,
               seed = seed, mc_cores = mc_cores)

  # lambda.min is the null model only when it equals a null lambda.1se
  null_min <- cv$folds$null_1se &
    cv$folds$lambda_min == cv$folds$lambda_1se

  # Result
  return(mutate(oof_metrics(cv$oof)$summary, n = nrow(dd),
                n_female = sum(dd$y == "Female"),
                n_male = sum(dd$y == "Male"),
                n_singers = n_distinct(d$singer_id),
                n_null = ifelse(rule == "p_1se", sum(cv$folds$null_1se),
                                sum(null_min)),
                n_one_class = sum(cv$folds$one_class_test)))

}

targets <- list(sex_in_masc = function(d) filter(d, Gender == "Masculine"),
                sex_in_fem = function(d) filter(d, Gender == "Feminine"),
                sex_all = function(d) d)
grid <- expand.grid(scenario = names(scen), target = names(targets),
                    seed = seeds, stringsAsFactors = FALSE)
cv_res <- bind_rows(lapply(seq_len(nrow(grid)), function(i) {

  g <- grid[i, ]
  message("E6: ", g$scenario, " / ", g$target, " / seed ", g$seed)
  mutate(run_cv(d = targets[[g$target]](scen[[g$scenario]]), seed = g$seed),
         scenario = g$scenario, target = g$target, seed = g$seed,
         .before = 1)

}))
write.csv(cv_res, "revision/results/E6_cv_metrics.csv", row.names = FALSE)

# Average over the repeats; the null-model counts are summed over the
# 3 x 10 folds
cv_sum <- arrange(summarise(group_by(cv_res, scenario, target, rule),
                            n = first(n), n_female = first(n_female),
                            n_male = first(n_male),
                            n_singers = first(n_singers),
                            auc_mean = mean(auc), auc_min = min(auc),
                            auc_max = max(auc),
                            bal_acc_mean = mean(bal_acc),
                            acc_mean = mean(acc), acc_mc = mean(acc_mc),
                            null_folds = sum(n_null),
                            one_class_folds = sum(n_one_class),
                            .groups = "drop"),
                  match(target, names(targets)), scenario, rule)
write.csv(cv_sum, "revision/results/E6_cv_summary.csv", row.names = FALSE)
print(as.data.frame(cv_sum), digits = 3)

}

## E3 additive contrasts for the key features
{

# E3's fixed key features, the ones the paper discusses
key <- c("HighestNoteIndex", "Ambitus", "LargestSemitonesAsc",
         "DescendingIntervallicStd", "IntervalsMinorAll_Per",
         "IntervalsDiminishedDesc_Per", "IntervalsMajorAsc_Per",
         "AverageDuration", "VoicePresence")
con <- bind_rows(lapply(names(scen), function(s) {

  d <- scen[[s]]
  Z <- scale(as.matrix(d[paste0("PartSop_", key)]))
  bind_rows(lapply(key, function(f) {

    d$z <- Z[, paste0("PartSop_", f)]
    d <- d[!is.na(d$z), ]
    fit <- lm(z ~ Gender + Sex, data = d)
    V <- sandwich::vcovCL(fit, cluster = d$singer_id, type = "HC1")
    n_cl <- n_distinct(d$singer_id)
    b <- c("GenderMasculine", "SexMale")
    tibble(scenario = s, feature = f, term = c("gender_add", "sex_add"),
           estimate = coef(fit)[b], se = sqrt(diag(V)[b]),
           p = 2 * pt(-abs(estimate / se), df = n_cl - 1), n = nrow(d),
           n_singers = n_cl)

  }))

}))
con <- ungroup(mutate(group_by(con, scenario, term),
                      p_holm_9 = p.adjust(p, method = "holm")))
write.csv(con, "revision/results/E6_contrasts.csv", row.names = FALSE)

}

## Report
{

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
cell_n <- function(s, g, x) {

  cells$n_arias[cells$scenario == s & cells$Gender == g & cells$Sex == x]

}
cells_md <- sapply(names(scen), function(s) {

  c(cell_n(s, "Feminine", "Female"), cell_n(s, "Feminine", "Male"),
    cell_n(s, "Masculine", "Female"), cell_n(s, "Masculine", "Male"))

})

# CV table: one row per scenario x target
cv_wide <- tidyr::pivot_wider(select(cv_sum, scenario, target, rule, n,
                                     n_female, n_male, n_singers, auc_mean,
                                     auc_min, auc_max, bal_acc_mean,
                                     null_folds),
                              names_from = rule,
                              values_from = c(auc_mean, auc_min, auc_max,
                                              bal_acc_mean, null_folds))
cv_md <- with(cv_wide,
              sprintf(paste0("| %s | %s | %d (%d F / %d M; %d singers) | ",
                             "%.3f [%.3f, %.3f] | ",
                             "%.3f | %d/30 | %.3f | %.3f | %d/30 |"),
                      target, scenario, n, n_female, n_male, n_singers,
                      auc_mean_p_min, auc_min_p_min, auc_max_p_min,
                      bal_acc_mean_p_min, null_folds_p_min, auc_mean_p_1se,
                      bal_acc_mean_p_1se, null_folds_p_1se))

# Contrast table: Sex (and Gender) estimate per scenario
con_md <- sapply(names(scen), function(s) {

  sapply(key, function(f) {

    r <- con[con$scenario == s & con$feature == f, ]
    sprintf("%+.2f (%s) / %+.2f (%s)", r$estimate[1], fmt_p(r$p[1]),
            r$estimate[2], fmt_p(r$p[2]))

  })

})

# Numbers quoted in the bullets
auc_rng <- function(tg, rule) {

  x <- cv_sum$auc_mean[cv_sum$target == tg & cv_sum$rule == rule]
  sprintf("%.3f-%.3f", min(x), max(x))

}
null_rng <- function(tg, rule) {

  x <- cv_sum$null_folds[cv_sum$target == tg & cv_sum$rule == rule]
  if (min(x) == max(x)) as.character(x[1]) else paste0(min(x), "-", max(x))

}
sex_max <- summarise(group_by(filter(con, term == "sex_add"), scenario),
                     f = feature[which.max(abs(estimate))],
                     m = estimate[which.max(abs(estimate))],
                     p_m = p[which.max(abs(estimate))],
                     n_raw = sum(p < 0.05))
scen_cols <- paste(names(scen), collapse = " | ")
auc_shift <- summarise(group_by(filter(cv_sum, rule == "p_min"), target),
                       d = max(abs(auc_mean - auc_mean[scenario == "S0"])))
gen_rng <- summarise(group_by(filter(con, term == "gender_add"), feature),
                     r = max(estimate) - min(estimate))

md <- c("# E6: sensitivity to the coding of singer sex",
        "",
        paste0("Data checks: no singer's coded Sex varies across arias. The ",
               "source data now record Marianna Lombardi as ",
               paste(unique(known0$Sex[lombardi]), collapse = "/"),
               " in her ", sum(lombardi), " arias (",
               paste(unique(known0$Gender[lombardi]), collapse = "/"),
               " roles). ",
               length(single), " singers sing a single aria (",
               sum(single_tab$Sex == "Female"), " female, ",
               sum(single_tab$Sex == "Male"), " male; list in ",
               "E6_single_aria_singers.csv). No SexSource column exists ",
               "yet; the script holds a commented hook for it."),
        "",
        paste0("Scenarios: S0 as coded; S2 = S0 without the single-aria ",
               "singers. The former S1 (Lombardi recoded Female) is void ",
               "under the corrected coding."),
        "",
        paste0("| Cell (arias) | ", scen_cols, " |"),
        paste0("|---|", strrep("---|", length(scen))),
        paste0("| ", c("Feminine / Female", "Feminine / Male",
                       "Masculine / Female", "Masculine / Male"), " | ",
               apply(cells_md, 1, paste, collapse = " | "), " |"),
        "",
        paste0("Singer-sex classification: ridge, 10 outer folds grouped by ",
               "singer (stratified by singer-level sex), inner folds grouped ",
               "by singer, 3 repeats (seeds 1-3). AUC averaged over folds, ",
               "then over repeats [range over repeats]; null = folds (of 30) ",
               "whose selected lambda is the null model, which predicts a ",
               "constant (AUC 0.5)."),
        "",
        paste0("| Target | Scen. | n | AUC lambda.min | ",
               "Bal. acc. lambda.min | Null lambda.min | AUC lambda.1se | ",
               "Bal. acc. lambda.1se | Null lambda.1se |"),
        "|---|---|---|---|---|---|---|---|---|",
        cv_md,
        "",
        paste0("Additive contrasts lm(z ~ Gender + Sex), singer-clustered ",
               "SEs: Gender estimate (p) / Sex estimate (p), SD units, ",
               "unadjusted p."),
        "",
        paste0("| Feature | ", scen_cols, " |"),
        paste0("|---|", strrep("---|", length(scen))),
        paste0("| ", key, " | ", apply(con_md, 1, paste, collapse = " | "),
               " |"),
        "",
        "Conclusions:",
        "",
        paste0("* Dropping the ", length(single), " single-aria singers ",
               "removes ", length(single), " arias, ",
               sum(single_tab$Gender == "Masculine" &
                     single_tab$Sex == "Female"), " and ",
               sum(single_tab$Gender == "Feminine" & single_tab$Sex == "Male"),
               " of them cross-cast (masculine-role / female-singer cell ",
               cell_n("S0", "Masculine", "Female"), " -> ",
               cell_n("S2", "Masculine", "Female"), "; feminine-role / ",
               "male-singer cell ", cell_n("S0", "Feminine", "Male"), " -> ",
               cell_n("S2", "Feminine", "Male"), ")."),
        paste0("* Singer sex within masculine roles: fold-averaged AUC ",
               auc_rng("sex_in_masc", "p_min"),
               " at lambda.min across scenarios; ",
               "lambda.1se is the null model in ",
               null_rng("sex_in_masc", "p_1se"),
               " of 30 folds. Within feminine roles: AUC ",
               auc_rng("sex_in_fem", "p_min"), " (lambda.1se null in ",
               null_rng("sex_in_fem", "p_1se"),
               " of 30). All known-singer arias: ",
               "AUC ", auc_rng("sex_all", "p_min"), " (lambda.1se null in ",
               null_rng("sex_all", "p_1se"), " of 30)."),
        paste0("* Contrasts: the largest |Sex| effect among the nine key ",
               "features is ",
               paste0(sprintf("%+.2f", sex_max$m), " SD (", sex_max$f, ", p ",
                      fmt_p(sex_max$p_m), ")", collapse = " / "),
               " under ", paste(sex_max$scenario, collapse = " / "),
               " (features with unadjusted p < 0.05: ",
               paste(sex_max$n_raw, collapse = " / "),
               "). The Gender estimates move by at most ",
               sprintf("%.2f", max(gen_rng$r)), " SD across scenarios."),
        paste0("* Against S0, the lambda.min AUCs move by at most ",
               sprintf("%.3f", max(auc_shift$d)), " (",
               paste(auc_shift$target, sprintf("%.3f", auc_shift$d), sep = " ",
                     collapse = ", "), "); the range over repeats reaches ",
               sprintf("%.3f", max(cv_sum$auc_max - cv_sum$auc_min)), ". ",
               "Balanced accuracy at the 0.5 threshold is 0.5 whenever the ",
               "minority sex is never predicted (mean balanced accuracy ",
               "exactly 0.5 in ", sum(abs(cv_sum$bal_acc_mean - 0.5) < 1e-8),
               " of the ", nrow(cv_sum), " target x scenario x lambda rows), ",
               "so the AUC is the informative metric. The analyses remain ",
               "conditional on the name-based coding until the historians' ",
               "SexSource validation replaces it."))
writeLines(md, "revision/results/E6_summary.md")
cat(md, sep = "\n")
message("E6 done in ", round(difftime(Sys.time(), t0, units = "secs")), " s")

}
