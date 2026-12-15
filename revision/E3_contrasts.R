
# E3_contrasts.R: per-feature contrasts of character gender and singer sex
# (Reviewer #2, major comment 2: "a joint model including both variables, and
# potentially their interaction").
#
# For each feature of the Case study 1 feature set, on the 1,615 arias with a
# known singer:
#   1. lm(z ~ Gender + Sex) and lm(z ~ Gender * Sex), singer-clustered SEs;
#      from the latter, the four simple effects (Gender among female and
#      among male singers, Sex within feminine and within masculine roles)
#      and the interaction; the additive model also with conventional OLS
#      SEs, only to show what clustering changes;
#   2. the Sex effect within aria texts set for both singer sexes (text fixed
#      effects, and text x character fixed effects);
#   3. the Gender effect within singers who sang both genders (singer fixed
#      effects, singer-clustered SEs: with Gender varying within each of the
#      24 singers the clustered SE is well defined, if based on few
#      clusters; HC1 SEs, which ignore the dependence among a singer's
#      arias, kept for comparison as gender_within_singer);
#   4. (revision of 2026-11-12) the Sex effect within the dual-sex text x
#      character cells of feminine roles and of masculine roles separately
#      (the pooled within-cell contrast of 2. averages two opposite effects),
#      and the Sex effect within feminine roles without the Rome productions
#      (women were banned from the Roman stage), from the Gender * Sex model
#      on the known-singer arias outside Rome.
#
# Tuning choices, stated loudly:
#   - Feature set: the 33 columns retained by preprocess_recipe() on all 1,899
#     arias (Case study 1), plus PartSop_AverageDuration, which the 0.8
#     correlation filter removes, and PartSop_VoicePresence (kept anyway).
#   - Raw (unbaked, un-imputed) values, standardized with scale() on the 1,615
#     known-singer arias, so every estimate is in SD units of that sample.
#     Arias with NA in a feature are dropped for that feature only.
#   - Cluster-robust SEs by singer: sandwich::vcovCL(type = "HC1"), i.e.,
#     small-sample factors G / (G - 1) and (n - 1) / (n - k); p-values from a
#     t distribution with G - 1 df (G = number of singers in the fit).
#   - Holm adjustment across features, separately for each contrast.
#
# Run from the repository root: Rscript revision/E3_contrasts.R

source("revision/helpers.R")
stopifnot(requireNamespace("sandwich", quietly = TRUE))
t0 <- Sys.time()
dir.create("revision/results", showWarnings = FALSE)

## Data and feature set
{

df_all <- load_corpus()
df_cs1 <- select(mutate(df_all, y = Gender),
                 all_of(select_sop_features(df_all)), y)
prep_cs1 <- prep(preprocess_recipe(data = df_cs1))
baked_cols <- setdiff(colnames(bake(prep_cs1, new_data = NULL)), "y")
stopifnot(length(baked_cols) == 33)
forced <- setdiff(c("PartSop_AverageDuration", "PartSop_VoicePresence"),
                  baked_cols)
feats <- c(baked_cols, forced)
message("E3: ", length(baked_cols), " baked Case study 1 features + forced: ",
        paste(forced, collapse = ", "), " -> ", length(feats), " features")

# Known-singer arias and their standardized raw features
known <- filter(df_all, !is.na(Sex))
stopifnot(nrow(known) == 1615)
Z <- scale(as.matrix(known[feats]))
n_na <- colSums(is.na(Z))
message("E3: features with NA among the known-singer arias (dropped per ",
        "feature): ", paste(names(n_na)[n_na > 0], n_na[n_na > 0],
                            sep = " = ", collapse = "; "))

# Text x character cells: 14 aria texts were set for more than one character
# (reassigned between settings), so text fixed effects alone do not hold the
# character (nor its gender) fixed
known$text_char <- paste(known$text_id, known$Character, sep = "|")

# Subsets for the within designs
dual_text <- unique(pull(ungroup(filter(group_by(known, text_id),
                                        n_distinct(Sex) == 2)),
                         text_id))
dual_tc <- unique(pull(ungroup(filter(group_by(known, text_char),
                                      n_distinct(Sex) == 2)),
                       text_char))
dual_singer <- unique(pull(ungroup(filter(group_by(known, singer_id),
                                          n_distinct(Gender) == 2)),
                           singer_id))
ind_text <- which(known$text_id %in% dual_text)
ind_tc <- which(known$text_char %in% dual_tc)
ind_singer <- which(known$singer_id %in% dual_singer)

# Within-cell designs by gender (the gender is constant within a text x
# character cell), and the arias outside Rome (unknown cities kept)
ind_tc_fem <- ind_tc[known$Gender[ind_tc] == "Feminine"]
ind_tc_masc <- ind_tc[known$Gender[ind_tc] == "Masculine"]
ind_norome <- which(!(known$City %in% "Rome"))
stopifnot(all(tapply(known$Gender[ind_tc], known$text_char[ind_tc],
                     function(x) length(unique(x))) == 1),
          length(ind_tc_fem) + length(ind_tc_masc) == length(ind_tc))
message("E3: dual-sex text x character cells of feminine roles: ",
        length(unique(known$text_char[ind_tc_fem])), " cells, ",
        length(ind_tc_fem), " arias (", sum(known$Sex[ind_tc_fem] == "Male"),
        " by men); of masculine roles: ",
        length(unique(known$text_char[ind_tc_masc])), " cells, ",
        length(ind_tc_masc), " arias (",
        sum(known$Sex[ind_tc_masc] == "Female"), " by women); outside Rome: ",
        length(ind_norome), " arias")
cross <- (known$Gender == "Masculine") != (known$Sex == "Male")
n_multi_gender_text <- sum(tapply(known$Gender[ind_text],
                                  known$text_id[ind_text],
                                  function(x) length(unique(x))) > 1)
message("E3: dual-sex texts: ", length(dual_text), " texts, ",
        length(ind_text), " arias, ", sum(cross[ind_text]),
        " cross-cast arias (", n_multi_gender_text,
        " of these texts were set for both genders)")
message("E3: dual-sex text x character cells: ", length(dual_tc), " cells, ",
        length(ind_tc), " arias, ", sum(cross[ind_tc]), " cross-cast arias")
message("E3: dual-gender singers: ", length(dual_singer), " singers, ",
        length(ind_singer), " arias")
stopifnot(length(dual_text) == 84, length(ind_text) == 1082,
          sum(cross[ind_text]) == 184, length(dual_singer) == 24,
          length(ind_singer) == 218)

# Within a text x character cell the affect is constant and the rank tier
# nearly so: report how often they vary
n_var_rank <- sum(tapply(known$rank3[ind_tc], known$text_char[ind_tc],
                         function(x) length(unique(x))) > 1)
n_var_passion <- sum(tapply(known$passion[ind_tc], known$text_char[ind_tc],
                            function(x) length(unique(x))) > 1)
message("E3: text x character cells with varying rank3: ", n_var_rank,
        "; with varying passion: ", n_var_passion)

}

## Contrast machinery
{

# Linear combination L'beta of a fitted lm with covariance V. L is a named
# vector over coefficient names; df gives the t reference distribution.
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

# Fit lm(z ~ rhs) on the arias with non-missing z and return the listed
# contrasts. se_type is "cluster" (by singer), "HC1", or "iid" (conventional
# OLS SEs, only to show what clustering changes).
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

# Contrast definitions. In the interaction model the main effects are simple
# effects at the reference cell: Gender among female singers, Sex within
# feminine roles; the other two simple effects add the interaction
gm <- "GenderMasculine"
sm <- "SexMale"
gs <- "GenderMasculine:SexMale"
con_add <- list(gender_add = c(GenderMasculine = 1),
                sex_add = c(SexMale = 1))
con_int <- list(gender_int = setNames(1, gm),
                gender_int_male = setNames(c(1, 1), c(gm, gs)),
                sex_int = setNames(1, sm),
                sex_int_masc = setNames(c(1, 1), c(sm, gs)),
                interaction = setNames(1, gs))

}

## Fits per feature
{

long <- lapply(feats, function(f) {

  d <- known
  d$z <- Z[, f]
  mutate(bind_rows(fit_contrasts(d = d, rhs = "Gender + Sex",
                                 contrasts = con_add),
                   fit_contrasts(d = d, rhs = "Gender + Sex",
                                 contrasts = list(gender_add_iid =
                                                    c(GenderMasculine = 1),
                                                  sex_add_iid = c(SexMale = 1)),
                                 se_type = "iid"),
                   fit_contrasts(d = d, rhs = "Gender * Sex",
                                 contrasts = con_int),
                   fit_contrasts(d = d[ind_text, ],
                                 rhs = "Sex + factor(text_id)",
                                 contrasts = list(sex_within_text =
                                                    c(SexMale = 1))),
                   fit_contrasts(d = d[ind_tc, ],
                                 rhs = "Sex + factor(text_char)",
                                 contrasts = list(sex_within_textchar =
                                                    c(SexMale = 1))),
                   fit_contrasts(d = d[ind_singer, ],
                                 rhs = "Gender + factor(singer_id)",
                                 contrasts = list(gender_within_singer =
                                                    c(GenderMasculine = 1)),
                                 se_type = "HC1"),
                   fit_contrasts(d = d[ind_singer, ],
                                 rhs = "Gender + factor(singer_id)",
                                 contrasts = list(gender_within_singer_cl =
                                                    c(GenderMasculine = 1))),
                   fit_contrasts(d = d[ind_tc_fem, ],
                                 rhs = "Sex + factor(text_char)",
                                 contrasts = list(sex_within_textchar_fem =
                                                    c(SexMale = 1))),
                   fit_contrasts(d = d[ind_tc_masc, ],
                                 rhs = "Sex + factor(text_char)",
                                 contrasts = list(sex_within_textchar_masc =
                                                    c(SexMale = 1))),
                   fit_contrasts(d = d[ind_norome, ], rhs = "Gender * Sex",
                                 contrasts = list(sex_int_norome =
                                                    setNames(1, sm)))),
         feature = sub("^PartSop_", "", f), .before = 1)

})
long <- ungroup(mutate(group_by(bind_rows(long), contrast),
                       p_holm = p.adjust(p, method = "holm"),
                       n_holm_family = n()))
stopifnot(all(long$n_holm_family == length(feats)))

# Wide table: estimate and Holm p per contrast, sorted by |gender_add|
ord <- unique(long$contrast)
wide <- tidyr::pivot_wider(select(long, feature, contrast, estimate, p_holm),
                           names_from = contrast,
                           values_from = c(estimate, p_holm),
                           names_glue = "{contrast}_{.value}")
wide <- select(wide, feature, all_of(c(rbind(paste0(ord, "_estimate"),
                                             paste0(ord, "_p_holm")))))
wide <- arrange(left_join(wide,
                          select(filter(long, contrast == "gender_add"),
                                 feature, n_known = n),
                          by = "feature"),
                desc(abs(gender_add_estimate)))
write.csv(long, "revision/results/E3_feature_contrasts_long.csv",
          row.names = FALSE)
write.csv(wide, "revision/results/E3_feature_contrasts.csv", row.names = FALSE)

}

## Report
{

# Key features, fixed: the ones the paper discusses, i.e., the 7
# Bonferroni-significant slopes of the Case study 1 ridge on the previous
# (1,878-aria) extraction, plus AverageDuration and VoicePresence. Not
# re-derived from the current fit, whose significant set E4 reports.
key <- c("HighestNoteIndex", "Ambitus", "LargestSemitonesAsc",
         "DescendingIntervallicStd", "IntervalsMinorAll_Per",
         "IntervalsDiminishedDesc_Per", "IntervalsMajorAsc_Per",
         "AverageDuration", "VoicePresence")
stopifnot(all(key %in% long$feature))

# Significant counts per contrast, Holm and unadjusted
n_sig <- arrange(summarise(group_by(long, contrast),
                           holm_0.05 = sum(p_holm < 0.05),
                           raw_0.05 = sum(p < 0.05),
                           holm_features = paste(feature[p_holm < 0.05],
                                                 collapse = ", "),
                           max_abs_est = max(abs(estimate)), .groups = "drop"),
                 match(contrast, ord))
print(as.data.frame(n_sig))
write.csv(n_sig, "revision/results/E3_significant_counts.csv",
          row.names = FALSE)

# Formatting helpers for the markdown tables
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
get <- function(feat, con, what = "estimate") {

  long[[what]][long$feature == feat & long$contrast == con]

}
cell <- function(feat, con, holm = TRUE) {

  sprintf("%+.2f (%s)", get(feat, con),
          fmt_p(get(feat, con, if (holm) "p_holm" else "p")))

}
cols_md <- c("gender_add", "sex_add", "interaction", "sex_int",
             "sex_int_masc", "sex_within_textchar", "gender_within_singer_cl")
tab <- sapply(cols_md, function(con) sapply(key, cell, con = con))

# Sex within gender: the key features plus every feature with Holm p < 0.05
# in one of these columns
cols_sex <- c("sex_int", "sex_within_textchar_fem", "sex_int_norome",
              "sex_int_masc", "sex_within_textchar_masc")
key_sex <- union(key, long$feature[long$contrast %in% cols_sex &
                                     long$p_holm < 0.05])
tab_sex <- sapply(cols_sex, function(con) sapply(key_sex, cell, con = con))
tab_raw <- sapply(c("gender_add", "sex_add", "sex_within_textchar"),
                  function(con) sapply(key, cell, con = con, holm = FALSE))
print(tab)

# Numbers quoted in the bullets
nf <- length(feats)
sig <- function(con, what = "holm_0.05") n_sig[[what]][n_sig$contrast == con]
g_key <- abs(long$estimate[long$contrast == "gender_add" &
                             long$feature %in% key])
s_all <- long[long$contrast == "sex_add", ]
raw_list <- function(con) {

  r <- long[long$contrast == con & long$p < 0.05, ]
  if (nrow(r) == 0) return("none")
  paste(sprintf("%s %+.2f", r$feature, r$estimate), collapse = ", ")

}
holm_list <- function(con) {

  r <- long[long$contrast == con & long$p_holm < 0.05, ]
  if (nrow(r) == 0) return("none")
  paste(sprintf("%s %+.2f", r$feature, r$estimate), collapse = ", ")

}
ga <- long[long$contrast == "gender_add", ]
gw <- long[long$contrast == "gender_within_singer_cl", ]
gw <- gw[match(ga$feature, gw$feature), ]
same_sign <- sum(sign(ga$estimate) == sign(gw$estimate))
big <- abs(ga$estimate) >= 0.2
same_sign_big <- sum(sign(ga$estimate[big]) == sign(gw$estimate[big]))
top_int <- pull(slice_min(filter(long, contrast == "interaction"), p, n = 1),
                feature)
na_txt <- paste(sub("^PartSop_", "", names(n_na)[n_na > 0]), n_na[n_na > 0],
                sep = ": ", collapse = "; ")
ad_rank <- rank(-abs(ga$estimate))[ga$feature == "AverageDuration"]
ad_holm <- get("AverageDuration", "gender_add", "p_holm") < 0.05
syl <- function(con) {

  sprintf("%+.2f (SE %.3f, p %s, Holm p %s)", get("SyllabicRatio", con),
          get("SyllabicRatio", con, "se"),
          fmt_p(get("SyllabicRatio", con, "p")),
          fmt_p(get("SyllabicRatio", con, "p_holm")))

}

md <- c("# E3: per-feature contrasts of character gender and singer sex",
        "",
        paste0("Known-singer arias (n = ", nrow(known), ", ",
               length(unique(known$singer_id)), " singers); ", nf,
               " features (the ", length(baked_cols), " retained by the Case ",
               "study 1 recipe plus ",
               paste(sub("^PartSop_", "", forced), collapse = ", "),
               ", forced in). Raw values standardized on the ",
               "known-singer arias: estimates in SD units. Singer-clustered ",
               "SEs (sandwich::vcovCL, HC1; t with G - 1 df) throughout; the ",
               "within-singer contrast also with HC1 SEs, which ignore the ",
               "dependence among a singer's arias, in the CSV ",
               "(gender_within_singer). Holm across ",
               "the ", nf, " features, separately per contrast. Arias with NA ",
               "dropped per feature (", na_txt, ")."),
        "",
        paste0("Within designs: dual-sex text x character cells (",
               length(dual_tc), " cells, ", length(ind_tc), " arias, ",
               sum(cross[ind_tc]), " cross-cast; affect varies in ",
               n_var_passion, " cells, rank tier in ", n_var_rank,
               "); dual-sex texts alone (", length(dual_text), " texts, ",
               length(ind_text), " arias, ", sum(cross[ind_text]),
               " cross-cast; ", n_multi_gender_text,
               " of these texts were set for both genders, so text fixed ",
               "effects alone do not hold the character fixed); dual-gender ",
               "singers (", length(dual_singer), " singers, ",
               length(ind_singer), " arias)."),
        "",
        paste0("Key features (fixed: the ones the paper discusses), ",
               "estimate in SD (Holm p):"),
        "",
        paste0("| Feature | Gender (add.) | Sex (add.) | Gender x Sex | ",
               "Sex in fem. roles | Sex in masc. roles | ",
               "Sex within text x char. | Gender within singer |"),
        "|---|---|---|---|---|---|---|---|",
        paste0("| ", key, " | ", apply(tab, 1, paste, collapse = " | "), " |"),
        "",
        paste0("Sex within gender, estimate in SD (Holm p): key features and ",
               "every feature with Holm p < 0.05 in one of these columns. ",
               "Fem. cells: dual-sex text x character cells of feminine ",
               "roles (", length(unique(known$text_char[ind_tc_fem])),
               " cells, ", length(ind_tc_fem), " arias, ",
               sum(known$Sex[ind_tc_fem] == "Male"), " by men); masc. cells: ",
               "of masculine roles (",
               length(unique(known$text_char[ind_tc_masc])), " cells, ",
               length(ind_tc_masc), " arias, ",
               sum(known$Sex[ind_tc_masc] == "Female"), " by women); without ",
               "Rome: Gender x Sex model on the ", length(ind_norome),
               " known-singer arias outside Rome (",
               sum(known$Gender[ind_norome] == "Feminine" &
                     known$Sex[ind_norome] == "Male"),
               " feminine-role arias by men)."),
        "",
        paste0("| Feature | Sex in fem. roles | Sex in fem. cells | ",
               "Sex in fem. roles, without Rome | Sex in masc. roles | ",
               "Sex in masc. cells |"),
        "|---|---|---|---|---|---|",
        paste0("| ", key_sex, " | ", apply(tab_sex, 1, paste, collapse = " | "),
               " |"),
        "",
        "Key features, estimate in SD (unadjusted p):",
        "",
        "| Feature | Gender (add.) | Sex (add.) | Sex within text x char. |",
        "|---|---|---|---|",
        paste0("| ", key, " | ", apply(tab_raw, 1, paste, collapse = " | "),
               " |"),
        "",
        paste0("Features (of ", nf, ") with Holm p < 0.05 / unadjusted ",
               "p < 0.05: ",
               paste0(n_sig$contrast, " ", n_sig$holm_0.05, "/", n_sig$raw_0.05,
                      collapse = "; "), "."),
        "",
        "Conclusions:",
        "",
        paste0("* Character gender: the additive Gender effect has unadjusted ",
               "p < 0.05 for ", sig("gender_add", "raw_0.05"), " of ", nf,
               " features (key features: |estimate| ",
               sprintf("%.2f", min(g_key)), "-", sprintf("%.2f", max(g_key)),
               " SD; maximum over all features ",
               sprintf("%.2f", max(abs(ga$estimate))), " SD); with ",
               "singer-clustered SEs ", sig("gender_add"),
               " survive Holm (", holm_list("gender_add"),
               "), with conventional OLS SEs ", sig("gender_add_iid"),
               ". Conventional SEs ignore the dependence among a singer's ",
               "arias (AverageDuration Sex p = ",
               fmt_p(get("AverageDuration", "sex_add_iid", "p")),
               " with them, ", fmt_p(get("AverageDuration", "sex_add", "p")),
               " singer-clustered)."),
        paste0("* Singer sex: the additive Sex effect has unadjusted ",
               "p < 0.05 for ", sig("sex_add", "raw_0.05"), " of ", nf,
               " features (", raw_list("sex_add"), "; about ",
               round(0.05 * nf, 1), " expected by chance); Holm-significant: ",
               holm_list("sex_add"), "; the largest |Sex| effect over all ",
               "features is ", sprintf("%.2f", max(abs(s_all$estimate))),
               " SD."),
        paste0("* AverageDuration: Gender ",
               sprintf("%+.2f", get("AverageDuration", "gender_add")),
               " SD (Holm p ",
               fmt_p(get("AverageDuration", "gender_add", "p_holm")),
               "), Sex ", sprintf("%+.2f", get("AverageDuration", "sex_add")),
               " SD (unadjusted p ",
               fmt_p(get("AverageDuration", "sex_add", "p")), ", Holm p ",
               fmt_p(get("AverageDuration", "sex_add", "p_holm")),
               "; within text x character ",
               sprintf("%+.2f", get("AverageDuration", "sex_within_textchar")),
               ", unadjusted p ",
               fmt_p(get("AverageDuration", "sex_within_textchar", "p")),
               "). Masculine roles have ",
               ifelse(get("AverageDuration", "gender_add") > 0, "longer",
                      "shorter"),
               " note values; its |Gender| ranks ", ad_rank, " of ", nf,
               ifelse(ad_holm, paste0(", so the Discussion's reading of its ",
                                      "removal by the correlation filter as ",
                                      "\"no association\" is wrong"), ""),
               ". VoicePresence: Gender ",
               sprintf("%+.2f", get("VoicePresence", "gender_add")),
               " (Holm p ", fmt_p(get("VoicePresence", "gender_add", "p_holm")),
               "), Sex ", sprintf("%+.2f", get("VoicePresence", "sex_add")),
               "."),
        paste0("* Interaction: Holm-significant for ", holm_list("interaction"),
               " (smallest p: ", top_int, ", Sex effect within feminine roles ",
               sprintf("%+.2f", get(top_int, "sex_int")),
               " SD, within masculine roles ",
               sprintf("%+.2f", get(top_int, "sex_int_masc")),
               "); elsewhere the Gender x Sex model has little power (",
               sum(known$Gender == "Masculine" & known$Sex == "Female"),
               " masculine-role arias by women and ",
               sum(known$Gender == "Feminine" & known$Sex == "Male"),
               " feminine-role arias by men), so no interaction is not ",
               "evidence of additivity."),
        paste0("* Within dual-sex text x character cells (text, character, ",
               "and affect held fixed), pooled over both genders, ",
               "Holm-significant Sex effects: ",
               holm_list("sex_within_textchar"), "; unadjusted p < 0.05: ",
               raw_list("sex_within_textchar"),
               ". The pooled contrast averages the two genders. Within the ",
               "cells of feminine roles, Holm-significant: ",
               holm_list("sex_within_textchar_fem"),
               "; within the cells of masculine roles: ",
               holm_list("sex_within_textchar_masc"),
               "; within feminine roles without the Rome productions: ",
               holm_list("sex_int_norome"), ". SyllabicRatio, Sex effect in ",
               "the feminine cells ", syl("sex_within_textchar_fem"),
               ", in the masculine cells ", syl("sex_within_textchar_masc"),
               ", in feminine roles without Rome ", syl("sex_int_norome"),
               ", in all feminine roles ", syl("sex_int"), "."),
        paste0("* Within dual-gender singers (singer held fixed; ",
               length(ind_singer), " arias), singer-clustered SEs, ",
               "Holm-significant Gender effects: ",
               holm_list("gender_within_singer_cl"), ". HighestNoteIndex ",
               sprintf("%+.2f", get("HighestNoteIndex",
                                    "gender_within_singer_cl")),
               ", Holm p ", fmt_p(get("HighestNoteIndex",
                                      "gender_within_singer_cl", "p_holm")),
               "; with HC1 SEs, which ignore the dependence among a singer's ",
               "arias, Holm p ", fmt_p(get("HighestNoteIndex",
                                           "gender_within_singer", "p_holm")),
               ". The within-singer estimates share the sign of the ",
               "additive Gender effect for ", same_sign, " of ", nf,
               " features (", same_sign_big, " of the ", sum(big),
               " with |Gender| >= 0.2 SD)."))
writeLines(md, "revision/results/E3_summary.md")
cat(md, sep = "\n")
message("E3 done in ", round(difftime(Sys.time(), t0, units = "secs")), " s")

}
