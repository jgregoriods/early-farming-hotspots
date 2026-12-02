# Hotspots, farming age comparison and autologistic regression.
#
# Revision notes (PONE-D-26-45574, Reviewer 1), changes in this file:
#   - hotspot_stats() returns two hotspot sets: the main one (BH-FDR, since
#     2026-12-02) and an alternative one for the sensitivity check (uncorrected).
#   - The plain (non-spatial) logistic model is no longer reported. A non-spatial
#     fit is still made, but only to test its residuals for spatial
#     autocorrelation (Moran's I), which justifies the spatial models.
#   - Covariates are standardised within each fit, so effect sizes are comparable
#     across cell areas and with the spatial GLMM (R/spatial_glmm.R).
#   - Fits with complete or quasi-complete separation are refitted with Firth's
#     bias-reduced logistic regression (brglm2).
#   - Holm corrections: across the 20 settings per term, and within each model.

# Hotspot definitions
#
# Revision (R1, multiple comparisons; decided 2026-12-02): the MAIN hotspot set
# is now FDR-controlled. Flagging every cell with Gi* > 1.96 is itself ~100-700
# uncorrected tests per grid (86-704 cells), the kind of multiple testing the editor asked us
# to correct. Main hotspots are therefore the cells whose one-sided Gi*
# p-value survives Benjamini-Hochberg FDR control (q < FDR_Q) within each grid
# and richness measure. The uncorrected Gi* > 1.96 set (the definition of the
# original submission) is kept as the ALTERNATIVE set, for the sensitivity
# check (S4 Fig, S6 Table).
# For q < 0.05 the FDR set is always a subset of the uncorrected set.
#
# Column roles, set here once so that every figure and table follows:
#   hotspot / autocov         main definition       (HOTSPOT_MAIN)
#   hotspot_alt / autocov_alt alternative definition (the other one)
HOTSPOT_MAIN <- "fdr"            # "fdr" or "uncorrected"
GI_THRESHOLD <- 1.96             # uncorrected definition: Gi* z > 1.96
FDR_Q <- 0.05                    # FDR definition: BH q-value < 0.05
HOTSPOT_LABELS <- c(fdr = "BH-FDR (q < 0.05)", uncorrected = "uncorrected Gi* > 1.96")
HOTSPOT_ALT <- setdiff(names(HOTSPOT_LABELS), HOTSPOT_MAIN)

hotspot_stats <- function(grid, richness_col) {
    analysis <- !is.na(grid[[richness_col]])
    nb <- suppressWarnings(poly2nb(grid[analysis, ]))
    listw_gi <- nb2listw(include.self(nb), zero.policy = TRUE)
    listw_nb <- nb2listw(nb, zero.policy = TRUE)

    gi <- rep(NA_real_, nrow(grid))
    gi[analysis] <- as.numeric(localG(grid[[richness_col]][analysis], listw_gi, zero.policy = TRUE))

    # One-sided p-value of each Gi* z-score (only high values count as
    # hotspots), BH-adjusted within this grid
    gi_q <- rep(NA_real_, nrow(grid))
    gi_q[analysis] <- p.adjust(pnorm(gi[analysis], lower.tail = FALSE), method = "BH")

    sets <- list(uncorrected = !is.na(gi) & gi > GI_THRESHOLD,
                 fdr = !is.na(gi_q) & gi_q < FDR_Q)

    # Neighbour term for the autologistic model: share of a cell's neighbours
    # that are hotspots (computed for each definition)
    neighbour_share <- function(hot) {
        out <- rep(NA_real_, nrow(grid))
        out[analysis] <- lag.listw(listw_nb, as.numeric(hot[analysis]), zero.policy = TRUE)
        out
    }

    return(data.frame(gi = gi, gi_q = gi_q,
                      hotspot = sets[[HOTSPOT_MAIN]],
                      autocov = neighbour_share(sets[[HOTSPOT_MAIN]]),
                      hotspot_alt = sets[[HOTSPOT_ALT]],
                      autocov_alt = neighbour_share(sets[[HOTSPOT_ALT]])))
}

dated_cells <- function(grid, richness_col, hotspot_col) {
    dated <- st_drop_geometry(grid[!is.na(grid[[richness_col]]) & !is.na(grid$farming_age), ])
    dated$hotspot <- as.integer(dated[[hotspot_col]])
    return(dated)
}

# Revision: the Wilcoxon comparison is descriptive. It ignores spatial
# clustering, and its p-values are Holm-corrected across the 20 settings in
# main.R (holm_across_settings).
wilcoxon_dates <- function(dated, richness_col) {
    if (sum(dated$hotspot) < 3 || sum(dated$hotspot) > nrow(dated) - 3) {
        return(NULL)
    }
    wt <- wilcox.test(farming_age ~ hotspot, data = dated)
    return(data.frame(
        target = richness_col,
        n_dated = nrow(dated),
        n_hotspot_dated = sum(dated$hotspot),
        median_age_hotspot = median(dated$farming_age[dated$hotspot == 1]),
        median_age_rest = median(dated$farming_age[dated$hotspot == 0]),
        p = wt$p.value
    ))
}

# Autologistic regression

ENV_VARS <- c("npp", "bio_15", "tri", "river_density")
COVARIATES <- c("farming_age", ENV_VARS)
MIN_FIT_CELLS <- 5

test_spatial_autocorrelation <- function(model, grid) {
    resid <- residuals(model, type = "pearson")
    nb <- suppressWarnings(poly2nb(grid))
    listw <- nb2listw(nb, zero.policy = TRUE)
    moran_test <- moran.test(resid, listw, zero.policy = TRUE)
    return(moran_test)
}

# Revision: `estimator` records whether a fit is maximum likelihood ("ML") or
# Firth ("Firth", see fit_autologistic).
# Revision: the plain-model rows are gone. `moran_nonspatial_*` holds the
# residual Moran's I of the non-spatial fit (diagnostic only).
coef_rows <- function(res, target, cell_size) {
    tab <- summary(res$model_auto)$coefficients
    data.frame(
        target = target, area_km2 = cell_size, model = "autologistic",
        estimator = res$estimator,
        n = res$n, n_hotspot = res$n_hotspot, term = rownames(tab),
        estimate = tab[, "Estimate"], std_error = tab[, "Std. Error"],
        z_value = tab[, "z value"], p_value = tab[, "Pr(>|z|)"],
        moran_i = res$moran_auto$estimate[["Moran I statistic"]], moran_p = res$moran_auto$p.value,
        moran_nonspatial_i = res$moran_nonspatial$estimate[["Moran I statistic"]],
        moran_nonspatial_p = res$moran_nonspatial$p.value,
        row.names = NULL
    )
}

fit_quietly <- function(expr) {
    warnings <- character()
    value <- withCallingHandlers(expr, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
}

# Revision: glm warnings that signal (quasi-)complete separation or a failed
# IRLS fit. In those cases ML estimates and Wald p-values are unreliable
# (e.g. the 250k genealogical-polygon fit gave p ~ 1).
SEPARATION_WARNINGS <- "fitted probabilities numerically 0 or 1|algorithm did not converge"

# Replaces fit_pair(). Changes from fit_pair():
#   - hotspot_col / autocov_col are arguments, so the same function fits the main
#     and alternative hotspot sets.
#   - the plain model is fitted only for the Moran's I diagnostic, not reported.
#   - covariates are standardised (mean 0, SD 1 over the cells in the fit). The
#     neighbour term (a proportion, 0-1) is left on its natural scale.
#   - a separated autologistic fit is refitted with Firth's penalty.
# As before, only dated cells enter the fit (complete.cases on farming_age).
fit_autologistic <- function(grid, richness_col,
                             hotspot_col = glue("hotspot_{richness_col}"),
                             autocov_col = glue("autocov_{richness_col}")) {
    grid_t <- grid[!is.na(grid[[richness_col]]), ]
    df <- data.frame(
        hotspot = as.integer(grid_t[[hotspot_col]]),
        farming_age = grid_t$farming_age,
        st_drop_geometry(grid_t[, ENV_VARS, drop = FALSE]),
        autocov = grid_t[[autocov_col]]
    )

    keep <- complete.cases(df)
    grid_fit <- grid_t[keep, ]
    df <- df[keep, ]

    # Revision: standardise covariates
    df[COVARIATES] <- lapply(df[COVARIATES], function(v) as.numeric(scale(v)))

    fmla <- paste("hotspot ~", paste(COVARIATES, collapse = " + "))

    # Non-spatial fit: diagnostic only. Strong residual autocorrelation here is
    # the reason for using spatial models; its coefficients are not reported.
    nonspatial <- fit_quietly(glm(as.formula(fmla), family = binomial(), data = df))

    fmla_auto <- as.formula(paste(fmla, "+ autocov"))
    auto <- fit_quietly(glm(fmla_auto, family = binomial(), data = df))
    estimator <- "ML"

    # Revision: Firth fallback. brglmFit with type = "AS_mean" is Firth's
    # bias-reduced estimator (equal to the Jeffreys-prior penalised likelihood
    # for logistic regression). It always gives finite estimates under
    # separation. Used only when ML fails, and flagged in every table.
    if (any(grepl(SEPARATION_WARNINGS, auto$warnings))) {
        ml_warnings <- auto$warnings
        auto <- fit_quietly(glm(fmla_auto, family = binomial(), data = df,
                                method = brglm2::brglmFit, type = "AS_mean"))
        auto$warnings <- c(paste("ML:", ml_warnings), auto$warnings,
                           "refitted with Firth's bias-reduced logistic regression")
        estimator <- "Firth"
    }

    return(list(
        model_auto = auto$value,
        estimator = estimator,
        moran_nonspatial = test_spatial_autocorrelation(nonspatial$value, grid_fit),
        moran_auto = test_spatial_autocorrelation(auto$value, grid_fit),
        n = nrow(df), n_hotspot = sum(df$hotspot),
        # Non-spatial fit warnings are not reported: that fit is diagnostic only
        warnings = unique(auto$warnings)
    ))
}

# Revision (R1, multiple comparisons). Two Holm (family-wise) corrections:
#
# holm_across_settings: for each term (and model / hotspot definition), adjusts
#   the p-values of that term across the 20 settings (5 cell areas x 2 richness
#   measures x 2 datasets). It answers "is the effect significant in any setting,
#   allowing for having looked at 20?". This is the correction in the tables.
#   The 20 settings overlap heavily, so Holm is conservative.
#
# holm_within_model: adjusts the p-values of the five substantive predictors
#   within each fit. The intercept and the neighbour term (a nuisance covariate
#   for spatial dependence) are left out of the family.
#
# Rows outside a family (intercepts; the neighbour term within models) get NA.

# adjust_across_settings: the general version, any p.adjust method. Reviewer 1
# named Bonferroni, so Bonferroni-adjusted p-values are also written to the
# coefficient CSVs, for the response letter. Holm is uniformly more powerful
# than Bonferroni with the same family-wise error guarantee, so the tables use Holm.
adjust_across_settings <- function(df, p_col = "p_value", group_cols = "term",
                                   exclude_terms = "(Intercept)", method = "holm") {
    out <- rep(NA_real_, nrow(df))
    use <- if ("term" %in% names(df)) !df$term %in% exclude_terms else rep(TRUE, nrow(df))
    groups <- if (length(group_cols)) interaction(df[group_cols], drop = TRUE) else factor(rep(1, nrow(df)))
    for (g in levels(groups)) {
        i <- which(use & groups == g)
        out[i] <- p.adjust(df[[p_col]][i], method = method)
    }
    out
}

holm_across_settings <- function(...) adjust_across_settings(..., method = "holm")
bonferroni_across_settings <- function(...) adjust_across_settings(..., method = "bonferroni")

holm_within_model <- function(df, p_col = "p_value",
                              fit_cols = c("model", "target", "area_km2"),
                              family_terms = COVARIATES) {
    out <- rep(NA_real_, nrow(df))
    fits <- interaction(df[fit_cols], drop = TRUE)
    for (g in levels(fits)) {
        i <- which(fits == g & df$term %in% family_terms)
        out[i] <- p.adjust(df[[p_col]][i], method = "holm")
    }
    out
}
