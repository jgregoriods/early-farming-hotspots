# FDR threshold for Gi* hotspots
FDR_Q <- 0.05
HOTSPOT_LABEL <- "BH-FDR q < 0.05"

hotspot_stats <- function(grid, richness_col) {
    analysis <- !is.na(grid[[richness_col]])
    nb <- suppressWarnings(poly2nb(grid[analysis, ]))
    listw_gi <- nb2listw(include.self(nb), zero.policy = TRUE)
    listw_nb <- nb2listw(nb, zero.policy = TRUE)

    gi <- rep(NA_real_, nrow(grid))
    gi[analysis] <- as.numeric(localG(grid[[richness_col]][analysis], listw_gi, zero.policy = TRUE))

    # One-sided p-values, BH-adjusted within the grid
    gi_q <- rep(NA_real_, nrow(grid))
    gi_q[analysis] <- p.adjust(pnorm(gi[analysis], lower.tail = FALSE), method = "BH")

    hotspot <- !is.na(gi_q) & gi_q < FDR_Q

    # Share of neighbors that are hotspots (autologistic term)
    autocov <- rep(NA_real_, nrow(grid))
    autocov[analysis] <- lag.listw(listw_nb, as.numeric(hotspot[analysis]), zero.policy = TRUE)

    return(data.frame(gi = gi, gi_q = gi_q, hotspot = hotspot, autocov = autocov))
}

dated_cells <- function(grid, richness_col, hotspot_col) {
    dated <- st_drop_geometry(grid[!is.na(grid[[richness_col]]) & !is.na(grid$farming_age), ])
    dated$hotspot <- as.integer(dated[[hotspot_col]])
    return(dated)
}

# Wilcoxon test of farming age in hotspots vs. rest (ignores spatial dependence)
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

# Same comparison against Moran spectral randomizations of farming age,
# which keep its spatial autocorrelation (Wagner & Dray 2015)
N_MSR <- 999
suppressMessages(requireNamespace("adespatial"))

msr_dates <- function(grid, richness_col, hotspot_col) {
    d <- grid[!is.na(grid[[richness_col]]) & !is.na(grid$farming_age), ]
    hot <- as.logical(d[[hotspot_col]])
    xy <- st_coordinates(st_centroid(st_geometry(d)))
    nb1 <- suppressWarnings(knn2nb(knearneigh(xy, 1)))
    band <- max(unlist(nbdists(nb1, xy)))
    lw <- nb2listw(suppressWarnings(dnearneigh(xy, 0, band * 1.0001)), style = "B")
    stat <- function(v) mean(rank(v)[hot]) - mean(rank(v)[!hot])
    x <- rank(d$farming_age)
    null <- apply(adespatial::msr(x, lw, nrepet = N_MSR, method = "pair", simplify = TRUE), 2, stat)
    (sum(abs(null) >= abs(stat(x))) + 1) / (N_MSR + 1)
}

# Autologistic regression

ENV_VARS <- c("npp", "bio_15", "tri", "river_density")
COVARIATES <- c("farming_age", ENV_VARS)

test_spatial_autocorrelation <- function(model, grid) {
    resid <- residuals(model, type = "pearson")
    nb <- suppressWarnings(poly2nb(grid))
    listw <- nb2listw(nb, zero.policy = TRUE)
    moran_test <- moran.test(resid, listw, zero.policy = TRUE)
    return(moran_test)
}

# One row per term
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

# glm warnings that signal separation
SEPARATION_WARNINGS <- "fitted probabilities numerically 0 or 1|algorithm did not converge"

# Autologistic model on the dated cells; Firth refit if ML separates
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

    df[COVARIATES] <- lapply(df[COVARIATES], function(v) as.numeric(scale(v)))

    fmla <- paste("hotspot ~", paste(COVARIATES, collapse = " + "))

    nonspatial <- fit_quietly(glm(as.formula(fmla), family = binomial(), data = df))

    fmla_auto <- as.formula(paste(fmla, "+ autocov"))
    auto <- fit_quietly(glm(fmla_auto, family = binomial(), data = df))
    estimator <- "ML"

    # Firth's bias-reduced logistic regression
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
        warnings = unique(auto$warnings)
    ))
}

# Adjust p-values across the 20 settings, per term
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
