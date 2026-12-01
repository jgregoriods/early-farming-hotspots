# Logistic geographically weighted regression (GWR), reported in the SI.
#
# Revision (PONE-D-26-45574, Reviewer 1, point 2): new file. Reviewer 1 suggested
# GWR to test whether covariate effects vary across the continent. It is
# reported as an exploratory check, not as a main model:
#   - the outcome is binary with ~20-35 hotspots, so many local fits are
#     separated or near-separated;
#   - the AICc-selected bandwidths are wide (roughly half to nearly all cells),
#     so most local fits are close to the global model;
#   - local t-tests are many and correlated, and need their own correction.
# The spatial GLMM (R/spatial_glmm.R) is the main model for spatial dependence.
#
# Setup: binomial GWR (GWmodel::ggwr.basic), adaptive bisquare kernel, bandwidth
# (number of nearest cells) chosen by AICc. Same cells and standardised
# covariates as fit_autologistic(), without the neighbour term.
#
# Requires GWmodel (CRAN) and sp. Developed with GWmodel 2.4.1.

suppressPackageStartupMessages(library(GWmodel))

# Fits one GWR. Returns a one-row summary and the local estimates (one row per
# cell). Returns NULL rows if bandwidth selection or the fit fails, which
# usually means separation.
fit_gwr <- function(grid, richness_col, hotspot_col = glue("hotspot_{richness_col}")) {
    df <- data.frame(
        hotspot = as.integer(grid[[hotspot_col]]),
        farming_age = grid$farming_age,
        st_drop_geometry(grid[, ENV_VARS, drop = FALSE])
    )
    keep <- !is.na(grid[[richness_col]]) & complete.cases(df)
    df <- df[keep, ]
    df[COVARIATES] <- lapply(df[COVARIATES], function(v) as.numeric(scale(v)))

    pts <- st_centroid(st_geometry(grid))[keep]
    sp_df <- as(st_sf(df, geometry = pts), "Spatial")
    lat <- st_coordinates(st_transform(pts, 4326))[, 2]
    fmla <- as.formula(paste("hotspot ~", paste(COVARIATES, collapse = " + ")))

    # GWmodel needs the distance matrix passed explicitly for this combination
    # of arguments; without it bw.ggwr() fails with "argument dMat is missing".
    dmat <- gw.dist(dp.locat = sp::coordinates(sp_df))

    failed <- function(msg) list(summary = NULL, local = NULL, n = nrow(df),
                                 n_hotspot = sum(df$hotspot), error = msg)

    bw <- tryCatch(suppressWarnings(capture_quiet(
        bw.ggwr(fmla, data = sp_df, dMat = dmat, family = "binomial", approach = "AICc",
                kernel = "bisquare", adaptive = TRUE))),
        error = function(e) e)
    if (inherits(bw, "error")) return(failed(paste("bandwidth:", conditionMessage(bw))))

    fit <- tryCatch(suppressWarnings(capture_quiet(
        ggwr.basic(fmla, data = sp_df, bw = bw, dMat = dmat, family = "binomial",
                   kernel = "bisquare", adaptive = TRUE))),
        error = function(e) e)
    if (inherits(fit, "error")) return(failed(paste("fit:", conditionMessage(fit))))

    local <- as.data.frame(fit$SDF)
    local$lat <- lat
    n <- nrow(df)

    # Local significance, two ways:
    #   naive: |t| > 1.96 in each local fit, no correction;
    #   Bonferroni: two-sided p < 0.05 / n, n = number of local fits.
    # Bonferroni is conservative here because neighbouring local fits share most
    # of their data.
    local_p <- function(term) 2 * pnorm(-abs(local[[glue("{term}_TV")]]))
    sig_naive <- function(term) sum(abs(local[[glue("{term}_TV")]]) > 1.96)
    sig_bonf <- function(term) sum(local_p(term) < 0.05 / n)

    north <- lat > -8   # the two hotspot clusters are split at about 8 deg S
    summary <- data.frame(
        n = n, n_hotspot = sum(df$hotspot),
        bandwidth = bw, bandwidth_pct = round(100 * bw / n),
        aicc_gwr = fit$GW.diagnostic$AICc,
        # Global (non-spatial) logistic AIC for comparison. Separation warnings
        # from this reference fit are expected in some settings and ignored.
        aic_global = AIC(suppressWarnings(glm(fmla, family = binomial(), data = df))),
        farming_positive = sum(local$farming_age > 0),
        farming_median = median(local$farming_age),
        farming_sig_naive = sig_naive("farming_age"),
        farming_sig_bonferroni = sig_bonf("farming_age"),
        bio_15_median_north = median(local$bio_15[north]),
        bio_15_median_south = median(local$bio_15[!north]),
        bio_15_sig_naive = sig_naive("bio_15"),
        bio_15_sig_bonferroni = sig_bonf("bio_15"),
        max_abs_t = max(abs(as.matrix(local[glue("{COVARIATES}_TV")])))
    )
    list(summary = summary, local = local, n = n, n_hotspot = sum(df$hotspot), error = NULL)
}

# GWmodel prints progress for every candidate bandwidth. Keep the console readable.
capture_quiet <- function(expr) {
    out <- NULL
    invisible(capture.output(out <- expr))
    out
}
