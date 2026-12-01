# Spatial GLMM: Bernoulli GLM with a Matern Gaussian random field, fitted with
# INLA via the SPDE approach.
#
# Revision (PONE-D-26-45574, Reviewer 1, point 2): new file. Reviewer 1 asked for
# a spatially explicit alternative to the autologistic model (they suggested GWR).
# The autologistic model's neighbour term is built from the outcome itself. The
# GLMM instead models spatial dependence as a latent continuous field, so the
# covariate effects are estimated net of smooth spatial structure.
#
# Model, for dated cell i with hotspot status y_i:
#   y_i ~ Bernoulli(p_i)
#   logit(p_i) = b0 + sum_k b_k x_ik + s(u_i)
# where x are the five standardised covariates (as in the autologistic model),
# u_i the cell centroid, and s a Matern field (smoothness nu = 1).
#
# Reporting: posterior mean, 95% credible interval and P(b > 0). No p-values, so
# no multiple-testing correction. An interval excluding zero is read as evidence
# for an effect, not as a significance test.
#
# Requires INLA (not on CRAN: https://www.r-inla.org/download-install) and
# fmesher (CRAN). Developed with INLA 25.10.19 and fmesher 0.8.0.

suppressPackageStartupMessages({
    library(INLA)
    library(fmesher)
})

# Settings. Distances are in units of 100 km (coordinates in EPSG:6933 metres / 1e5).
#
# mesh_max_edge / mesh_cutoff / mesh_offset: SPDE triangulation. Inner triangles
#   up to 200 km, outer extension up to 600 km. Points closer than 50 km share a
#   vertex (finer than the smallest hexagon, ~170 km across at 25,000 km2).
# prior_range: PC prior, P(range < 500 km) = 0.5. Median prior range of roughly
#   one or two hexagons at the reference cell area: weakly informative.
# prior_sigma: PC prior, P(sigma > 2) = 0.05 on the logit scale.
# beta_sd: N(0, 2.5^2) on the standardised fixed effects (weakly informative,
#   as for logistic regression).
# intercept_prec: N(0, 10^2) on the intercept.
# vb: INLA's variational Bayes correction of the Laplace posterior means (INLA's
#   default). It matters for binary data with few events; the sensitivity check
#   turns it off.
#   Note: INLA's C program prints "iterative process seems to diverge,
#   'vb.correction' is aborted" for many fits. These lines go straight to the
#   console and cannot be captured from R. They refer to individual
#   hyperparameter configurations, not the whole fit. Checked (2026-12-01): the
#   correction still changes the posterior in fits that print the message, and
#   switching it off moves the cultivation-age estimate 0.1-0.3 towards zero
#   without changing any conclusion (S4 Table). INLA's "laplace" strategy gives
#   the same results as its default strategy here.
SPDE_DEFAULT <- list(
    label = "Default",
    mesh_max_edge = c(2, 6),
    mesh_cutoff = 0.5,
    mesh_offset = c(2, 8),
    prior_range = c(5, 0.5),
    prior_sigma = c(2, 0.05),
    beta_sd = 2.5,
    intercept_prec = 0.01,
    vb = TRUE
)

# Sensitivity variants, run at the reference cell area. Each changes one thing
# from SPDE_DEFAULT.
spde_variant <- function(label, ...) modifyList(SPDE_DEFAULT, list(label = label, ...))

SPDE_SENSITIVITY <- list(
    SPDE_DEFAULT,
    spde_variant("Range prior: median 250 km", prior_range = c(2.5, 0.5)),
    spde_variant("Range prior: median 1,000 km", prior_range = c(10, 0.5)),
    spde_variant("Sigma prior: P(sigma > 1) = 0.05", prior_sigma = c(1, 0.05)),
    spde_variant("Sigma prior: P(sigma > 4) = 0.05", prior_sigma = c(4, 0.05)),
    spde_variant("Finer mesh", mesh_max_edge = c(1, 4), mesh_cutoff = 0.25),
    spde_variant("Coarser mesh", mesh_max_edge = c(4, 10), mesh_cutoff = 1),
    spde_variant("No VB correction (plain Laplace)", vb = FALSE)
)

COORD_UNIT_KM <- 100

# Fits one spatial GLMM. Uses the same cells as fit_autologistic(): cells with
# richness data and a farming date, complete covariates. Returns one row per
# fixed effect, plus the field's hyperparameters and any INLA warnings.
fit_spatial_glmm <- function(grid, richness_col,
                             hotspot_col = glue("hotspot_{richness_col}"),
                             settings = SPDE_DEFAULT) {
    xy <- st_coordinates(st_centroid(st_geometry(grid))) / (COORD_UNIT_KM * 1000)
    df <- data.frame(
        hotspot = as.integer(grid[[hotspot_col]]),
        farming_age = grid$farming_age,
        st_drop_geometry(grid[, ENV_VARS, drop = FALSE]),
        x = xy[, 1], y = xy[, 2]
    )
    df <- df[!is.na(grid[[richness_col]]) & complete.cases(df), ]
    df[COVARIATES] <- lapply(df[COVARIATES], function(v) as.numeric(scale(v)))

    loc <- as.matrix(df[, c("x", "y")])
    mesh <- fm_mesh_2d_inla(loc = loc, max.edge = settings$mesh_max_edge,
                            cutoff = settings$mesh_cutoff, offset = settings$mesh_offset)
    spde <- inla.spde2.pcmatern(mesh, prior.range = settings$prior_range,
                                prior.sigma = settings$prior_sigma)
    A <- fm_basis(mesh, loc = loc)
    stk <- inla.stack(data = list(hotspot = df$hotspot), A = list(A, 1),
                      effects = list(s = seq_len(spde$n.spde),
                                     data.frame(Intercept = 1, df[COVARIATES])),
                      tag = "est")
    fmla <- as.formula(paste("hotspot ~ 0 + Intercept +", paste(COVARIATES, collapse = " + "),
                             "+ f(s, model = spde)"))

    # Records R-level warnings and errors from INLA, so the tables can flag the
    # fit. INLA's console messages (e.g. the aborted VB correction, see
    # SPDE_DEFAULT above) are not R conditions and are not recorded here.
    warnings <- character()
    model <- withCallingHandlers(
        tryCatch(inla(fmla, family = "binomial", data = inla.stack.data(stk),
                      control.predictor = list(A = inla.stack.A(stk)),
                      control.fixed = list(prec = 1 / settings$beta_sd^2,
                                           prec.intercept = settings$intercept_prec),
                      control.inla = list(control.vb = list(enable = settings$vb))),
                 error = function(e) e),
        warning = function(w) {
            warnings <<- c(warnings, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    warnings <- unique(warnings)

    if (inherits(model, "error")) {
        return(list(rows = NULL, n = nrow(df), n_hotspot = sum(df$hotspot),
                    warnings = c(warnings, conditionMessage(model))))
    }

    fx <- model$summary.fixed
    hp <- model$summary.hyperpar
    rows <- data.frame(
        term = rownames(fx),
        mean = fx$mean, sd = fx$sd,
        lower = fx$`0.025quant`, upper = fx$`0.975quant`,
        # Posterior probability that the effect is positive
        p_positive = vapply(rownames(fx), function(t)
            1 - inla.pmarginal(0, model$marginals.fixed[[t]]), numeric(1)),
        range_km = hp["Range for s", "0.5quant"] * COORD_UNIT_KM,
        sigma = hp["Stdev for s", "0.5quant"],
        row.names = NULL
    )
    rows$excludes_zero <- rows$lower > 0 | rows$upper < 0

    list(rows = rows, n = nrow(df), n_hotspot = sum(df$hotspot), warnings = warnings)
}
