# Text and PDF output for the tables and S1 Text.

# Labels for the covariates in the tables
TERM_LABELS <- c(
    farming_age = "Cultivation antiquity",
    npp = "NPP",
    bio_15 = "Precipitation seasonality",
    tri = "Terrain ruggedness",
    river_density = "Drainage density",
    autocov = "Neighbor term"
)

# Readable term names for the printed model output in S1 Text (see the note on
# internal covariate names in R/modeling.R)
DISPLAY_TERMS <- c(
    farming_age = "cultivation_antiquity",
    npp = "npp",
    bio_15 = "precip_seasonality",
    tri = "terrain_ruggedness",
    river_density = "drainage_density",
    autocov = "neighbor_term"
)
display_term <- function(x) ifelse(x %in% names(DISPLAY_TERMS), DISPLAY_TERMS[x], x)

format_p <- function(p) ifelse(is.na(p), "",
                               ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3)))
format_num <- function(x, digits = 2) formatC(x, format = "f", digits = digits)

# One fit in S1 Text: the residual Moran's I of the non-spatial fit (the
# diagnostic that motivates the spatial model), the autologistic fit (ML or
# Firth), its Holm-adjusted p-values and its residual Moran's I.
fit_block <- function(res, area, label, holm = NULL) {
    holm_lines <- if (!is.null(holm)) {
        c("", "Holm-adjusted p-values", "",
          text_table(data.frame(
              Term = display_term(holm$term),
              `p` = format_p(holm$p_value),
              `Holm, across 20 settings` = format_p(holm$p_holm_settings),
              check.names = FALSE), align = c("l", "r", "r")))
    }
    c(strrep("-", REPORT_WIDTH),
      glue("{area}  |  {label}"),
      strrep("-", REPORT_WIDTH),
      glue("n = {res$n} dated cells, {res$n_hotspot} hotspots"),
      if (length(res$warnings)) paste("WARNING:", res$warnings),
      "", "Non-spatial logistic regression: Moran's I on the residuals",
      "(diagnostic only, coefficients not reported)", "",
      capture.output(res$moran_nonspatial),
      "", glue("Autologistic regression ({res$estimator}; covariates standardized,"),
      "neighbor term on its natural 0-1 scale)", "",
      print_summary(res$model_auto),
      holm_lines,
      "", "Moran's I on the residuals", "",
      capture.output(res$moran_auto),
      "", "")
}

# Model summary with readable term names (coefficient rows and formula).
print_summary <- function(model) {
    sm <- summary(model)
    rownames(sm$coefficients) <- display_term(rownames(sm$coefficients))
    out <- capture.output(sm)
    out <- sub("formula = fmla_auto", paste("formula = hotspot ~",
               paste(display_term(c(COVARIATES, "autocov")), collapse = " + ")),
               out, fixed = TRUE)
    out
}

text_table <- function(df, align = NULL) {
    if (is.null(align)) align <- ifelse(vapply(df, is.numeric, logical(1)), "r", "l")
    body <- lapply(df, function(x) format(x, trim = TRUE, justify = "none", big.mark = ","))
    w <- mapply(function(v, h) max(nchar(c(v, h), type = "width")), body, names(df))
    line <- function(vals) paste(vapply(seq_along(vals), function(i)
        format(vals[i], width = w[i],
               justify = if (align[i] == "r") "right" else "left"), character(1)),
        collapse = "  ")
    c(line(names(df)),
      strrep("-", sum(w) + 2 * (length(w) - 1)),
      vapply(seq_len(nrow(df)), function(r)
          line(vapply(body, function(x) x[r], character(1))), character(1)))
}

# Results table (Table 1, S3 Table) for one dataset: rows = covariates, grouped by richness measure (genealogical, then
# language); columns = the five cell areas. `cells` has columns target,
# area_km2, term and cell (the formatted entry). `counts` has target, area_km2
# and cell (e.g. "128 (21)"), shown as the first row of each group.
unified_table <- function(cells, counts, groups, terms, areas) {
    rows <- list()
    for (g in names(groups)) {
        rows[[length(rows) + 1]] <- c(groups[[g]], rep("", length(areas)))
        cnt <- counts[counts$target == g, ]
        rows[[length(rows) + 1]] <- c("  Cells (hotspots)",
                                      cnt$cell[match(areas, cnt$area_km2)])
        for (t in terms) {
            x <- cells[cells$target == g & cells$term == t, ]
            rows[[length(rows) + 1]] <- c(paste0("  ", TERM_LABELS[[t]]),
                                          x$cell[match(areas, x$area_km2)])
        }
    }
    df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    names(df) <- c("", area_pretty(areas))
    df[is.na(df)] <- "-"
    df
}

write_pdf <- function(lines, file, max_cex = 0.8) {
    # Printed test output (e.g. Moran's I) contains tabs, which the PDF font
    # cannot measure (one warning per line). Expand them to spaces.
    lines <- gsub("\t", "    ", lines)
    # Likewise R's curly quotes (e.g. in "Signif. codes"), which the PDF font
    # replaces with straight ones, again with one warning each.
    lines <- chartr("\u2018\u2019\u201c\u201d", "''\"\"", lines)
    pdf(file, width = 8.5, height = 11, family = "mono", title = basename(file))
    on.exit(grDevices::dev.off())
    par(mar = c(2, 2, 2, 2))

    plot.new()
    cex <- min(max_cex, 1 / max(strwidth(lines, units = "user", cex = 1)))
    step <- 1.75 * strheight("Mg", units = "user", cex = cex)
    per_page <- max(1, floor(1 / step))

    pages <- split(lines, ceiling(seq_along(lines) / per_page))
    for (i in seq_along(pages)) {
        if (i > 1) plot.new()
        text(0, 1 - step * (seq_along(pages[[i]]) - 1), pages[[i]],
             adj = c(0, 1), cex = cex)
    }
    invisible(file)
}
