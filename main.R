suppressPackageStartupMessages({
    library(glue)
    library(here)
    library(sf)
    library(spdep)
    library(ggplot2)
    library(patchwork)
})

# Console formatting

REPORT_WIDTH <- 74

section <- function(title) {
    cat("\n", title, "\n", strrep("-", REPORT_WIDTH), "\n", sep = "")
}

kv <- function(label, value, note = "") {
    cat(format(label, width = 38),
        format(format(value), width = 12, justify = "right"),
        if (nzchar(note)) paste0("  ", note) else "", "\n", sep = "")
}

item <- function(...) cat("  ", ..., "\n", sep = "")

wrapped <- function(text) {
    cat(strwrap(text, width = REPORT_WIDTH, prefix = "  "), sep = "\n")
    cat("\n")
}

source(here("R/si.R"))
source(here("R/load_data.R"))
source(here("R/sampling.R"))
source(here("R/modeling.R"))
# Revision (R1, point 2): spatial GLMM (main spatial model with the
# autologistic) and GWR (exploratory, SI)
source(here("R/spatial_glmm.R"))
source(here("R/gwr.R"))
source(here("R/plotting.R"))

dir.create(here("out"), showWarnings = FALSE)
dir.create(here("plots"), showWarnings = FALSE)
dir.create(here("plots", "SI"), showWarnings = FALSE)

# Dates from Souza et al. 2025

farming_dates <- load_farming_dates()

section("Data")
kv("Languages (Glottolog, South America)", nrow(glottolog))
kv("Families, excluding isolates", length(unique(glottolog$family[!glottolog$isolate])))
kv("Isolates", sum(glottolog$isolate))
kv("Glottography range polygons", nrow(glottography))
kv("Farming transition dates", nrow(farming_dates))

targets <- list(
    n_family = "Genealogical (points)",
    n_family_poly = "Genealogical (polygons)",
    n_language = "Language (points)",
    n_language_poly = "Language (polygons)"
)

# Compare Glottolog and Glottography

coverage <- source_coverage()
agreement <- source_agreement()

write.csv(coverage, here("out", "source_coverage.csv"), row.names = FALSE)
write.csv(agreement, here("out", "source_agreement.csv"), row.names = FALSE)

section("Glottolog vs Glottography")
kv("Languages with a polygon", glue("{coverage$n_matched[1]}/{coverage$n_glottolog[1]}"),
   glue("{coverage$pct_matched[1]}%"))
kv("Families with a polygon", glue("{coverage$n_matched[2]}/{coverage$n_glottolog[2]}"),
   glue("{coverage$pct_matched[2]}%"))
kv("Points inside their own polygon", glue("{agreement$n_within[1]}/{agreement$n_matched[1]}"),
   glue("{agreement$pct_within[1]}%, rest mean {agreement$mean_dist_km[1]} km"))
kv("Points inside a same-family polygon", glue("{agreement$n_within[2]}/{agreement$n_matched[2]}"),
   glue("{agreement$pct_within[2]}%, rest mean {agreement$mean_dist_km[2]} km"))

# Precalculate grids for all resolutions

prepare_grid <- function(cell_size) {
    grid <- get_grid(cell_size)
    grid$n_family <- extract_shp_values(grid, glottolog, "family", function(x) length(unique(x)))
    grid$n_language <- extract_shp_values(grid, glottolog, "glottocode", function(x) length(unique(x)))
    grid$n_family_poly <- extract_shp_values(grid, glottography, "family_id", function(x) length(unique(x)))
    grid$n_language_poly <- extract_shp_values(grid, glottography, "language_id", function(x) length(unique(x)))
    grid <- grid[grid$overlap >= MIN_OVERLAP, ]

    grid$farming_age <- farming_age_by_cell(grid, farming_dates)

    for (col in names(targets)) {
        stats <- hotspot_stats(grid, col)
        grid[[glue("gi_{col}")]] <- stats$gi
        grid[[glue("hotspot_{col}")]] <- stats$hotspot
        grid[[glue("autocov_{col}")]] <- stats$autocov
        # Revision (R1, multiple comparisons): hotspot_* is the main definition
        # (BH-FDR since 2026-12-02), hotspot_alt_* the alternative one used in
        # the sensitivity check (uncorrected Gi* > 1.96); see HOTSPOT_MAIN in
        # R/modeling.R
        grid[[glue("gi_q_{col}")]] <- stats$gi_q
        grid[[glue("hotspot_alt_{col}")]] <- stats$hotspot_alt
        grid[[glue("autocov_alt_{col}")]] <- stats$autocov_alt
    }
    return(grid)
}

section("Analysis grids")
grids <- lapply(GRID_AREAS, prepare_grid)
names(grids) <- area_label(GRID_AREAS)

# Correlation between genealogical and language richness

richness_cor <- do.call(rbind, lapply(GRID_AREAS, function(cell_size) {
    g <- st_drop_geometry(grids[[area_label(cell_size)]])
    data.frame(
        area_km2 = cell_size,
        dataset = c("glottolog (points)", "glottography (polygons)"),
        n_cells = c(sum(!is.na(g$n_family) & !is.na(g$n_language)),
                    sum(!is.na(g$n_family_poly) & !is.na(g$n_language_poly))),
        cor_genealogical_language = c(cor(g$n_family, g$n_language, use = "complete.obs"),
                                      cor(g$n_family_poly, g$n_language_poly, use = "complete.obs"))
    )
}))

write.csv(richness_cor, here("out", "richness_correlation.csv"), row.names = FALSE)

r2 <- function(x) formatC(x, format = "f", digits = 2)
r_ref <- richness_cor$cor_genealogical_language[richness_cor$area_km2 == REFERENCE_AREA &
                                                richness_cor$dataset == "glottography (polygons)"]

section("Genealogical x language richness")
kv("Across the sweep, both datasets",
   glue("r = {r2(min(richness_cor$cor_genealogical_language))}-{r2(max(richness_cor$cor_genealogical_language))}"))
kv(glue("Polygons at {area_pretty(REFERENCE_AREA)}"), glue("r = {r2(r_ref)}"))

# Figure 1
# Language families of South America

glottolog$family_name <- family_name(glottolog$family)
glottography$family_name <- family_name(glottography$family_id)

N_MAJOR_FAMILIES <- 8
MAJOR_FAMILIES <- names(sort(table(glottolog$family_name), decreasing = TRUE))[1:N_MAJOR_FAMILIES]

glottolog$family_group <- family_group(glottolog, MAJOR_FAMILIES)
glottography$family_group <- family_group(glottography, MAJOR_FAMILIES)

glottography_sa <- suppressWarnings(st_intersection(glottography, sa_map))

family_strong <- c(family_colours(N_MAJOR_FAMILIES), NEUTRAL_STRONG)
family_soft <- c(lighten(family_colours(N_MAJOR_FAMILIES)), NEUTRAL_SOFT)

p_family <- ggplot() +
    land_base() +
    geom_sf(data = glottography_sa, aes(fill = family_group), color = "grey65", linewidth = 0.1) +
    geom_sf(data = glottolog, fill = family_strong[as.integer(glottolog$family_group)],
            shape = 21, size = 2.1, color = "grey20", stroke = 0.22) +
    coastline() +
    scale_fill_manual(name = "Language family", values = family_soft,
                      guide = guide_legend(override.aes = list(fill = family_strong))) +
    map_theme() +
    theme(
        legend.position = "inside",
        legend.position.inside = c(0.84, 0.19),
        legend.justification = c(0.5, 0.5),
        legend.title = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 7.5),
        legend.key.size = unit(10, "pt"),
        legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
        legend.margin = margin(4, 6, 4, 4)
    )
section("Figure 1: language families")
kv("Families drawn by name", N_MAJOR_FAMILIES)
wrapped(paste(MAJOR_FAMILIES, collapse = ", "))
save_figure(here("plots", "Fig1.tif"), p_family, width = 6.5, height = 7.5)

# Figure 2
# Richness counts and hotspots

section("Figure 2: richness counts and hotspots")

grid_ref <- grids[[area_label(REFERENCE_AREA)]]

row_label <- function(p, text) p + labs(y = text) +
    theme(axis.title.y = element_text(size = 9, angle = 90))

panels <- c(
    lapply(seq_along(targets), function(i) {
        p <- count_panel(grid_ref, names(targets)[i], targets[[i]], base_size = 9, coords = FALSE)
        if (i == 1) row_label(p, "Richness") else p
    }),
    lapply(seq_along(targets), function(i) {
        p <- hotspot_panel(grid_ref, names(targets)[i], NULL, base_size = 9, coords = FALSE)
        if (i == 1) row_label(p, "Gi* hot spots") else p
    })
)

save_figure(here("plots", "Fig2.tif"),
            wrap_plots(panels, nrow = 2) &
                theme(legend.key.width = unit(7, "pt"), legend.text = element_text(size = 6.5),
                      legend.title = element_text(size = 8)),
            width = 7.5, height = 5.6)

# S1 Fig
# Hotspot sweep across cell sizes

sweep_panel <- function(grid, col, area, first_row, first_col) {
    hotspot_panel(grid, col, if (first_row) sub(" (", "\n(", targets[[col]], fixed = TRUE) else NULL,
                  base_size = 9, coords = FALSE) +
        labs(y = if (first_col) area else NULL) +
        theme(axis.title.y = element_text(size = 8, angle = 90),
              plot.title = element_text(size = 7.5, hjust = 0.5, lineheight = 0.95))
}

sweep <- list()
for (i in seq_along(GRID_AREAS)) {
    grid <- grids[[area_label(GRID_AREAS[i])]]
    for (j in seq_along(targets)) {
        sweep[[length(sweep) + 1]] <- sweep_panel(
            grid, names(targets)[j], area_pretty(GRID_AREAS[i]), i == 1, j == 1)
    }
}

save_figure(here("plots", "SI", "S1_Fig.tif"),
            wrap_plots(sweep, nrow = length(GRID_AREAS), byrow = TRUE),
            width = 5.6, height = 8.7)

# S4 Fig
# Revision (R1, multiple comparisons): the sweep under both hotspot
# definitions. Dark cells are hotspots under both; light cells are hotspots
# under only one (with FDR as main: uncorrected Gi* > 1.96 hotspots that do not
# survive FDR control).

definition_sweep <- list()
for (i in seq_along(GRID_AREAS)) {
    grid <- grids[[area_label(GRID_AREAS[i])]]
    for (j in seq_along(targets)) {
        col <- names(targets)[j]
        definition_sweep[[length(definition_sweep) + 1]] <-
            definition_panel(grid, col, if (i == 1) sub(" (", "\n(", targets[[col]], fixed = TRUE) else NULL,
                             base_size = 9, coords = FALSE) +
            labs(y = if (j == 1) area_pretty(GRID_AREAS[i]) else NULL) +
            theme(axis.title.y = element_text(size = 8, angle = 90),
                  plot.title = element_text(size = 7.5, hjust = 0.5, lineheight = 0.95))
    }
}

save_figure(here("plots", "SI", "S4_Fig.tif"),
            wrap_plots(definition_sweep, nrow = length(GRID_AREAS), byrow = TRUE),
            width = 5.6, height = 8.7)

# Revision: hotspot counts under both definitions, every setting
# (n_hotspot = main definition, n_hotspot_alt = alternative; see HOTSPOT_MAIN)
hotspot_counts <- do.call(rbind, lapply(GRID_AREAS, function(cell_size) {
    g <- st_drop_geometry(grids[[area_label(cell_size)]])
    do.call(rbind, lapply(names(targets), function(col) data.frame(
        area_km2 = cell_size, target = col,
        n_cells = sum(!is.na(g[[col]])),
        n_hotspot = sum(g[[glue("hotspot_{col}")]]),
        n_hotspot_alt = sum(g[[glue("hotspot_alt_{col}")]])
    )))
}))
hotspot_counts$main_definition <- HOTSPOT_MAIN
write.csv(hotspot_counts, here("out", "hotspot_counts.csv"), row.names = FALSE)

ref_counts <- hotspot_counts[hotspot_counts$area_km2 == REFERENCE_AREA &
                             hotspot_counts$target == "n_family_poly", ]
section(glue("S4 Fig: hotspots under both definitions (main: {HOTSPOT_LABELS[[HOTSPOT_MAIN]]})"))
kv(glue("Hotspots, genealogical polygons, {area_pretty(REFERENCE_AREA)}"),
   glue("{ref_counts$n_hotspot} main, {ref_counts$n_hotspot_alt} alt."),
   glue("{HOTSPOT_LABELS[[HOTSPOT_MAIN]]} / {HOTSPOT_LABELS[[HOTSPOT_ALT]]}"))
kv("Settings with no main hotspots", sum(hotspot_counts$n_hotspot == 0), "of 20")

# Farming age in hotspots vs. rest of the cells

dates_rows <- list()
raw_rows <- list()

for (cell_size in GRID_AREAS) {
    grid <- grids[[area_label(cell_size)]]

    for (col in names(targets)) {
        dated <- dated_cells(grid, col, glue("hotspot_{col}"))
        raw_rows[[glue("{cell_size}_{col}")]] <- data.frame(
            area_km2 = cell_size, target = col,
            farming_age = dated$farming_age, hotspot = dated$hotspot
        )

        row <- wilcoxon_dates(dated, col)
        if (!is.null(row)) {
            row$area_km2 <- cell_size
            dates_rows[[glue("{cell_size}_{col}")]] <- row
        }
    }
}

dates_table <- do.call(rbind, dates_rows)
dates_table <- dates_table[, c("area_km2", "target", "n_dated", "n_hotspot_dated",
                               "median_age_hotspot", "median_age_rest", "p")]
# Revision (R1, multiple comparisons): Holm correction across the 20 settings
dates_table$p_holm <- holm_across_settings(dates_table, p_col = "p", group_cols = character())
dates_table$p_bonferroni <- bonferroni_across_settings(dates_table, p_col = "p", group_cols = character())
write.csv(dates_table, here("out", "farming_age_wilcoxon.csv"), row.names = FALSE)
raw_df <- do.call(rbind, raw_rows)
raw_df$target_label <- factor(unlist(targets[raw_df$target]), levels = unlist(targets))
raw_df$hotspot_label <- factor(ifelse(raw_df$hotspot == 1, "Hot spot", "Rest"), levels = c("Rest", "Hot spot"))
raw_df$area_label <- factor(area_pretty(raw_df$area_km2), levels = area_pretty(GRID_AREAS))

set.seed(42)
p_dates <- ggplot(raw_df, aes(x = hotspot_label, y = farming_age, fill = hotspot_label)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.5, width = 0.6) +
    geom_jitter(width = 0.15, size = 0.9, alpha = 0.6) +
    scale_fill_manual(values = c("Rest" = REST_FILL, "Hot spot" = HOTSPOT_FILL), guide = "none") +
    facet_grid(target_label ~ area_label) +
    labs(x = NULL, y = "Cultivation age (cal BP)") +
    theme_minimal() +
    theme(strip.text.y = element_text(angle = 0, size = 7), strip.text.x = element_text(size = 7),
          axis.text = element_text(size = 6.5), axis.title = element_text(size = 8))

ref_dates <- dates_table[dates_table$area_km2 == REFERENCE_AREA &
                         dates_table$target == "n_family_poly", ]

section(glue("Cultivation age in hotspots, {area_pretty(REFERENCE_AREA)}"))
kv("Dated cells, of which hotspots", glue("{ref_dates$n_dated} / {ref_dates$n_hotspot_dated}"))
kv("Median age in hotspot cells", glue("{round(ref_dates$median_age_hotspot)} cal BP"))
kv("Median age in the rest", glue("{round(ref_dates$median_age_rest)} cal BP"))
kv("Wilcoxon rank-sum", glue("p = {signif(ref_dates$p, 2)}"),
   glue("Holm over 20 settings: {signif(ref_dates$p_holm, 2)}"))
# Revision: descriptive summary over the sweep
kv("Settings with older median in hotspots",
   glue("{sum(dates_table$median_age_hotspot > dates_table$median_age_rest)}/{nrow(dates_table)}"))
kv("Settings with Holm p < 0.05", glue("{sum(dates_table$p_holm < 0.05)}/{nrow(dates_table)}"))

save_figure(here("plots", "SI", "S2_Fig.tif"), p_dates, width = 7.5, height = 6.5)

si_dates <- data.frame(
    `Cell area` = area_pretty(dates_table$area_km2),
    `Richness measure` = unlist(targets[dates_table$target]),
    `n dated` = dates_table$n_dated,
    `n hotspot` = dates_table$n_hotspot_dated,
    `Median hotspot` = round(dates_table$median_age_hotspot),
    `Median rest` = round(dates_table$median_age_rest),
    p = ifelse(dates_table$p >= 0.001,
               formatC(dates_table$p, format = "f", digits = 3),
               formatC(dates_table$p, format = "e", digits = 2)),
    # Revision: Holm-adjusted p across the 20 settings
    `p (Holm)` = format_p(dates_table$p_holm),
    check.names = FALSE
)

s2 <- text_table(si_dates, align = c("l", "l", "r", "r", "r", "r", "r", "r"))

write_pdf(s2, here("out", "S1_Table.pdf"))
item("out/S1_Table.pdf")

# Figure 3
# Genealogical hotspots and farming transition ages

p_richness <- ggplot() +
    land_base() +
    geom_sf(data = grid_ref, aes(fill = n_family_poly), color = CELL_BORDER, linewidth = CELL_BORDER_WIDTH) +
    geom_sf(data = glottography, fill = NA, color = "black", linewidth = 0.25) +
    coastline() +
    richness_scale("Genealogical richness\n(polygons)") +
    map_theme()

date_levels <- c("All dates", "\u2265 5,000 cal BP", "\u2265 8,000 cal BP")

old_dates <- farming_dates[!is.na(farming_dates$AgeCalBP) & farming_dates$AgeCalBP >= 5000, ]
oldest_dates <- farming_dates[!is.na(farming_dates$AgeCalBP) & farming_dates$AgeCalBP >= 8000, ]
farming_dates$date_class <- factor("All dates", levels = date_levels)
old_dates$date_class <- factor("\u2265 5,000 cal BP", levels = date_levels)
oldest_dates$date_class <- factor("\u2265 8,000 cal BP", levels = date_levels)

DATE_FILL <- "white"
DATE_SIZES <- c(0.9, 2.4, 4.0)

p_overlay <- ggplot() +
    land_base() +
    geom_sf(data = grid_ref[grid_ref$hotspot_n_family_poly, ], fill = HOTSPOT_FILL,
            color = CELL_BORDER, linewidth = CELL_BORDER_WIDTH) +
    geom_sf(data = farming_dates, aes(shape = date_class), size = DATE_SIZES[1], color = "grey20") +
    coastline() +
    geom_sf(data = old_dates, aes(shape = date_class, fill = date_class),
            size = DATE_SIZES[2], color = "black", stroke = 0.6) +
    geom_sf(data = oldest_dates, aes(shape = date_class, fill = date_class),
            size = DATE_SIZES[3], color = "black", stroke = 0.6) +
    scale_shape_manual(name = NULL, breaks = date_levels,
                       values = setNames(c(16, 21, 21), date_levels)) +
    scale_fill_manual(name = NULL, breaks = date_levels,
                      values = setNames(c(NA, DATE_FILL, DATE_FILL), date_levels), guide = "none") +
    guides(shape = guide_legend(override.aes = list(
        color = c("grey20", "black", "black"),
        fill = c(NA, DATE_FILL, DATE_FILL),
        size = DATE_SIZES
    ))) +
    map_theme()

section("Figure 3: hotspots and farming dates")
# Revision (R1, minor comment on lines 335-336): exact thresholds and counts
# instead of "roughly the middle and early Holocene". All dates in
# data/c14dates.csv are used (Souza et al. 2025); a cell's farming age is its
# oldest date (farming_age_by_cell).
dated <- !is.na(farming_dates$AgeCalBP)
kv("Farming transition dates", sum(dated),
   glue("{round(min(farming_dates$AgeCalBP[dated]))}-{round(max(farming_dates$AgeCalBP[dated]))} cal BP"))
kv("  >= 5,000 cal BP", nrow(old_dates))
kv("  >= 8,000 cal BP", nrow(oldest_dates))
save_figure(here("plots", "Fig3.tif"),
            (p_richness + p_overlay) &
                theme(legend.key.width = unit(8, "pt"), legend.key.height = unit(14, "pt"),
                      legend.text = element_text(size = 7), legend.title = element_text(size = 8)),
            width = 7.5, height = 5.0)

# S3 Fig
# Alternative homelands against genealogical hotspots

homelands <- read.csv(here("data", "family_homelands.csv"))
homelands <- homelands[order(-homelands$n_languages_sa), ]
has_alt <- !is.na(homelands$alt_lon)

SOURCE_LEVELS <- c("Published", "Alternative", "Minimal distance")

as_points <- function(lon, lat, abbrev, source) {
    st_sf(abbrev = abbrev, source = factor(source, levels = SOURCE_LEVELS),
          geometry = st_geometry(st_transform(
              st_as_sf(data.frame(lon, lat), coords = c("lon", "lat"), crs = 4326),
              st_crs(grid_ref))))
}

published <- as_points(homelands$homeland_lon, homelands$homeland_lat,
                       homelands$abbrev, "Published")
alternative <- as_points(homelands$alt_lon[has_alt], homelands$alt_lat[has_alt],
                         homelands$abbrev[has_alt], "Alternative")
minimal <- as_points(homelands$md_lon, homelands$md_lat,
                     homelands$abbrev, "Minimal distance")

# Families are keyed by abbreviation, expanded in the caption

homeland_pts <- rbind(published, alternative, minimal)
labelled <- homeland_pts
labelled$label <- paste0(labelled$abbrev,
                         c(Published = "", Alternative = "-alt",
                           `Minimal distance` = "-md")[as.character(labelled$source)])

p_homelands <- ggplot() +
    land_base() +
    geom_sf(data = grid_ref[grid_ref$hotspot_n_family_poly, ], fill = HOTSPOT_FILL,
            color = CELL_BORDER, linewidth = CELL_BORDER_WIDTH) +
    coastline() +
    geom_sf(data = homeland_pts, aes(fill = source, shape = source),
            size = 2.6, color = "grey15", stroke = 0.5) +
    ggrepel::geom_text_repel(data = labelled, aes(geometry = geometry, label = label),
                             stat = "sf_coordinates", size = 3, color = "grey10", seed = 42,
                             bg.color = "white", bg.r = 0.16,
                             point.padding = 0.5, box.padding = 0.3, force = 1,
                             max.overlaps = Inf, min.segment.length = 0,
                             segment.color = "grey40", segment.size = 0.3) +
    scale_fill_manual(name = NULL, values = c(Published = "grey15", Alternative = "white",
                                              `Minimal distance` = MD_FILL)) +
    scale_shape_manual(name = NULL, values = c(Published = 21, Alternative = 21,
                                               `Minimal distance` = 24)) +
    map_theme() +
    theme(legend.position = "inside", legend.position.inside = c(0.82, 0.12),
          legend.text = element_text(size = 8),
          legend.background = element_rect(fill = alpha("white", 0.85), color = NA))

section("S3 Fig: family homelands")
kv("Homelands with an alternative", sum(has_alt), paste(homelands$family_name[has_alt], collapse = ", "))
kv("Minimal-distance estimates", nrow(homelands), "md_* columns, R/md_homelands.R")
wrapped(glue("Caption key: {paste(homelands$abbrev, homelands$family_name, \
             sep = ' = ', collapse = '; ')}. Suffix -alt marks the alternative \
             homeland, -md the minimal-distance estimate."))
for (k in seq_len(nrow(homelands)))
    item(format(homelands$family_name[k], width = 18),
         format(glue("n = {homelands$md_n[k]}"), width = 8),
         format(homelands$md_language[k], width = 36),
         glue("{homelands$md_mean_dist_km[k]} km"))
save_figure(here("plots", "SI", "S3_Fig.tif"), p_homelands, width = 6.5, height = 7.5)

# Figure 4
# Family homelands, hotspots and early plant cultivation
#
# Revision: Fig 4 used to be made in QGIS from another project's output,
# with the expansion arrows and site letters drawn by hand
# afterwards. It is now drawn here from this pipeline's hotspots, so it always
# matches Figs 2-3. Checked (2026-12-01): the QGIS version used the same 33
# hotspot cells and the same homeland coordinates. After the Glottography fix
# of 2026-12-02 (R/load_data.R) and the switch to BH-FDR hotspots, there are
# 29 hotspot cells at this resolution.
# The arrows are interpretive ("initial, approximate vectors of expansion", see
# caption); they were digitised from the submitted figure (calibrated on the
# homeland positions, error 1-2 km) into data/fig4_arrows.csv and can be
# edited there. Two TUP arrows mark the later Tupi-Guarani branching.

fig4_arrows <- read.csv(here("data", "fig4_arrows.csv"))
to_grid_crs <- function(lon, lat)
    st_coordinates(st_transform(st_as_sf(data.frame(lon, lat), coords = 1:2, crs = 4326),
                                st_crs(grid_ref)))
arrow_from <- to_grid_crs(fig4_arrows$from_lon, fig4_arrows$from_lat)
arrow_to <- to_grid_crs(fig4_arrows$to_lon, fig4_arrows$to_lat)
fig4_arrows[c("x0", "y0")] <- arrow_from
fig4_arrows[c("x1", "y1")] <- arrow_to

# Homeland labels, placed as in the submitted figure (offsets in km)
FIG4_LABEL_NUDGE <- data.frame(
    abbrev = c("CAR", "TUC", "ARW", "PAN", "QUE", "TUP", "NMJ"),
    dx = c(230, 50, 250, -240, 220, 230, 230),
    dy = c(120, 190, -110, 90, 30, 110, -10))
fig4_homelands <- published
fig4_homelands[c("x", "y")] <- st_coordinates(fig4_homelands)
fig4_homelands <- merge(fig4_homelands, FIG4_LABEL_NUDGE)

# Key sites named in the caption: a) Pena Roja, b) Las Vegas, c) Isla Manechi
FIG4_SITES <- data.frame(
    letter = c("a", "b", "c"),
    site = c("Pe\u00f1a Roja", "Las Vegas (Sites M5A4-67 and OGSE-80)", "Isla Manechi"),
    dx = c(0, -110, 90), dy = c(160, 140, 150))
site_rows <- oldest_dates[match(FIG4_SITES$site, oldest_dates$Site), ]
stopifnot(!anyNA(site_rows$Site))   # the three sites must be among the >= 8,000 cal BP dates
FIG4_SITES[c("x", "y")] <- st_coordinates(site_rows)

# Map frame of the submitted figure (lon -83.6 to -33.2, lat -33.5 to 14.8)
FIG4_XLIM <- c(-8069829, -3199530)
FIG4_YLIM <- c(-4038413, 1869535)

p_fig4 <- ggplot() +
    land_base() +
    geom_sf(data = grid_ref[grid_ref$hotspot_n_family_poly, ],
            aes(fill = "Genealogical hotspot"), color = NA) +
    coastline() +
    geom_segment(data = fig4_arrows, aes(x = x0, y = y0, xend = x1, yend = y1),
                 linewidth = 0.45, color = "black",
                 arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    geom_sf(data = oldest_dates, aes(shape = "Early plant cultivation"),
            size = 2.2, fill = "white", color = "black", stroke = 0.45) +
    geom_sf(data = fig4_homelands, shape = 15, size = 2.6, color = "black") +
    # Labels at fixed positions (force = 0: ggrepel used only for the white
    # halo, as in S3 Fig, so labels stay readable over coastlines and arrows)
    ggrepel::geom_text_repel(data = fig4_homelands,
                             aes(x = x + dx * 1000, y = y + dy * 1000, label = abbrev),
                             size = 3, color = "grey20", bg.color = "white", bg.r = 0.15,
                             force = 0, force_pull = 0, segment.color = NA, seed = 42) +
    ggrepel::geom_text_repel(data = FIG4_SITES,
                             aes(x = x + dx * 1000, y = y + dy * 1000, label = letter),
                             size = 3, color = "grey20", bg.color = "white", bg.r = 0.15,
                             force = 0, force_pull = 0, segment.color = NA, seed = 42) +
    scale_fill_manual(name = NULL, values = c(`Genealogical hotspot` = HOTSPOT_LIGHT_FILL)) +
    # Revision (R1, terminology; new title): "Early farming" -> "Early plant
    # cultivation"
    scale_shape_manual(name = NULL, values = c(`Early plant cultivation` = 22)) +
    coord_sf(xlim = FIG4_XLIM, ylim = FIG4_YLIM, expand = FALSE) +
    map_theme() +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1), legend.spacing.y = unit(0, "pt"),
          legend.text = element_text(size = 9),
          legend.background = element_rect(fill = alpha("white", 0.85), color = NA),
          panel.border = element_rect(fill = NA, color = "grey20", linewidth = 0.4))

section("Figure 4: homelands, hotspots and early plant cultivation")
kv("Expansion arrows", nrow(fig4_arrows), "data/fig4_arrows.csv")
kv("Early cultivation dates shown", nrow(oldest_dates), ">= 8,000 cal BP")
save_figure(here("plots", "Fig4.tif"), p_fig4, width = 5.5, height = 6.3)

# Autologistic regression
#
# Revision (R1, point 2): the plain logistic model is no longer reported. Its
# residuals are strongly spatially autocorrelated, so its standard errors are
# too small. That residual Moran's I is kept as the justification for the
# spatial models. The models are now:
#   - autologistic regression (this section), Holm-corrected;
#   - spatial GLMM with a Matern random field (next section), the main spatial model;
#   - GWR (SI, exploratory).
# Replaces the old "Logistic and autologistic regression" section.

section("Autologistic regression")

polygon_targets <- names(targets)[grepl("_poly$", names(targets))]

fits <- list()

for (cell_size in GRID_AREAS) {
    grid <- grids[[area_label(cell_size)]]

    for (col in names(targets)) {
        res <- fit_autologistic(grid, col)
        fits[[glue("{cell_size}_{col}")]] <- list(
            res = res, cell_size = cell_size, area = area_pretty(cell_size),
            target = col, label = targets[[col]]
        )

        kv(glue("{area_pretty(cell_size)}, {targets[[col]]}"),
           glue("{format(res$n, width = 3)} cells, {format(res$n_hotspot, width = 2)} hot"),
           if (res$estimator == "Firth") "Firth" else "")
        for (w in res$warnings) item("! ", w)
    }
}

# Revision (R1, multiple comparisons): one coefficient table for all 20 fits,
# with both Holm corrections (see R/modeling.R). The across-settings correction
# is the one reported in the tables.
autologistic_coefs <- do.call(rbind, lapply(fits, function(f)
    coef_rows(f$res, f$target, f$cell_size)))
rownames(autologistic_coefs) <- NULL
autologistic_coefs$p_holm_settings <- holm_across_settings(autologistic_coefs)
autologistic_coefs$p_holm_model <- holm_within_model(autologistic_coefs)
# Reviewer 1 named Bonferroni: written to the CSV for the response letter, not to the tables
autologistic_coefs$p_bonferroni_settings <- bonferroni_across_settings(autologistic_coefs)
write.csv(autologistic_coefs, here("out", "autologistic_coefficients.csv"), row.names = FALSE)

section("Autologistic terms with p < 0.05, of 20 settings")
for (t in c(COVARIATES, "autocov")) {
    x <- autologistic_coefs[autologistic_coefs$term == t, ]
    kv(TERM_LABELS[[t]], glue("{sum(x$p_value < 0.05)} raw"),
       glue("{sum(x$p_holm_settings < 0.05)} Holm, {sum(x$p_bonferroni_settings < 0.05)} Bonferroni, ",
            "min p = {signif(min(x$p_value), 2)}"))
}
kv("Firth refits", sum(vapply(fits, function(f) f$res$estimator == "Firth", logical(1))), "of 20")

# Spatial GLMM
#
# Revision (R1, point 2): new section, see R/spatial_glmm.R. Same cells and
# covariates as the autologistic model, with a Matern field in place of the
# neighbour term.

section("Spatial GLMM (INLA SPDE)")

glmm_frame <- function(fit, cell_size, col, hotspot_def = "main") {
    if (is.null(fit$rows)) return(NULL)
    data.frame(target = col, area_km2 = cell_size, hotspot_def = hotspot_def,
               n = fit$n, n_hotspot = fit$n_hotspot, fit$rows,
               inla_warning = length(fit$warnings) > 0)
}

glmms <- list()
for (cell_size in GRID_AREAS) {
    grid <- grids[[area_label(cell_size)]]
    for (col in names(targets)) {
        fit <- fit_spatial_glmm(grid, col)
        glmms[[glue("{cell_size}_{col}")]] <- fit
        fa <- fit$rows[fit$rows$term == "farming_age", ]
        kv(glue("{area_pretty(cell_size)}, {targets[[col]]}"),
           if (is.null(fa)) "failed" else
               glue("{format_num(fa$mean)} [{format_num(fa$lower)}, {format_num(fa$upper)}]"),
           if (is.null(fa)) "" else
               glue("P(b > 0) = {format_num(fa$p_positive)}{if (length(fit$warnings)) ', INLA warning' else ''}"))
    }
}

glmm_coefs <- do.call(rbind, Map(function(fit, key) {
    parts <- strsplit(key, "_", fixed = TRUE)[[1]]
    glmm_frame(fit, as.numeric(parts[1]), paste(parts[-1], collapse = "_"))
}, glmms, names(glmms)))
rownames(glmm_coefs) <- NULL
write.csv(glmm_coefs, here("out", "spatial_glmm_coefficients.csv"), row.names = FALSE)

section("Spatial GLMM: 95% credible intervals excluding zero, of 20 settings")
for (t in COVARIATES) {
    x <- glmm_coefs[glmm_coefs$term == t, ]
    kv(TERM_LABELS[[t]], sum(x$excludes_zero),
       glue("P(b > 0) {format_num(min(x$p_positive))}-{format_num(max(x$p_positive))}"))
}
kv("Fits with INLA warnings", sum(vapply(glmms, function(f) length(f$warnings) > 0, logical(1))), "of 20")

# Revision: prior and mesh sensitivity of the spatial GLMM, primary dataset
# (polygons) at the reference cell area. One setting changed at a time, see
# SPDE_SENSITIVITY in R/spatial_glmm.R.

section(glue("Spatial GLMM sensitivity, polygons, {area_pretty(REFERENCE_AREA)}"))

glmm_sensitivity <- do.call(rbind, lapply(polygon_targets, function(col) {
    do.call(rbind, lapply(SPDE_SENSITIVITY, function(settings) {
        fit <- fit_spatial_glmm(grid_ref, col, settings = settings)
        rows <- glmm_frame(fit, REFERENCE_AREA, col)
        if (is.null(rows)) return(NULL)
        rows$variant <- settings$label
        fa <- rows[rows$term == "farming_age", ]
        kv(format(substr(settings$label, 1, 36)),
           glue("{format_num(fa$mean)} [{format_num(fa$lower)}, {format_num(fa$upper)}]"),
           targets[[col]])
        rows
    }))
}))
write.csv(glmm_sensitivity, here("out", "spatial_glmm_sensitivity.csv"), row.names = FALSE)

# GWR (SI)
#
# Revision (R1, point 2): new section, see R/gwr.R. Exploratory, all 20 settings.

section("Logistic GWR (SI, exploratory)")

gwr_summary <- list()
gwr_local <- list()
for (cell_size in GRID_AREAS) {
    grid <- grids[[area_label(cell_size)]]
    for (col in names(targets)) {
        fit <- fit_gwr(grid, col)
        if (is.null(fit$summary)) {
            kv(glue("{area_pretty(cell_size)}, {targets[[col]]}"), "failed", fit$error)
            gwr_summary[[length(gwr_summary) + 1]] <- data.frame(
                area_km2 = cell_size, target = col, n = fit$n, n_hotspot = fit$n_hotspot,
                error = fit$error)
            next
        }
        s <- fit$summary
        kv(glue("{area_pretty(cell_size)}, {targets[[col]]}"),
           glue("bw {s$bandwidth_pct}%"),
           glue("farming sig. {s$farming_sig_naive} naive / {s$farming_sig_bonferroni} Bonf.; ",
                "seasonality {s$bio_15_sig_naive} / {s$bio_15_sig_bonferroni}"))
        gwr_summary[[length(gwr_summary) + 1]] <- data.frame(
            area_km2 = cell_size, target = col, s, error = NA_character_)
        gwr_local[[length(gwr_local) + 1]] <- data.frame(
            area_km2 = cell_size, target = col, fit$local)
    }
}
# rbind tolerant of the failed rows, which lack the summary columns
bind_rows_fill <- function(rows) {
    cols <- unique(unlist(lapply(rows, names)))
    do.call(rbind, lapply(rows, function(r) {
        r[setdiff(cols, names(r))] <- NA
        r[cols]
    }))
}
gwr_summary <- bind_rows_fill(gwr_summary)
write.csv(gwr_summary, here("out", "gwr_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, gwr_local), here("out", "gwr_local_estimates.csv"), row.names = FALSE)

# Drainage density: definition check and channel-threshold sensitivity
#
# Revision (R1, point 1, drainage density). The reviewer argued that dividing
# river length by cell area is redundant on an equal-area grid, and asked what
# counts as a mapped river (Strahler order or catchment cutoff).
#   (a) The divisor is the cell's LAND area, which varies for coastal cells.
#       Here we report how many cells are partly sea, and how well land-area
#       density correlates with length / full cell area (= density x land share).
#   (b) Channels are MERIT Hydro-Vector, constant drainage-density network. As
#       a sensitivity check, the models are refitted with density computed
#       from channels of Strahler order >= 2 and >= 3 only (all 20 settings).

section("Drainage density")

drainage_check <- do.call(rbind, lapply(GRID_AREAS, function(cell_size) {
    g <- st_drop_geometry(grids[[area_label(cell_size)]])
    per_cell_area <- g$river_density * g$overlap   # length / full cell area
    data.frame(area_km2 = cell_size, n_cells = nrow(g),
               n_partly_sea = sum(g$overlap < 0.95),
               cor_land_vs_cell_area = cor(g$river_density, per_cell_area),
               cor_all_vs_order2 = cor(g$river_density, g$river_density_order2),
               cor_all_vs_order3 = cor(g$river_density, g$river_density_order3))
}))
write.csv(drainage_check, here("out", "drainage_density_check.csv"), row.names = FALSE)
for (k in seq_len(nrow(drainage_check))) {
    d <- drainage_check[k, ]
    kv(area_pretty(d$area_km2), glue("{d$n_partly_sea}/{d$n_cells} < 95% land"),
       glue("r(land, cell area) = {r2(d$cor_land_vs_cell_area)}; ",
            "r(all, order>=2) = {r2(d$cor_all_vs_order2)}, r(all, order>=3) = {r2(d$cor_all_vs_order3)}"))
}

# Refit with the alternative channel definitions. The grid copy gets the
# alternative density in the river_density column, so the model code is unchanged.
drainage_rows <- list()
for (min_order in c(1, RIVER_MIN_ORDERS)) {
    for (cell_size in GRID_AREAS) {
        grid <- grids[[area_label(cell_size)]]
        if (min_order > 1) grid$river_density <- grid[[glue("river_density_order{min_order}")]]
        for (col in names(targets)) {
            co <- if (min_order == 1) {
                autologistic_coefs[autologistic_coefs$area_km2 == cell_size &
                                   autologistic_coefs$target == col, ]   # main fits, reuse
            } else coef_rows(fit_autologistic(grid, col), col, cell_size)
            gm <- if (min_order == 1) glmms[[glue("{cell_size}_{col}")]] else fit_spatial_glmm(grid, col)
            for (t in c("river_density", "farming_age")) {
                gr <- gm$rows[gm$rows$term == t, ]
                drainage_rows[[length(drainage_rows) + 1]] <- data.frame(
                    min_order = min_order, area_km2 = cell_size, target = col, term = t,
                    estimator = co$estimator[1],
                    estimate = co$estimate[co$term == t], p_value = co$p_value[co$term == t],
                    glmm_mean = if (nrow(gr)) gr$mean else NA,
                    glmm_lower = if (nrow(gr)) gr$lower else NA,
                    glmm_upper = if (nrow(gr)) gr$upper else NA)
            }
        }
    }
}
drainage_sens <- do.call(rbind, drainage_rows)
# Holm across the 20 settings, per term and channel definition
drainage_sens$p_holm_settings <- holm_across_settings(drainage_sens, group_cols = c("term", "min_order"))
write.csv(drainage_sens, here("out", "drainage_density_sensitivity.csv"), row.names = FALSE)

for (min_order in c(1, RIVER_MIN_ORDERS)) for (t in c("river_density", "farming_age")) {
    x <- drainage_sens[drainage_sens$min_order == min_order & drainage_sens$term == t, ]
    kv(glue("Order >= {min_order}: {TERM_LABELS[[t]]}"),
       glue("{sum(x$p_holm_settings < 0.05)} Holm"),
       glue("GLMM CrI excl. 0: {sum(x$glmm_lower > 0 | x$glmm_upper < 0, na.rm = TRUE)} of {nrow(x)}"))
}

# Alternative hotspot definition: sensitivity check
#
# Revision (R1, multiple comparisons): new section. Reruns the Wilcoxon
# comparison, the autologistic model and the spatial GLMM with the alternative
# hotspot set (and its own neighbour term), with the same Holm corrections.
# Since 2026-12-02 the main set is BH-FDR and the alternative is the
# uncorrected Gi* > 1.96 set of the original submission (HOTSPOT_MAIN).
# Fits with fewer than MIN_FIT_CELLS alternative hotspots among dated cells are skipped.

section(glue("Sensitivity check: {HOTSPOT_LABELS[[HOTSPOT_ALT]]} hotspots"))

alt_rows <- list()
alt_coefs <- list()
for (cell_size in GRID_AREAS) {
    grid <- grids[[area_label(cell_size)]]
    for (col in names(targets)) {
        hot_col <- glue("hotspot_alt_{col}")
        dated <- dated_cells(grid, col, hot_col)
        wt <- wilcoxon_dates(dated, col)
        row <- data.frame(area_km2 = cell_size, target = col,
                          n_dated = nrow(dated), n_hotspot_dated = sum(dated$hotspot),
                          median_age_hotspot = if (is.null(wt)) NA else wt$median_age_hotspot,
                          median_age_rest = if (is.null(wt)) NA else wt$median_age_rest,
                          wilcoxon_p = if (is.null(wt)) NA else wt$p,
                          estimator = NA, farming_beta = NA, farming_p = NA,
                          glmm_mean = NA, glmm_lower = NA, glmm_upper = NA, glmm_p_positive = NA,
                          glmm_warning = NA)

        if (sum(dated$hotspot) >= MIN_FIT_CELLS) {
            res <- fit_autologistic(grid, col, hotspot_col = hot_col,
                                    autocov_col = glue("autocov_alt_{col}"))
            co <- coef_rows(res, col, cell_size)
            alt_coefs[[length(alt_coefs) + 1]] <- co
            row$estimator <- res$estimator
            row$farming_beta <- co$estimate[co$term == "farming_age"]
            row$farming_p <- co$p_value[co$term == "farming_age"]

            g <- fit_spatial_glmm(grid, col, hotspot_col = hot_col)
            fa <- g$rows[g$rows$term == "farming_age", ]
            if (!is.null(fa)) {
                row[c("glmm_mean", "glmm_lower", "glmm_upper", "glmm_p_positive")] <-
                    fa[c("mean", "lower", "upper", "p_positive")]
                row$glmm_warning <- length(g$warnings) > 0
            }
        }
        alt_rows[[length(alt_rows) + 1]] <- row
    }
}
alt_table <- do.call(rbind, alt_rows)
alt_table$wilcoxon_p_holm <- holm_across_settings(alt_table, p_col = "wilcoxon_p", group_cols = character())
alt_table$farming_p_holm <- holm_across_settings(alt_table, p_col = "farming_p", group_cols = character())
alt_coefs <- do.call(rbind, alt_coefs)
alt_coefs$p_holm_settings <- holm_across_settings(alt_coefs)
alt_coefs$p_bonferroni_settings <- bonferroni_across_settings(alt_coefs)
write.csv(alt_table, here("out", "hotspot_definition_sensitivity.csv"), row.names = FALSE)
write.csv(alt_coefs, here("out", "alt_hotspots_autologistic_coefficients.csv"), row.names = FALSE)

alt_ref <- alt_table[alt_table$area_km2 == REFERENCE_AREA & alt_table$target == "n_family_poly", ]
kv("Older median in alternative hotspots",
   glue("{sum(alt_table$median_age_hotspot > alt_table$median_age_rest, na.rm = TRUE)}/{sum(!is.na(alt_table$median_age_hotspot))}"))
kv("Wilcoxon, Holm p < 0.05", sum(alt_table$wilcoxon_p_holm < 0.05, na.rm = TRUE))
for (t in c(COVARIATES, "autocov")) {
    x <- alt_coefs[alt_coefs$term == t, ]
    kv(glue("Holm p < 0.05: {TERM_LABELS[[t]]}"), sum(x$p_holm_settings < 0.05),
       glue("of {nrow(x)} autologistic fits"))
}
kv("GLMM farming intervals excluding zero",
   sum(alt_table$glmm_lower > 0 | alt_table$glmm_upper < 0, na.rm = TRUE))
kv(glue("Reference: GLMM farming age"),
   glue("{format_num(alt_ref$glmm_mean)} [{format_num(alt_ref$glmm_lower)}, {format_num(alt_ref$glmm_upper)}]"),
   glue("P(b > 0) = {format_num(alt_ref$glmm_p_positive)}"))

# Tables 1 and 2: unified results tables
#
# Revision (R1, point 4): replaces the old Tables 1 and 2 (full model output at
# the reference cell area only; that output is still in S1 Text). Rows =
# covariates grouped by richness measure, columns = the five cell areas.
#   Table 1: autologistic regression, polygons (primary dataset).
#   Table 2: spatial GLMM, polygons.
# The same two tables for points (cross-check dataset) form S3 Table.
# SI numbering: S2 Table is the alternative homelands table of the original
# submission (data/family_homelands.csv), so the revision's new tables are S3-S7.

areas <- GRID_AREAS
richness_groups <- function(dataset) {
    if (dataset == "polygons") c(n_family_poly = "Genealogical richness",
                                 n_language_poly = "Language richness")
    else c(n_family = "Genealogical richness", n_language = "Language richness")
}

# Autologistic entry: standardised coefficient (Holm p across settings);
# "*" marks a Firth refit
autologistic_cells <- autologistic_coefs[autologistic_coefs$term != "(Intercept)", ]
autologistic_cells$cell <- paste0(
    format_num(autologistic_cells$estimate), " (", format_p(autologistic_cells$p_holm_settings), ")",
    ifelse(autologistic_cells$estimator == "Firth", "*", ""))

# GLMM entry: posterior mean [95% CrI]; "*" marks a fit with an INLA warning
glmm_cells <- glmm_coefs[glmm_coefs$term != "Intercept", ]
glmm_cells$cell <- paste0(format_num(glmm_cells$mean), " [", format_num(glmm_cells$lower), ", ",
                          format_num(glmm_cells$upper), "]",
                          ifelse(glmm_cells$inla_warning, "*", ""))

count_cells <- function(df) {
    x <- unique(df[c("target", "area_km2", "n", "n_hotspot")])
    x$cell <- glue("{x$n} ({x$n_hotspot})")
    x
}

TABLE_NOTES <- list(
    autologistic = c(
        "Entries: standardised coefficient (Holm-adjusted p). Holm correction per term",
        "across the 20 settings (5 cell areas x 2 richness measures x 2 datasets).",
        "Covariates standardised within each fit; the neighbour term is the share of",
        "neighbouring cells that are hotspots. * Firth bias-reduced fit (separation under ML).",
        glue("Hotspots: {HOTSPOT_LABELS[[HOTSPOT_MAIN]]} (Getis-Ord Gi*).")),
    glmm = c(
        "Entries: posterior mean [95% credible interval], standardised covariates.",
        "Bernoulli GLMM with a Matern spatial random field (INLA, SPDE).",
        "* INLA returned an R warning for this fit (see S1 Text).",
        glue("Hotspots: {HOTSPOT_LABELS[[HOTSPOT_MAIN]]} (Getis-Ord Gi*)."))
)

make_table <- function(cells, counts, dataset, terms, title, notes) {
    tab <- unified_table(cells, counts, richness_groups(dataset), terms, areas)
    list(df = tab, lines = c(title, "", text_table(tab, align = c("l", rep("r", length(areas)))),
                             "", notes))
}

tables <- list(
    table_1 = make_table(autologistic_cells, count_cells(autologistic_coefs), "polygons",
                         c(COVARIATES, "autocov"),
                         "Table 1. Autologistic regression, polygons (primary dataset)",
                         TABLE_NOTES$autologistic),
    table_2 = make_table(glmm_cells, count_cells(glmm_coefs), "polygons", COVARIATES,
                         "Table 2. Spatial GLMM, polygons (primary dataset)",
                         TABLE_NOTES$glmm),
    s3_auto = make_table(autologistic_cells, count_cells(autologistic_coefs), "points",
                         c(COVARIATES, "autocov"),
                         "S3 Table (a). Autologistic regression, points (cross-check dataset)",
                         TABLE_NOTES$autologistic),
    s3_glmm = make_table(glmm_cells, count_cells(glmm_coefs), "points", COVARIATES,
                         "S3 Table (b). Spatial GLMM, points (cross-check dataset)",
                         TABLE_NOTES$glmm)
)

for (nm in c("table_1", "table_2")) {
    writeLines(tables[[nm]]$lines, here("out", glue("{nm}.txt")))
    write.csv(tables[[nm]]$df, here("out", glue("{nm}.csv")), row.names = FALSE)
}
write_pdf(c(tables$s3_auto$lines, "", "", tables$s3_glmm$lines), here("out", "S3_Table.pdf"))

# S4 Table: spatial GLMM sensitivity (revision)

sens_cells <- glmm_sensitivity[glmm_sensitivity$term %in% c("farming_age", "bio_15"), ]
sens_wide <- do.call(rbind, lapply(unique(sens_cells$variant), function(v) {
    x <- sens_cells[sens_cells$variant == v, ]
    entry <- function(col, t) {
        r <- x[x$target == col & x$term == t, ]
        if (!nrow(r)) return("-")
        paste0(format_num(r$mean), " [", format_num(r$lower), ", ", format_num(r$upper), "]",
               if (r$inla_warning) "*" else "")
    }
    data.frame(Variant = v,
               `Gen.: cultivation age` = entry("n_family_poly", "farming_age"),
               `Gen.: seasonality` = entry("n_family_poly", "bio_15"),
               `Lang.: cultivation age` = entry("n_language_poly", "farming_age"),
               `Lang.: seasonality` = entry("n_language_poly", "bio_15"),
               `Range (km), gen.` = round(x$range_km[x$target == "n_family_poly"][1]),
               check.names = FALSE)
}))
write_pdf(c(glue("S4 Table. Spatial GLMM sensitivity to priors, mesh and approximation"),
            glue("Polygons, {area_pretty(REFERENCE_AREA)}. Posterior mean [95% CrI], standardised covariates."),
            "One setting changed at a time from the default (first row). * INLA warning.", "",
            text_table(sens_wide, align = c("l", rep("r", 5)))),
          here("out", "S4_Table.pdf"))

# S5 Table: GWR summary (revision)

gwr_si <- data.frame(
    `Cell area` = area_pretty(gwr_summary$area_km2),
    `Richness measure` = unlist(targets[gwr_summary$target]),
    `n (hot)` = glue("{gwr_summary$n} ({gwr_summary$n_hotspot})"),
    `Bandwidth` = ifelse(is.na(gwr_summary$bandwidth_pct), "failed",
                         paste0(gwr_summary$bandwidth_pct, "%")),
    `AICc GWR` = ifelse(is.na(gwr_summary$aicc_gwr), "-", format_num(gwr_summary$aicc_gwr, 1)),
    `AIC global` = ifelse(is.na(gwr_summary$aic_global), "-", format_num(gwr_summary$aic_global, 1)),
    `Age b>0` = ifelse(is.na(gwr_summary$farming_positive), "-", gwr_summary$farming_positive),
    `Age sig.` = ifelse(is.na(gwr_summary$farming_sig_naive), "-",
                        glue("{gwr_summary$farming_sig_naive}/{gwr_summary$farming_sig_bonferroni}")),
    `Seas. sig.` = ifelse(is.na(gwr_summary$bio_15_sig_naive), "-",
                          glue("{gwr_summary$bio_15_sig_naive}/{gwr_summary$bio_15_sig_bonferroni}")),
    `Max |t|` = ifelse(is.na(gwr_summary$max_abs_t), "-", format_num(gwr_summary$max_abs_t)),
    check.names = FALSE
)
write_pdf(c("S5 Table. Logistic GWR (adaptive bisquare kernel, AICc bandwidth)",
            "Bandwidth: share of cells in each local fit. Age b>0: local fits with a positive",
            "cultivation-age coefficient. sig.: local fits with |t| > 1.96 (naive) / Bonferroni",
            "p < 0.05/n. AICc of the GWR vs AIC of the global logistic model.", "",
            text_table(gwr_si, align = c("l", "l", rep("r", 8)))),
          here("out", "S5_Table.pdf"))

# S6 Table: hotspot-definition sensitivity (revision)

alt_si <- data.frame(
    `Cell area` = area_pretty(alt_table$area_km2),
    `Richness measure` = unlist(targets[alt_table$target]),
    `Hot (main/alt.)` = glue("{hotspot_counts$n_hotspot}/{hotspot_counts$n_hotspot_alt}")[
        match(paste(alt_table$area_km2, alt_table$target),
              paste(hotspot_counts$area_km2, hotspot_counts$target))],
    `Median hot` = ifelse(is.na(alt_table$median_age_hotspot), "-", round(alt_table$median_age_hotspot)),
    `Median rest` = ifelse(is.na(alt_table$median_age_rest), "-", round(alt_table$median_age_rest)),
    `Wilcoxon (Holm)` = ifelse(is.na(alt_table$wilcoxon_p_holm), "-", format_p(alt_table$wilcoxon_p_holm)),
    `Auto. age (Holm)` = ifelse(is.na(alt_table$farming_beta), "-",
                                paste0(format_num(alt_table$farming_beta), " (",
                                       format_p(alt_table$farming_p_holm), ")",
                                       ifelse(alt_table$estimator == "Firth", "*", ""))),
    `GLMM age` = ifelse(is.na(alt_table$glmm_mean), "-",
                        paste0(format_num(alt_table$glmm_mean), " [", format_num(alt_table$glmm_lower),
                               ", ", format_num(alt_table$glmm_upper), "]",
                               ifelse(alt_table$glmm_warning %in% TRUE, "+", ""))),
    check.names = FALSE
)
write_pdf(c(glue("S6 Table. Sensitivity check: results with {HOTSPOT_LABELS[[HOTSPOT_ALT]]} hotspots"),
            glue("instead of the main {HOTSPOT_LABELS[[HOTSPOT_MAIN]]} hotspots (BH-FDR: Benjamini-Hochberg"),
            "on one-sided Gi* p-values, within each grid). Wilcoxon and autologistic p-values",
            "Holm-corrected across the 20 settings. Auto. age: standardised coefficient",
            "(* Firth fit). GLMM age: posterior mean [95% CrI] (+ INLA warning).",
            "Hot: hotspot cells among all cells; medians and models use dated cells only.", "",
            text_table(alt_si, align = c("l", "l", rep("r", 6)))),
          here("out", "S6_Table.pdf"))

# S7 Table: drainage density channel definition (revision)

drain_entry <- function(min_order, cell_size, col) {
    r <- drainage_sens[drainage_sens$min_order == min_order & drainage_sens$area_km2 == cell_size &
                       drainage_sens$target == col & drainage_sens$term == "river_density", ]
    c(paste0(format_num(r$estimate), " (", format_p(r$p_holm_settings), ")",
             ifelse(r$estimator == "Firth", "*", "")),
      paste0(format_num(r$glmm_mean), " [", format_num(r$glmm_lower), ", ",
             format_num(r$glmm_upper), "]"))
}
drain_si <- do.call(rbind, lapply(GRID_AREAS, function(cell_size) {
    do.call(rbind, lapply(polygon_targets, function(col) {
        e <- lapply(c(1, RIVER_MIN_ORDERS), drain_entry, cell_size = cell_size, col = col)
        data.frame(`Cell area` = area_pretty(cell_size), `Richness` = sub(" (polygons)", "", targets[[col]], fixed = TRUE),
                   `Auto. all` = e[[1]][1], `Auto. >=2` = e[[2]][1], `Auto. >=3` = e[[3]][1],
                   `GLMM all` = e[[1]][2], `GLMM >=2` = e[[2]][2], `GLMM >=3` = e[[3]][2],
                   check.names = FALSE)
    }))
}))
write_pdf(c("S7 Table. Drainage density coefficient under three channel definitions, polygons.",
            "Channels from MERIT Hydro-Vector (constant drainage-density network): all channels",
            "(main covariate), or Strahler order >= 2 or >= 3 only. Density = channel length /",
            "land area of the cell. Auto.: autologistic standardised coefficient (Holm p across",
            "20 settings; * Firth fit). GLMM: posterior mean [95% CrI].", "",
            text_table(drain_si, align = c("l", "l", rep("r", 6))), "",
            "Partly-sea cells (< 95% land) and correlations: out/drainage_density_check.csv"),
          here("out", "S7_Table.pdf"))

# S1 Text: every fit in full
# Revision: autologistic (with Holm p) and spatial GLMM per setting; no plain model

si <- list()
for (cell_size in GRID_AREAS) {
    area_fits <- Filter(function(f) f$cell_size == cell_size, fits)
    si <- c(si, unlist(lapply(area_fits, function(f) {
        holm <- autologistic_coefs[autologistic_coefs$target == f$target &
                                   autologistic_coefs$area_km2 == f$cell_size &
                                   autologistic_coefs$term != "(Intercept)", ]
        fit_block(f$res, f$area, f$label, holm = holm,
                  glmm = glmms[[glue("{f$cell_size}_{f$target}")]])
    })))
}

write_pdf(si, here("out", "S1_Text.pdf"))

for (nm in c("table_1", "table_2")) {
    section(sub("table_", "Table ", nm))
    cat(tables[[nm]]$lines, sep = "\n")
}

section("Output")
kv("Tables", "table_1, table_2 (.txt, .csv)", "out/")
kv("Supporting tables", "S1_Table.pdf ... S7_Table.pdf", "out/")
kv("S1 Text", "S1_Text.pdf", "out/")
kv("Figures", glue("{length(list.files(here('plots'), pattern = '[.]tif$', recursive = TRUE))} files"), "plots/")
