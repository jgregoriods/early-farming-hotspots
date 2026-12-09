# Early plant cultivation and hotspots of linguistic diversity in South America

Analysis code for Gregorio de Souza, Ruiz-Pérez & van Gijn, *Early Plant Cultivation
and Hotspots of Linguistic Diversity in South America* (submitted to PLOS ONE).

Archived on Zenodo: <https://doi.org/10.5281/zenodo.22690786> (all versions).

## Running it

Requires R (tested with R 4.6.2) and:

```r
install.packages(c("sf", "terra", "spdep", "ggplot2", "patchwork",
                   "glue", "here", "readr", "ggrepel", "RColorBrewer",
                   "brglm2", "adespatial"))
```

Then, from the repository root:

```sh
Rscript main.R
```

This takes about a minute, using the per-cell covariates cached in `grids.rds`
(see `data/PROVENANCE.md` to rebuild them from the original rasters and river
network). It writes:

| Output | Contents |
|---|---|
| `plots/Fig1.tif` … `Fig4.tif` | Main figures (Fig 4 arrows: `data/fig4_arrows.csv`) |
| `plots/SI/S1_Fig.tif` … `S3_Fig.tif` | Supporting figures |
| `out/table_1.txt`, `.csv` | Table 1: autologistic regression, polygons, all cell areas (Holm-adjusted p) |
| `out/S1_Text.pdf` | S1 Text: every autologistic fit in full (with Holm p), all 20 settings |
| `out/S1_Table.pdf` | S1 Table: cultivation antiquity in hotspots vs. other cells (Wilcoxon rank-sum and spatial randomization test, Holm-adjusted p) |
| `data/family_homelands.csv` | S2 Table: alternative locations of language family homelands (submitted as `S2_Table.csv`). Its `md_*` columns (minimal-distance homelands) are computed by `Rscript R/md_homelands.R` |
| `out/S3_Table.pdf`, `.csv` | S3 Table: Table 1 for the points dataset (cross-check) |
| `out/S4_Table.pdf` | S4 Table: drainage density under three channel definitions (all channels, Strahler order ≥ 2, ≥ 3) |
| `out/*.csv` | Source coverage and agreement, richness correlations, hotspot counts, and the full coefficient tables behind every table above (`autologistic_coefficients.csv` also gives Bonferroni-adjusted p-values) |

## Statistical choices

- **Grids:** equal-area hexagons (EASE-Grid 2.0, EPSG:6933) of 25,000, 50,000,
  100,000 (reference), 175,000 and 250,000 km²; cells with at least 10% land.
- **Richness:** genealogical (families, each isolate counting as one) and
  language richness, from Glottography range polygons (primary dataset) and
  Glottolog point locations (cross-check).
- **Hotspots** are cells whose one-sided Getis-Ord Gi* p-value survives
  Benjamini–Hochberg FDR control (q < 0.05) within each grid.
- **Cultivation antiquity** of a cell is its oldest radiocarbon date for the
  transition to plant cultivation; only cells with a date are modeled.
- **Multiple testing:** p-values are Holm-adjusted per term across the 20
  settings (5 cell areas × 2 richness measures × 2 datasets).
- **Model:** autologistic regression, with the proportion of a cell's
  neighbors that are hotspots as the neighbor term. A non-spatial logistic fit
  is used only for its residual Moran's I. Separated fits are refitted with
  Firth's bias-reduced logistic regression (brglm2).
- Covariates are standardized within each fit; the neighbor term is left on its
  0–1 scale.
- Hotspot and non-hotspot cells are also compared with a two-sided Wilcoxon
  rank-sum test of cultivation antiquity and, to allow for spatial dependence,
  against 999 Moran spectral randomizations of cultivation antiquity that
  preserve its spatial autocorrelation (Wagner & Dray 2015). Both are
  Holm-adjusted across the 20 settings.
- **Drainage density** is channel length over the cell's land area, from the
  MERIT Hydro-Vector network with a constant channel-initiation threshold (all
  Strahler orders).
  `grids.rds` also caches densities for Strahler order ≥ 2 and ≥ 3, used in a
  sensitivity check (S4 Table).

## Data

See `data/PROVENANCE.md` for the source and license of every input.

## License

The code is MIT licensed (see `LICENSE`). The data are third-party and keep
their own licenses, recorded in `data/PROVENANCE.md`. Please cite the original
sources and this repository in case of reuse.
