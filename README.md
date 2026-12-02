# Early plant cultivation and hotspots of linguistic diversity in South America

Analysis code for Gregorio de Souza, Ruiz-Pérez & van Gijn, *Early Plant Cultivation
and Hotspots of Linguistic Diversity in South America*.

## Running it

Requires R (developed under 4.6.1) and:

```r
install.packages(c("sf", "terra", "spdep", "ggplot2", "patchwork",
                   "glue", "here", "ggrepel", "RColorBrewer",
                   "brglm2", "GWmodel", "sp", "fmesher"))
```

plus INLA, which is not on CRAN (developed with INLA 25.10.19):

```r
install.packages("INLA", repos = c(getOption("repos"),
                 INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

Then, from the repository root:

```sh
Rscript main.R
```

Writes:

| Output | Contents |
|---|---|
| `plots/Fig1.tif` … `Fig4.tif` | Main figures (Fig 4 arrows: `data/fig4_arrows.csv`) |
| `plots/SI/S1_Fig.tif` … `S4_Fig.tif` | Supporting figures (S4: hotspot sweep under both hotspot definitions) |
| `out/table_1.txt`, `.csv` | Table 1: autologistic regression, polygons, all cell areas (Holm-adjusted p) |
| `out/table_2.txt`, `.csv` | Table 2: spatial GLMM (INLA SPDE), polygons, all cell areas |
| `out/S1_Text.pdf` | S1 Text: every fit in full (autologistic with Holm p, spatial GLMM), all 20 settings |
| `out/S1_Table.pdf` | S1 Table: farming transition age in hotspots vs. other cells (Holm-adjusted p) |
| `data/family_homelands.csv` | S2 Table: alternative locations of language family homelands (submitted as `S2_Table.csv`) |
| `out/S3_Table.pdf` | S3 Table: Tables 1 and 2 for the points dataset (cross-check) |
| `out/S4_Table.pdf` | S4 Table: spatial GLMM sensitivity to priors, mesh and approximation |
| `out/S5_Table.pdf` | S5 Table: logistic GWR summary (exploratory) |
| `out/S6_Table.pdf` | S6 Table: sensitivity check with uncorrected Gi* > 1.96 hotspots |
| `out/S7_Table.pdf` | S7 Table: drainage density under three channel definitions (all channels, Strahler order ≥ 2, ≥ 3) |
| `out/*.csv` | Source coverage and agreement, richness correlations, hotspot counts, and the full coefficient tables behind every table above |

## Statistical choices

- **Hotspots** are cells whose one-sided Getis-Ord Gi* p-value survives
  Benjamini–Hochberg FDR control (q < 0.05) within each grid. The uncorrected
  Gi* > 1.96 definition of the original submission is run as a sensitivity
  check (S4 Fig, S6 Table). `HOTSPOT_MAIN` in `R/modeling.R` switches which
  definition is the main one.
- **Multiple testing:** p-values are Holm-adjusted per term across the 20
  settings (5 cell areas × 2 richness measures × 2 datasets).
- **Models:** autologistic regression and a Bernoulli GLMM with a Matérn
  random field. A non-spatial logistic fit is used only for its residual
  Moran's I. Separated autologistic fits are refitted with Firth's
  bias-reduced logistic regression. GWR is exploratory (SI).
- Covariates are standardised within each fit.
- **Drainage density** is channel length over the cell's land area, from the
  MERIT Hydro–Vector constant drainage-density network (all Strahler orders).
  `grids.rds` also caches densities for Strahler order ≥ 2 and ≥ 3, used in a
  sensitivity check (S7 Table).

## Data

See `data/PROVENANCE.md` for the source and licence of every input.

## Licence

Code is MIT licensed (see `LICENSE`). The data are under the separate licences
recorded in `data/PROVENANCE.md`. Please cite the original sources and this
repository in case of reuse.