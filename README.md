# Early plant cultivation and hotspots of linguistic diversity in South America

Analysis code for Gregorio de Souza, Ruiz-Pérez & van Gijn, *Early Plant Cultivation
and Hotspots of Linguistic Diversity in South America* (submitted to PLOS ONE).

Archived on Zenodo: <https://doi.org/10.5281/zenodo.22690786> (all versions).

## Running it

Requires R (tested with R 4.6.2) and:

```r
install.packages(c("sf", "terra", "spdep", "ggplot2", "patchwork",
                   "glue", "here", "readr", "ggrepel", "RColorBrewer",
                   "brglm2"))
```

Then, from the repository root:

```sh
Rscript main.R
```

This takes under a minute, using the per-cell covariates cached in `grids.rds`
(see `data/PROVENANCE.md` to rebuild them from the original rasters and river
network). It writes:

| Output | Contents |
|---|---|
| `plots/Fig1.tif` … `Fig4.tif` | Main figures (Fig 4 arrows: `data/fig4_arrows.csv`) |
| `plots/SI/S1_Fig.tif` … `S3_Fig.tif` | Supporting figures |
| `out/table_1.txt`, `.csv` | Table 1: autologistic regression, polygons, all cell areas (Holm-adjusted p) |
| `out/S1_Text.pdf` | S1 Text: every autologistic fit in full (with Holm p), all 20 settings |
| `out/S1_Table.pdf` | S1 Table: cultivation antiquity in hotspots vs. other cells (Wilcoxon rank-sum, Holm-adjusted p) |
| `data/family_homelands.csv` | S2 Table: alternative locations of language family homelands (submitted as `S2_Table.csv`). Its `md_*` columns (minimal-distance homelands) are computed by `Rscript R/md_homelands.R` |
| `out/S3_Table.pdf`, `.csv` | S3 Table: Table 1 for the points dataset (cross-check) |
| `out/S4_Table.pdf` | S4 Table: drainage density under three channel definitions (all channels, Strahler order ≥ 2, ≥ 3) |
| `out/*.csv` | Source coverage and agreement, richness correlations, hotspot counts, and the full coefficient tables behind every table above |

## Data

See `data/PROVENANCE.md` for the source and license of every input.

## License

The code is MIT licensed (see `LICENSE`). The data are third-party and keep
their own licenses, recorded in `data/PROVENANCE.md`. Please cite the original
sources and this repository in case of reuse.
