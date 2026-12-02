suppressPackageStartupMessages({
    library(sf)
    library(terra)
    library(here)
})

# Base vectors for South America and rivers

south_america <- vect(here("data/projected_shp/south_america.shp"))

require_data <- function(path, source) {
    if (!file.exists(path))
        stop("Missing restricted input: ", path, "\n  Source: ", source,
             "\n  This file is not redistributable and is not in the repository.",
             "\n  It is only needed to rebuild grids.rds; see data/PROVENANCE.md.",
             call. = FALSE)
    path
}

get_rivers <- function()
    vect(require_data(here("data/projected_shp/rivers.shp"),
                      "MERIT Hydro-Vector, Lin et al. 2021 (CC BY-NC)"))

get_rasters <- function() {
    dir <- here("data/projected_rasters")
    files <- file.path(dir, c("bio_15.tif", "npp.tif", "tri.tif"))
    for (f in files)
        require_data(f, "WorldClim 2.1 (bio_15, tri) / GAEZ (npp)")
    lapply(files, rast)
}

# Remove unattested, unclassifiable, bookkeeping ...

EXCLUDED_FAMILY_IDS <- c(
    "unat1236", "uncl1493", "book1242", "sign1238",
    "pidg1258", "mixe1287", "spee1234", "arti1236"
)

# Remove non-indigenous languages

INDO_EUROPEAN_FAMILY_ID <- "indo1319"
NON_INDIGENOUS_GLOTTOCODES <- c("cari1276")

languoid <- read.csv(here("data/languoid.csv"))
languoid <- languoid[languoid$level == "language" & !is.na(languoid$latitude) & !is.na(languoid$longitude), ]
glottolog <- st_as_sf(languoid, coords = c("longitude", "latitude"), crs = 4326) |> st_transform(crs(south_america))
glottolog <- glottolog[lengths(st_intersects(glottolog, st_as_sf(south_america))) > 0, ]

glottolog <- glottolog[
    !glottolog$family_id %in% EXCLUDED_FAMILY_IDS &
        !glottolog$family_id %in% INDO_EUROPEAN_FAMILY_ID &
        !glottolog$id %in% NON_INDIGENOUS_GLOTTOCODES,
]

names(glottolog)[names(glottolog) == "id"] <- "glottocode"
names(glottolog)[names(glottolog) == "family_id"] <- "family"

glottolog$isolate <- glottolog$family == ""

# Fill isolates' family column with their own glottocode

glottolog$family[glottolog$family == ""] <- glottolog$glottocode[glottolog$family == ""]

glottography_raw <- st_read(here("data/shp/glottography.shp"), quiet = TRUE)
glottography <- aggregate(
    glottography_raw[c("name", "cldf_langu", "family_id")],
    by = list(id = glottography_raw$id),
    FUN = function(x) x[1]
) |> st_transform(crs(south_america))

glottography <- glottography[lengths(st_intersects(glottography, st_as_sf(south_america))) > 0, ]

languoid_full <- read.csv(here("data/languoid.csv"))
languoid_level <- function(codes) languoid_full$level[match(codes, languoid_full$id)]

# Revision (data audit, 2026-12-02): polygons without a Glottolog link.
# Previously every polygon without a glottocode (except "No label") was kept
# and counted as an isolate, i.e. a separate family, which inflated
# genealogical richness (11 polygons in South America). Now:
#   - three are linked by name to Glottolog 5.3, where the identification is
#     unambiguous (below);
#   - all other unlinked polygons are dropped, as their affiliation cannot be
#     established from the source. In South America these are Churuya,
#     Kimbaya, Katembri, Koihoma, Bohura, Arua (Tupian or Arawakan Arua?),
#     Pauserna, Marawa (Glottolog's Marawan is Unattested, which we exclude
#     anyway) and "No label".
GLOTTOGRAPHY_NAME_LINKS <- c(
    `Southern Kechua` = "quec1389",   # Southern Quechua (Quechuan)
    Umutina = "umot1240",             # Umotina (Bororoan)
    Pauxi = "paux1235"                # Pauxi (Cariban)
)
link <- is.na(glottography$cldf_langu) & glottography$name %in% names(GLOTTOGRAPHY_NAME_LINKS)
glottography$cldf_langu[link] <- GLOTTOGRAPHY_NAME_LINKS[glottography$name[link]]
glottography <- glottography[!is.na(glottography$cldf_langu), ]

# Fill in missing family_id in Glottography from Glottolog

backfill_family_id <- languoid_full$family_id[match(glottography$cldf_langu, languoid_full$id)]
needs_backfill <- is.na(glottography$family_id) & !is.na(backfill_family_id) & backfill_family_id != ""
glottography$family_id[needs_backfill] <- backfill_family_id[needs_backfill]

family_rows <- languoid_full[languoid_full$level == "family", ]
family_name <- function(codes) family_rows$name[match(codes, family_rows$id)]

# Revision: the non-Indigenous glottocode list is now matched against the
# polygon's glottocode (cldf_langu). It was matched against the polygon's
# feature id, which never matched (no effect on the data, as no polygon in
# South America is Caribbean Javanese).
glottography <- glottography[
    !glottography$family_id %in% EXCLUDED_FAMILY_IDS &
        !glottography$family_id %in% INDO_EUROPEAN_FAMILY_ID &
        !glottography$cldf_langu %in% NON_INDIGENOUS_GLOTTOCODES,
]

# Revision: language identity for language richness. Ten polygons are linked to
# a dialect glottocode (e.g. Mura, a dialect of Piraha). They now count as their
# parent language, as dialects are not counted as languages (cf. Glottolog
# filtering above). Polygons linked to a family-level glottocode (e.g. Kampa,
# Kuna; 32 in South America) cannot be resolved to a language and each counts
# as one language.
language_of <- function(codes) {
    out <- codes
    dialect <- languoid_level(out) %in% "dialect"
    while (any(dialect)) {
        out[dialect] <- languoid_full$parent_id[match(out[dialect], languoid_full$id)]
        dialect <- languoid_level(out) %in% "dialect"
    }
    out
}
glottography$language_id <- language_of(glottography$cldf_langu)

# Polygons with no family in Glottolog take their own glottocode as family_id:
# isolates, and polygons linked to a top-level family glottocode (e.g. Chocoan,
# Chiquitano). Revision: a polygon is an isolate when its family_id is a
# language-level glottocode. This covers isolates and dialects of isolates
# (Glottolog gives Mura the family pira1253, the Piraha language), and no
# longer marks family-level links as isolates. Used for Fig 1 only.
no_family <- is.na(glottography$family_id)
glottography$family_id[no_family] <- glottography$cldf_langu[no_family]
glottography$isolate <- languoid_level(glottography$family_id) %in% "language"

# Function to load the C14 dates for transition to cultivation from Souza et al. 2025

load_farming_dates <- function(path = here("data/c14dates.csv")) {
    dates <- read.csv(path)
    dates <- st_as_sf(dates, coords = c("Longitude", "Latitude"), crs = 4326) |>
        st_transform(crs(south_america))
}

# Compare Glottolog and Glottography coverage and agreement

source_coverage <- function() {
    families <- unique(glottolog$family)
    data.frame(
        level = c("language (per point)", "family (per distinct family)"),
        n_glottolog = c(nrow(glottolog), length(families)),
        n_matched = c(
            sum(glottolog$glottocode %in% unique(na.omit(glottography$cldf_langu))),
            sum(families %in% unique(glottography$family_id))
        )
    ) |> transform(pct_matched = round(100 * n_matched / n_glottolog, 1))
}

nearest_polygon_km <- function(point_key, polygon_key) {
    out <- rep(NA_real_, nrow(glottolog))
    for (key in unique(glottolog[[point_key]])) {
        polys <- glottography[!is.na(glottography[[polygon_key]]) &
                                  glottography[[polygon_key]] == key, ]
        if (!nrow(polys)) next
        pts <- which(glottolog[[point_key]] == key)
        nearest <- st_nearest_feature(glottolog[pts, ], polys)
        out[pts] <- as.numeric(st_distance(glottolog[pts, ], polys[nearest, ],
                                           by_element = TRUE)) / 1000
    }
    return(out)
}

source_agreement <- function() {
    do.call(rbind, lapply(
        list(c("language", "glottocode", "cldf_langu"), c("family", "family", "family_id")),
        function(spec) {
            d <- nearest_polygon_km(spec[2], spec[3])
            matched <- !is.na(d)
            outside <- matched & d > 0
            data.frame(
                level = spec[1],
                n_matched = sum(matched),
                n_within = sum(matched & d == 0),
                pct_within = round(100 * sum(matched & d == 0) / sum(matched), 1),
                n_outside = sum(outside),
                mean_dist_km = round(mean(d[outside]), 1),
                median_dist_km = round(median(d[outside]), 1)
            )
        }
    ))
}
