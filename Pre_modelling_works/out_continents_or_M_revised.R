# ==============================================================================
# Filtering Occurrence Records — Water Bodies and Outside Study Rasters
# ==============================================================================
# Description:
#   Cleans a raw occurrence dataset by applying two sequential spatial filters:
#
#   Filter 1 — Coordinate uncertainty (optional, GBIF data only):
#     Removes records where the reported coordinate uncertainty exceeds
#     MAX_UNCERTAINTY_M metres. Skipped automatically if the uncertainty column
#     is absent from the input file.
#
#   Filter 2 — Outside study rasters / water bodies:
#     Extracts values from a reference bioclimatic raster at each occurrence
#     point. Points that return NA (ocean, inland water, or outside raster
#     extent) are flagged and removed. This corresponds to the filter described
#     in the Methods: "records outside the study rasters (location points with
#     problematical coordinates that coincide with water bodies)".
#
#   Filter 3 — Outside accessible area M (optional):
#     If an M space shapefile is provided, records falling outside the M polygon
#     are additionally flagged. This is useful for a final review before thinning.
#
#   A diagnostic plot is produced after each filter step. Retained records are
#   shown in green, flagged records in red.
#
# Input:
#   - Raw occurrence CSV (e.g. from GBIF); must contain longitude and latitude
#     columns. A species-name column is optional.
#
# Output:
#   - Filtered occurrence CSV ready for spatial thinning (Species, lon, lat)
#
# References:
#   Aiello-Lammens ME et al. (2015) spThin. Ecography 38(5):541-545.
# ==============================================================================


# ── Packages ──────────────────────────────────────────────────────────────────

for (pkg in c("raster", "sf")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(raster)
library(sf)


# ── Configuration ─────────────────────────────────────────────────────────────

# Path to input occurrence CSV (raw GBIF download or pre-filtered file)
INPUT_CSV <- ""

# Longitude and latitude column names in the input CSV
# GBIF downloads use "decimalLongitude" / "decimalLatitude"
LON_COL <- "decimalLongitude"
LAT_COL <- "decimalLatitude"

# Species name column in the input CSV (leave empty "" to use SPECIES_NAME below)
SPECIES_COL <- "species"

# Species name written into the output file (used if SPECIES_COL is absent)
# Use underscores instead of spaces (kuenm requirement)
SPECIES_NAME <- "O_elegans"

# Path to a reference bioclimatic raster (.asc or .tif) covering the study area
# Used to detect points falling on water bodies or outside the raster extent
REFERENCE_RASTER <- ""

# Path to M space shapefile for optional Filter 3 (set to "" to skip)
# This is the shapefile produced by masking_variables_with_M_200km.R
M_SHAPEFILE <- ""

# Maximum coordinate uncertainty in metres (Filter 1 — GBIF data)
# Records with uncertainty > this value are removed; set to Inf to keep all
MAX_UNCERTAINTY_M <- 1000

# Name of the coordinate uncertainty column in the GBIF CSV
UNCERTAINTY_COL <- "coordinateUncertaintyInMeters"

# Path and filename for the filtered output CSV
OUTPUT_CSV <- ""


# ── Validation ────────────────────────────────────────────────────────────────

if (INPUT_CSV       == "") stop("INPUT_CSV is not set.")
if (REFERENCE_RASTER == "") stop("REFERENCE_RASTER is not set.")
if (OUTPUT_CSV      == "") stop("OUTPUT_CSV is not set.")
if (!file.exists(INPUT_CSV)) stop(paste("Input file not found:", INPUT_CSV))
if (!file.exists(REFERENCE_RASTER)) stop(paste("Reference raster not found:", REFERENCE_RASTER))


# ── Helper: diagnostic plot ───────────────────────────────────────────────────

plot_flags <- function(ref_raster, occ_all, flag_col, title) {
  inside  <- occ_all[occ_all[[flag_col]] == TRUE,  ]
  outside <- occ_all[occ_all[[flag_col]] == FALSE, ]
  plot(ref_raster, main = title, legend = FALSE, col = grey.colors(100))
  points(inside$lon,  inside$lat,  pch = 19, cex = 0.6, col = "forestgreen")
  points(outside$lon, outside$lat, pch = 4,  cex = 0.8, col = "red")
  legend("bottomleft",
         legend = c(sprintf("Retained (%d)", nrow(inside)),
                    sprintf("Flagged  (%d)", nrow(outside))),
         pch    = c(19, 4),
         col    = c("forestgreen", "red"),
         bty    = "n", cex = 0.8)
}


# ── 1. Load and standardise occurrence records ─────────────────────────────────

occ_raw <- read.csv(INPUT_CSV, stringsAsFactors = FALSE)

# Extract lon / lat
if (!LON_COL %in% colnames(occ_raw)) stop(paste("Column not found:", LON_COL))
if (!LAT_COL %in% colnames(occ_raw)) stop(paste("Column not found:", LAT_COL))

occ <- data.frame(
  Species = if (SPECIES_COL != "" && SPECIES_COL %in% colnames(occ_raw))
              occ_raw[[SPECIES_COL]] else SPECIES_NAME,
  lon     = as.numeric(occ_raw[[LON_COL]]),
  lat     = as.numeric(occ_raw[[LAT_COL]]),
  stringsAsFactors = FALSE
)

# Keep uncertainty column if present
if (UNCERTAINTY_COL %in% colnames(occ_raw)) {
  occ$uncertainty_m <- as.numeric(occ_raw[[UNCERTAINTY_COL]])
}

# Remove rows with missing coordinates
occ <- occ[!is.na(occ$lon) & !is.na(occ$lat), ]
cat(sprintf("Records loaded: %d\n", nrow(occ)))


# ── Filter 1: Coordinate uncertainty ─────────────────────────────────────────

if ("uncertainty_m" %in% colnames(occ)) {
  occ$pass_uncertainty <- is.na(occ$uncertainty_m) |
                          occ$uncertainty_m <= MAX_UNCERTAINTY_M
  n_fail <- sum(!occ$pass_uncertainty)
  cat(sprintf("Filter 1 — Uncertainty > %d m: %d record(s) flagged\n",
              MAX_UNCERTAINTY_M, n_fail))

  ref <- raster(REFERENCE_RASTER)
  plot_flags(ref, occ, "pass_uncertainty",
             sprintf("Filter 1: Coordinate uncertainty > %d m (red = flagged)", MAX_UNCERTAINTY_M))

  occ <- occ[occ$pass_uncertainty, ]
  cat(sprintf("  Retained after Filter 1: %d\n\n", nrow(occ)))
} else {
  cat(sprintf("Filter 1 — Uncertainty column '%s' not found; skipping.\n\n",
              UNCERTAINTY_COL))
}


# ── Filter 2: Outside study rasters / water bodies ────────────────────────────

ref <- raster(REFERENCE_RASTER)

extracted <- raster::extract(ref, occ[, c("lon", "lat")])
occ$pass_raster <- !is.na(extracted)

n_fail <- sum(!occ$pass_raster)
cat(sprintf("Filter 2 — Outside study rasters / water bodies: %d record(s) flagged\n", n_fail))

plot_flags(ref, occ, "pass_raster",
           "Filter 2: Outside study rasters or water bodies (red = flagged)")

occ <- occ[occ$pass_raster, ]
cat(sprintf("  Retained after Filter 2: %d\n\n", nrow(occ)))


# ── Filter 3: Outside M space (optional) ──────────────────────────────────────

if (M_SHAPEFILE != "") {
  if (!file.exists(M_SHAPEFILE)) {
    warning(paste("M_SHAPEFILE not found, skipping Filter 3:", M_SHAPEFILE))
  } else {
    M_sf   <- st_read(M_SHAPEFILE, quiet = TRUE)
    occ_sf <- st_as_sf(occ, coords = c("lon", "lat"), crs = 4326)

    # Ensure same CRS
    occ_sf <- st_transform(occ_sf, st_crs(M_sf))

    occ$pass_M <- as.logical(
      lengths(st_intersects(occ_sf, M_sf)) > 0
    )

    n_fail <- sum(!occ$pass_M)
    cat(sprintf("Filter 3 — Outside M space: %d record(s) flagged\n", n_fail))

    # Plot with M boundary overlaid
    plot(ref, main = "Filter 3: Outside M space (red = flagged)",
         legend = FALSE, col = grey.colors(100))
    plot(st_geometry(M_sf), add = TRUE, border = "blue", lwd = 1.5)
    points(occ$lon[occ$pass_M],  occ$lat[occ$pass_M],
           pch = 19, cex = 0.6, col = "forestgreen")
    points(occ$lon[!occ$pass_M], occ$lat[!occ$pass_M],
           pch = 4,  cex = 0.8, col = "red")
    legend("bottomleft",
           legend = c(sprintf("Retained (%d)", sum(occ$pass_M)),
                      sprintf("Flagged  (%d)", n_fail),
                      "M boundary"),
           pch    = c(19, 4, NA), lty = c(NA, NA, 1),
           col    = c("forestgreen", "red", "blue"),
           bty    = "n", cex = 0.8)

    occ <- occ[occ$pass_M, ]
    cat(sprintf("  Retained after Filter 3: %d\n\n", nrow(occ)))
  }
} else {
  cat("Filter 3 (M space check) skipped — M_SHAPEFILE not set.\n\n")
}


# ── Save filtered occurrences ─────────────────────────────────────────────────

# Keep only Species, lon, lat for output
occ_out <- data.frame(
  Species = SPECIES_NAME,
  lon     = occ$lon,
  lat     = occ$lat,
  stringsAsFactors = FALSE
)

dir.create(dirname(OUTPUT_CSV), showWarnings = FALSE, recursive = TRUE)
write.csv(occ_out, OUTPUT_CSV, row.names = FALSE, quote = FALSE)

cat(sprintf("Filtering complete.\n"))
cat(sprintf("  Final record count : %d\n", nrow(occ_out)))
cat(sprintf("  Output saved to    : %s\n", OUTPUT_CSV))
