# ==============================================================================
# Masking Bioclimatic Variables to the Accessible Area (M Space)
# ==============================================================================
# Description:
#   Creates a 200 km circular buffer around occurrence points to define the
#   accessible area (M space) used for model calibration, then masks and saves
#   bioclimatic raster layers clipped to that area.
#
#   The buffer is built as a union of per-point circles in an azimuthal
#   equidistant projection (accurate km distances), then reprojected to WGS84
#   for masking. The minimum buffer radius that produces a spatially connected
#   M space should be used (200 km in this study).
#
# Inputs:
#   - CSV file with thinned occurrence records (Species, lon, lat)
#   - Folder of selected, clipped bioclimatic .asc raster files
#
# Output:
#   - One .asc file per variable, masked to the M space, saved to OUTPUT_FOLDER
#   - Shapefile of the M space polygon (optional, for inspection in QGIS)
#
# References:
#   Soberón J (2007) Grinnellian and Eltonian niches and geographic distributions
#     of species. Ecol Lett 10:1115–1123.
#   Barve N et al. (2011) The crucial role of the accessible area in ecological
#     niche modeling. Ecol Model 222:1810–1819.
#   Cobos ME et al. (2020) ellipsenm: ecological niche characterizations using
#     ellipsoids. R package. https://github.com/marlonecobos/ellipsenm
# ==============================================================================


# ── Packages ──────────────────────────────────────────────────────────────────

for (pkg in c("raster", "sf")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}

library(raster)
library(sf)


# ── Configuration ─────────────────────────────────────────────────────────────

# Path to CSV file with thinned occurrence records (Species, lon, lat)
# Use the full thinned dataset (joint = train + test, or all thinned records)
LOCATIONS_CSV <- ""

# Column names in the occurrence CSV
LON_COL <- "lon"
LAT_COL <- "lat"

# Folder containing selected bioclimatic .asc files to be masked
VARIABLES_FOLDER <- ""

# Folder where M-masked .asc files will be saved
OUTPUT_FOLDER <- ""

# Circular buffer radius in kilometres
# 200 km was the minimum radius yielding a connected M space in this study
BUFFER_DISTANCE_KM <- 200

# Save M space polygon as a shapefile for visual inspection?
SAVE_M_SHAPEFILE <- TRUE

# Output nodata value for saved .asc files
NODATA_VALUE <- -9999


# ── Validation ────────────────────────────────────────────────────────────────

if (LOCATIONS_CSV    == "") stop("LOCATIONS_CSV is not set.")
if (VARIABLES_FOLDER == "") stop("VARIABLES_FOLDER is not set.")
if (OUTPUT_FOLDER    == "") stop("OUTPUT_FOLDER is not set.")
if (!file.exists(LOCATIONS_CSV)) stop(paste("Locations file not found:", LOCATIONS_CSV))

asc_files <- list.files(VARIABLES_FOLDER, pattern = "\\.asc$", full.names = TRUE)
if (length(asc_files) == 0) stop("No .asc files found in VARIABLES_FOLDER.")


# ── 1. Load occurrence records ─────────────────────────────────────────────────

occ <- read.csv(LOCATIONS_CSV, stringsAsFactors = FALSE)
occ <- occ[!is.na(occ[[LON_COL]]) & !is.na(occ[[LAT_COL]]), ]

cat(sprintf("Occurrence records loaded: %d\n", nrow(occ)))


# ── 2. Build 200 km circular buffer (M space) ─────────────────────────────────

# Convert to sf object in WGS84
occ_sf <- st_as_sf(occ, coords = c(LON_COL, LAT_COL), crs = 4326)

# Project to Azimuthal Equidistant centred on the occurrence cloud
# This projection preserves distances from the centre, giving accurate km buffers
centroid      <- st_coordinates(st_centroid(st_union(occ_sf)))
aeqd_crs      <- sprintf("+proj=aeqd +lat_0=%.6f +lon_0=%.6f +datum=WGS84 +units=m",
                          centroid[2], centroid[1])

occ_proj      <- st_transform(occ_sf, crs = aeqd_crs)

# Buffer each point by BUFFER_DISTANCE_KM, then dissolve to a single polygon
M_proj        <- st_union(st_buffer(occ_proj, dist = BUFFER_DISTANCE_KM * 1000))

# Reproject back to WGS84
M_wgs84       <- st_transform(M_proj, crs = 4326)

cat(sprintf("M space: %d km circular buffer — polygon area: %.0f km²\n",
            BUFFER_DISTANCE_KM,
            as.numeric(st_area(st_transform(M_wgs84,
                               crs = "+proj=aea +datum=WGS84"))) / 1e6))

# Check connectivity
n_parts <- length(st_cast(M_wgs84, "POLYGON"))
cat(sprintf("M space parts (should be 1 for connected M): %d\n\n", n_parts))
if (n_parts > 1) {
  warning(sprintf("M space has %d disconnected parts. Consider increasing BUFFER_DISTANCE_KM.", n_parts))
}

# Optionally save as shapefile for inspection in QGIS
if (SAVE_M_SHAPEFILE) {
  dir.create(OUTPUT_FOLDER, showWarnings = FALSE, recursive = TRUE)
  M_shp_path <- file.path(OUTPUT_FOLDER, "M_space_200km.shp")
  st_write(st_sf(geometry = M_wgs84), M_shp_path, delete_layer = TRUE, quiet = TRUE)
  cat(sprintf("M space shapefile saved: %s\n\n", basename(M_shp_path)))
}

# Convert to Spatial object for raster masking
M_sp <- as(M_wgs84, "Spatial")


# ── 3. Load bioclimatic variables ─────────────────────────────────────────────

cat(sprintf("Loading %d bioclimatic variable(s) from: %s\n",
            length(asc_files), VARIABLES_FOLDER))

variables <- stack(asc_files)
cat(sprintf("Variables loaded: %s\n\n", paste(names(variables), collapse = ", ")))


# ── 4. Crop and mask to M space ───────────────────────────────────────────────

cat("Masking variables to M space...\n")
M_masked <- mask(crop(variables, M_sp), M_sp)


# ── 5. Save masked variables ──────────────────────────────────────────────────

dir.create(OUTPUT_FOLDER, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("Saving masked variables to: %s\n", OUTPUT_FOLDER))

for (i in seq_len(nlayers(M_masked))) {
  var_name <- names(M_masked)[i]
  out_path <- file.path(OUTPUT_FOLDER, paste0(var_name, ".asc"))
  writeRaster(M_masked[[i]],
              filename  = out_path,
              format    = "ascii",
              NAflag    = NODATA_VALUE,
              overwrite = TRUE)
  cat(sprintf("  Saved: %s.asc\n", var_name))
}

cat(sprintf("\nDone. %d masked variable(s) written to: %s\n",
            nlayers(M_masked), OUTPUT_FOLDER))
