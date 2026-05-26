# ==============================================================================
# Variable Correlation Evaluation and VIF-Based Selection
# ==============================================================================
# Description:
#   Evaluates pairwise correlations among bioclimatic raster layers within the
#   model calibration area and selects a non-collinear subset using two
#   complementary approaches:
#     1. Visual correlation matrix (ellipsenm::variable_correlation)
#     2. Automated VIF-based selection (usdm::vifcor)
#
# The vifcor approach iteratively removes one variable from each correlated
# pair (above the threshold) — selecting the one with the lower Variance
# Inflation Factor — until no pair exceeds the threshold. This was the method
# used for final variable selection in the study.
#
# Notes:
#   - All input variables must share the same projection, extent, and resolution.
#   - Variables should be clipped to the model calibration area (M space) before
#     running this script.
#   - Bioclim variables 8, 9, 18 and 19 are excluded by default due to known
#     spatial artefacts present in both CHELSA and WorldClim datasets.
#   - ellipsenm installation: https://github.com/marlonecobos/ellipsenm
#
# References:
#   Naimi B (2017) usdm: Uncertainty Analysis for Species Distribution Models.
#     R package. https://CRAN.R-project.org/package=usdm
#   Cobos ME et al. (2019) kuenm: an R package for detailed development of
#     ecological niche models using Maxent. PeerJ 7:e6281.
# ==============================================================================


# ── Packages ──────────────────────────────────────────────────────────────────

# Install missing packages automatically
for (pkg in c("raster", "usdm")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(raster)
library(usdm)

# ellipsenm must be installed from GitHub:
# devtools::install_github("marlonecobos/ellipsenm")
library(ellipsenm)


# ── Configuration ─────────────────────────────────────────────────────────────

# Path to folder containing bioclimatic .asc raster files
VARIABLES_FOLDER <- ""

# Path to folder where selected variables will be saved
OUTPUT_FOLDER <- ""

# Correlation threshold — pairs above this value trigger VIF-based removal
CORRELATION_THRESHOLD <- 0.8

# Bioclim variable numbers to EXCLUDE before analysis
# (8, 9, 18, 19 have known spatial artefacts in CHELSA and WorldClim)
EXCLUDE_BIO <- c(8, 9, 18, 19)

# Magnification factor for high-correlation entries in the corrplot
MAGNIFY_TO <- 1.5

# Output nodata value for saved .asc files
NODATA_VALUE <- -9999


# ── Load variables ─────────────────────────────────────────────────────────────

if (VARIABLES_FOLDER == "") stop("VARIABLES_FOLDER is not set.")
if (OUTPUT_FOLDER    == "") stop("OUTPUT_FOLDER is not set.")

# List all .asc files in the variables folder
asc_files <- list.files(path = VARIABLES_FOLDER, pattern = "\\.asc$",
                        full.names = TRUE)

if (length(asc_files) == 0) {
  stop("No .asc files found in VARIABLES_FOLDER. Check the path.")
}

# Build the exclusion pattern and filter out unwanted bio variables
exclude_pattern <- paste0("bio(", paste(EXCLUDE_BIO, collapse = "|"), ")\\.asc$")
asc_files <- asc_files[!grepl(exclude_pattern, basename(asc_files),
                               ignore.case = TRUE)]

cat("Variables loaded after exclusions:\n")
cat(paste0("  ", basename(asc_files), "\n"), sep = "")
cat(sprintf("\nTotal variables for analysis: %d\n\n", length(asc_files)))

# Stack into a single RasterStack
variables <- stack(asc_files)


# ── 1. Visual Correlation Matrix (ellipsenm) ──────────────────────────────────
# Produces a correlation table and optionally a corrplot highlighting
# pairs that exceed the correlation limit.

cat("--- Step 1: Pairwise correlation matrix ---\n")

# Plain correlation matrix (saved to object for inspection)
cor_matrix <- variable_correlation(variables)
View(cor_matrix)

# Correlation matrix with corrplot — pairs above CORRELATION_THRESHOLD
# are magnified for easy identification
cat(sprintf("Plotting correlation matrix (threshold = %.2f)...\n",
            CORRELATION_THRESHOLD))
cor_plot <- variable_correlation(
  variables,
  correlation_limit = CORRELATION_THRESHOLD,
  corrplot          = TRUE,
  magnify_to        = MAGNIFY_TO,
  save              = TRUE,
  name              = file.path(OUTPUT_FOLDER, "correlation_matrix")
)


# ── 2. VIF-Based Automated Selection (usdm::vifcor) ──────────────────────────
# Iteratively removes one variable from each correlated pair — the one with
# the higher VIF — until all pairwise correlations fall below the threshold.

cat("\n--- Step 2: VIF-based variable selection (vifcor) ---\n")
cat(sprintf("Correlation threshold: %.2f\n\n", CORRELATION_THRESHOLD))

vif_result <- vifcor(variables, th = CORRELATION_THRESHOLD)
print(vif_result)

# Extract names of selected and excluded variables
selected_names <- vif_result@results$Variables
excluded_names <- vif_result@excluded

cat("\nVariables SELECTED by vifcor:\n")
cat(paste0("  ", selected_names, "\n"), sep = "")

cat("\nVariables EXCLUDED by vifcor:\n")
if (length(excluded_names) == 0) {
  cat("  (none excluded)\n")
} else {
  cat(paste0("  ", excluded_names, "\n"), sep = "")
}


# ── 3. Final variable selection ───────────────────────────────────────────────
# By default, the vifcor selection is used. You can override this by
# uncommenting the line below and specifying variable names manually.

# MANUAL OVERRIDE (optional — uncomment and edit if needed):
# selected_names <- c("bio2", "bio4", "bio6", "bio13", "bio14", "bio15", "bio3")

cat(sprintf("\nFinal selection (%d variables): %s\n",
            length(selected_names),
            paste(selected_names, collapse = ", ")))


# ── 4. Save selected variables ────────────────────────────────────────────────

dir.create(OUTPUT_FOLDER, showWarnings = FALSE, recursive = TRUE)

selected_stack <- variables[[selected_names]]

cat("\nSaving selected variables to:", OUTPUT_FOLDER, "\n")

for (i in seq_len(nlayers(selected_stack))) {
  var_name <- names(selected_stack)[i]
  out_path <- file.path(OUTPUT_FOLDER, paste0(var_name, ".asc"))
  writeRaster(selected_stack[[i]], filename = out_path,
              format    = "ascii",
              NAflag    = NODATA_VALUE,
              overwrite = TRUE)
  cat(sprintf("  Saved: %s.asc\n", var_name))
}

cat("\nDone. Selected variables written to:", OUTPUT_FOLDER, "\n")
