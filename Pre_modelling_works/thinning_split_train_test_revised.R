# ==============================================================================
# Spatial Thinning and Train / Test / Independent Split
# ==============================================================================
# Description:
#   1. Spatially thins occurrence records at a given distance (km) using the
#      spThin package (Aiello-Lammens et al. 2015) to reduce sampling bias.
#   2. Randomly splits the thinned records into three sets:
#        - Training set          (~60%) — used for model calibration
#        - Cross-validation test (~30%) — used during candidate model evaluation
#        - Independent test      (~10%) — set aside before calibration; used for
#                                         final model evaluation (not seen by the
#                                         model during training or selection)
#   3. Also saves a joint file (train + cross-validation test) which is the set
#      passed to kuenm for candidate model runs.
#
# Output CSV format (matching kuenm expectations):
#   Species, lon, lat
#
# Reference:
#   Aiello-Lammens ME, Boria RA, Radosavljevic A, Vilela B, Anderson RP (2015)
#   spThin: An R package for spatial thinning of species occurrence records for
#   use in ecological niche models. Ecography 38(5):541-545.
# ==============================================================================


# ── Packages ──────────────────────────────────────────────────────────────────

for (pkg in c("spThin")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
library(spThin)


# ── Configuration ─────────────────────────────────────────────────────────────

# Path to input occurrence CSV file
INPUT_CSV <- ""

# Column names for longitude and latitude in the input file
# (GBIF downloads use "decimalLongitude" / "decimalLatitude")
LON_COL <- "lon"
LAT_COL <- "lat"

# Species name string — written into the 'Species' column of output files
# Use underscores instead of spaces (kuenm requirement)
SPECIES_NAME <- "O_elegans"

# Folder where output CSV files will be saved
OUTPUT_FOLDER <- ""

# Prefix for output filenames — e.g. "Oelegans" produces Oelegans_train.csv
OUTPUT_PREFIX <- "Oelegans"

# Thinning distance in kilometres
THIN_DISTANCE_KM <- 5

# Number of thinning repetitions — spThin runs the algorithm this many times
# and the repetition retaining the most records is kept
THINNING_REPS <- 100

# Split proportions (must sum to 1)
TRAIN_PROP <- 0.60   # training set
TEST_PROP  <- 0.30   # cross-validation test set
IND_PROP   <- 0.10   # independent test set

# Random seed for reproducibility
RANDOM_SEED <- 42


# ── Validation ────────────────────────────────────────────────────────────────

if (INPUT_CSV     == "") stop("INPUT_CSV is not set.")
if (OUTPUT_FOLDER == "") stop("OUTPUT_FOLDER is not set.")
if (!file.exists(INPUT_CSV)) stop(paste("Input file not found:", INPUT_CSV))
if (abs(TRAIN_PROP + TEST_PROP + IND_PROP - 1) > 1e-9) {
  stop("TRAIN_PROP + TEST_PROP + IND_PROP must equal 1.")
}


# ── 1. Load occurrence data ───────────────────────────────────────────────────

occ_raw <- read.csv(INPUT_CSV, stringsAsFactors = FALSE)

# Keep only longitude and latitude columns, drop rows with missing coordinates
occ_raw <- occ_raw[!is.na(occ_raw[[LON_COL]]) & !is.na(occ_raw[[LAT_COL]]), ]
occ_raw <- occ_raw[, c(LON_COL, LAT_COL)]
colnames(occ_raw) <- c("lon", "lat")

# Add species column (required by spThin)
occ_raw$Species <- SPECIES_NAME

cat(sprintf("Records loaded: %d\n", nrow(occ_raw)))


# ── 2. Spatial thinning with spThin ──────────────────────────────────────────

cat(sprintf("Thinning at %d km with %d repetitions...\n",
            THIN_DISTANCE_KM, THINNING_REPS))

thinned_list <- thin(
  loc.data     = occ_raw,
  lat.col      = "lat",
  long.col     = "lon",
  spec.col     = "Species",
  thin.par     = THIN_DISTANCE_KM,
  reps         = THINNING_REPS,
  locs.thinned.list.return = TRUE,
  write.files  = FALSE,
  verbose      = FALSE
)

# Select the repetition with the maximum number of retained records
n_retained  <- sapply(thinned_list, nrow)
best_rep    <- which.max(n_retained)
occ_thinned <- thinned_list[[best_rep]]

# Restore column order and species name
occ_thinned <- data.frame(
  Species = SPECIES_NAME,
  lon     = occ_thinned$Longitude,
  lat     = occ_thinned$Latitude,
  stringsAsFactors = FALSE
)

cat(sprintf("Records after thinning: %d (best of %d repetitions)\n\n",
            nrow(occ_thinned), THINNING_REPS))


# ── 3. Three-way random split ─────────────────────────────────────────────────

set.seed(RANDOM_SEED)
n_total <- nrow(occ_thinned)

# Shuffle all indices
idx_shuffled <- sample(n_total)

# Independent test set is set aside first (before any calibration)
n_ind   <- round(n_total * IND_PROP)
n_train <- round(n_total * TRAIN_PROP)
n_test  <- n_total - n_ind - n_train   # remainder to avoid rounding errors

idx_ind   <- idx_shuffled[1:n_ind]
idx_train <- idx_shuffled[(n_ind + 1):(n_ind + n_train)]
idx_test  <- idx_shuffled[(n_ind + n_train + 1):n_total]

occ_train <- occ_thinned[idx_train, ]
occ_test  <- occ_thinned[idx_test,  ]
occ_ind   <- occ_thinned[idx_ind,   ]
occ_joint <- rbind(occ_train, occ_test)   # kuenm calibration set

cat("Split summary:\n")
cat(sprintf("  Training set          : %d records (%.1f%%)\n",
            nrow(occ_train), 100 * nrow(occ_train) / n_total))
cat(sprintf("  Cross-validation test : %d records (%.1f%%)\n",
            nrow(occ_test),  100 * nrow(occ_test)  / n_total))
cat(sprintf("  Independent test      : %d records (%.1f%%)\n",
            nrow(occ_ind),   100 * nrow(occ_ind)   / n_total))
cat(sprintf("  Joint (train + test)  : %d records\n\n", nrow(occ_joint)))


# ── 4. Save CSV files ─────────────────────────────────────────────────────────

dir.create(OUTPUT_FOLDER, showWarnings = FALSE, recursive = TRUE)

write_loc <- function(df, suffix) {
  path <- file.path(OUTPUT_FOLDER, paste0(OUTPUT_PREFIX, "_", suffix, ".csv"))
  write.csv(df, file = path, row.names = FALSE, quote = FALSE)
  cat(sprintf("  Saved: %s\n", basename(path)))
}

cat("Saving location files...\n")
write_loc(occ_train, "train")
write_loc(occ_test,  "test")
write_loc(occ_ind,   "ind")
write_loc(occ_joint, "joint")

cat(sprintf("\nDone. Files saved to: %s\n", OUTPUT_FOLDER))
