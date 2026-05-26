# ==============================================================================
# Full kuenm Modelling Workflow
# ==============================================================================
# Description:
#   Runs the complete Ecological Niche Modelling pipeline using the kuenm
#   package (Cobos et al. 2019) in five sequential steps:
#
#     Step 1 — Candidate model calibration (kuenm_cal)
#               250 candidate models: 50 regularisation multipliers ×
#               5 feature class combinations (L, LQ, H, LQH, LQPH)
#
#     Step 2 — Candidate model evaluation (kuenm_ceval)
#               pROC null model test + omission rate + AICc selection
#
#     Step 3 — Final model building (kuenm_mod)
#               10 bootstrap replicates, logistic output, projected to
#               past (LGM PMIP3) and future (CMIP6 SSP3-7.0 / SSP5-8.5)
#               with extrapolation and clamping allowed
#
#     Step 4 — Final model evaluation (kuenm_feval)
#               Independent test set evaluation of the final model
#
#     Step 5 — Extrapolation risk analysis (kuenm_mmop)
#               Mobility Oriented Pairwise (MOP) analysis, nearest 10%
#               reference, for all projection scenario sets
#
# Directory structure expected:
#   WORKING_DIR/
#     Locations/          occurrence CSV files
#     M_variables/        bioclimatic layers clipped to M space
#     G_variables/        bioclimatic layers for projection scenarios
#       Set_1/            each sub-folder = one scenario set
#
# Reference:
#   Cobos ME, Peterson AT, Barve N, Osorio-Olvera L (2019) kuenm: an R package
#   for detailed development of ecological niche models using Maxent.
#   PeerJ 7:e6281. https://doi.org/10.7717/peerj.6281
# ==============================================================================


# ── Package ───────────────────────────────────────────────────────────────────

library(kuenm)


# ── Configuration ─────────────────────────────────────────────────────────────

# Working directory — all relative paths below are resolved from here
WORKING_DIR <- ""   # e.g. "/home/user/ENM_project"

# --- Occurrence files (relative to WORKING_DIR) ---
OCC_JOINT <- "Locations/Oelegans_joint.csv"   # train + cross-val (kuenm_cal)
OCC_TRAIN <- "Locations/Oelegans_train.csv"   # training set only
OCC_TEST  <- "Locations/Oelegans_test.csv"    # cross-validation test set
OCC_IND   <- "Locations/Oelegans_ind.csv"     # independent test set (final eval)

# --- Variable directories (relative to WORKING_DIR) ---
M_VAR_DIR   <- "M_variables"    # variables masked to M space (calibration)
G_VAR_DIR   <- "G_variables"    # projection scenario folders

# --- Maxent path (folder containing maxent.jar) ---
MAXENT_PATH <- "./"

# --- Random seed for reproducibility ---
RANDOM_SEED <- 123

# ── Step 1 & 2: Candidate model calibration + evaluation ──────────────────────

# Output names
BATCH_CAL <- "Candidate_models"      # batch script name
OUT_CAL   <- "Candidate_Models"      # folder for candidate model outputs
OUT_EVAL  <- "Calibration_results"   # folder for evaluation results

# Regularisation multipliers: 50 values from 0.1 to 5.0 in steps of 0.1
REG_MULT <- seq(0.1, 5, 0.1)

# Feature class combinations — 5 sets × 50 reg. values = 250 candidate models
F_CLAS <- c("l", "lq", "h", "lqh", "lqph")

# pROC / omission evaluation parameters
THRESHOLD    <- 5      # maximum omission rate (%) for model selection
RAND_PERCENT <- 50     # percentage of test points used per pROC bootstrap
ITERATIONS   <- 100    # number of pROC bootstrap iterations

# Model selection criterion
SELECTION <- "OR_AICc"   # retain models meeting omission threshold, rank by AICc

# ── Step 3: Final model building ──────────────────────────────────────────────

BATCH_FIN  <- "Final_models"          # batch script name
MOD_DIR    <- "Final_Models"          # folder for final model outputs

REP_N      <- 10                      # number of bootstrap replicates
REP_TYPE   <- "Bootstrap"             # replication method
JACKKNIFE  <- TRUE                    # run jackknife variable importance test
OUT_FORMAT <- "logistic"              # Maxent output format

# Projection settings
PROJECT    <- TRUE                    # project model to G_VAR_DIR scenarios
EXT_TYPE   <- "ext_clam"             # extrapolation with clamping
WRITE_MESS <- FALSE                   # do not write MESS maps (MOP used instead)
WRITE_CLAMP <- FALSE                  # do not write clamping grids

# ── Step 4: Final model evaluation ───────────────────────────────────────────

OUT_FEVAL  <- "Final_Models_evaluation"   # folder for final evaluation results

# ── Step 5: MOP extrapolation risk analysis ───────────────────────────────────

# Names of scenario set sub-folders inside G_VAR_DIR to analyse
MOP_SETS   <- c("Set_1")

# G variable directory for MOP comparison (usually same as G_VAR_DIR)
G_VAR_MOP  <- "G_variables"

# Output folder for MOP results
OUT_MOP    <- "MOP_results"

# Reference percentage for MOP: nearest N% of M-space conditions used as reference
MOP_PERCENT <- 10

# Run MOP in parallel? Set TRUE only on a high-memory multi-core machine
MOP_PARALLEL <- FALSE


# ==============================================================================
# Run workflow
# ==============================================================================

if (WORKING_DIR == "") stop("WORKING_DIR is not set. Please update the configuration.")
setwd(WORKING_DIR)
set.seed(RANDOM_SEED)


# ── Step 1: Candidate model calibration ───────────────────────────────────────

cat("\n=== Step 1: Candidate model calibration ===\n")
cat(sprintf("  Feature classes      : %s\n", paste(F_CLAS, collapse = ", ")))
cat(sprintf("  Regularisation range : %.1f – %.1f (%d values)\n",
            min(REG_MULT), max(REG_MULT), length(REG_MULT)))
cat(sprintf("  Total candidate models: %d\n\n",
            length(F_CLAS) * length(REG_MULT)))

kuenm_cal(
  occ.joint   = OCC_JOINT,
  occ.tra     = OCC_TRAIN,
  M.var.dir   = M_VAR_DIR,
  batch       = BATCH_CAL,
  out.dir     = OUT_CAL,
  reg.mult    = REG_MULT,
  f.clas      = F_CLAS,
  args        = NULL,
  maxent.path = MAXENT_PATH,
  wait        = TRUE,
  run         = TRUE
)


# ── Step 2: Candidate model evaluation ────────────────────────────────────────

cat("\n=== Step 2: Candidate model evaluation ===\n")
cat(sprintf("  Selection criterion  : %s\n", SELECTION))
cat(sprintf("  Omission threshold   : %d%%\n", THRESHOLD))
cat(sprintf("  pROC iterations      : %d\n\n", ITERATIONS))

kuenm_ceval(
  path         = OUT_CAL,
  occ.joint    = OCC_JOINT,
  occ.tra      = OCC_TRAIN,
  occ.test     = OCC_TEST,
  batch        = BATCH_CAL,
  out.eval     = OUT_EVAL,
  threshold    = THRESHOLD,
  rand.percent = RAND_PERCENT,
  iterations   = ITERATIONS,
  kept         = FALSE,
  selection    = SELECTION,
  parallel.proc = FALSE
)


# ── Step 3: Final model building ──────────────────────────────────────────────

cat("\n=== Step 3: Final model building ===\n")
cat(sprintf("  Replicates     : %d (%s)\n", REP_N, REP_TYPE))
cat(sprintf("  Output format  : %s\n", OUT_FORMAT))
cat(sprintf("  Extrapolation  : %s\n", EXT_TYPE))
cat(sprintf("  Jackknife      : %s\n\n", JACKKNIFE))

kuenm_mod(
  occ.joint   = OCC_JOINT,
  M.var.dir   = M_VAR_DIR,
  out.eval    = OUT_EVAL,
  batch       = BATCH_FIN,
  rep.n       = REP_N,
  rep.type    = REP_TYPE,
  jackknife   = JACKKNIFE,
  out.dir     = MOD_DIR,
  out.format  = OUT_FORMAT,
  project     = PROJECT,
  G.var.dir   = G_VAR_DIR,
  ext.type    = EXT_TYPE,
  write.mess  = WRITE_MESS,
  write.clamp = WRITE_CLAMP,
  maxent.path = MAXENT_PATH,
  args        = NULL,
  wait        = TRUE,
  run         = TRUE
)


# ── Step 4: Final model evaluation ────────────────────────────────────────────

cat("\n=== Step 4: Final model evaluation (independent test set) ===\n\n")

kuenm_feval(
  path         = MOD_DIR,
  occ.joint    = OCC_JOINT,
  occ.ind      = OCC_IND,
  replicates   = TRUE,
  out.eval     = OUT_FEVAL,
  threshold    = THRESHOLD,
  rand.percent = RAND_PERCENT,
  iterations   = ITERATIONS,
  parallel.proc = FALSE
)


# ── Step 5: MOP extrapolation risk analysis ────────────────────────────────────

cat("\n=== Step 5: MOP extrapolation risk analysis ===\n")
cat(sprintf("  Scenario sets  : %s\n", paste(MOP_SETS, collapse = ", ")))
cat(sprintf("  Reference      : nearest %d%%\n\n", MOP_PERCENT))

kuenm_mmop(
  G.var.dir = G_VAR_MOP,
  M.var.dir = M_VAR_DIR,
  sets.var  = MOP_SETS,
  out.mop   = OUT_MOP,
  percent   = MOP_PERCENT,
  parallel  = MOP_PARALLEL,
  is.swd    = FALSE
)

cat("\n=== Workflow complete ===\n")
cat(sprintf("  Candidate models   : %s\n", OUT_CAL))
cat(sprintf("  Calibration eval   : %s\n", OUT_EVAL))
cat(sprintf("  Final models       : %s\n", MOD_DIR))
cat(sprintf("  Final evaluation   : %s\n", OUT_FEVAL))
cat(sprintf("  MOP results        : %s\n", OUT_MOP))
