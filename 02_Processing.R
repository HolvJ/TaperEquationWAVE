################################################################################
# 02_Processing.R
# SPECIES-LEVEL STEM TAPER FROM MLS POINT-CLOUD DATA - PROCESSING
#
# Purpose   : From the raw per-tree diameter profiles to the final per-species
#             taper models and the two volume functions.
#
#   1. Load tree metadata and diameter profiles, derive DBH, normalise profiles
#   2. Clean the profiles (outlier removal tree by tree)
#   3. Explore the normalised profiles (per species)
#   4. Fit one taper GAM per species, trimming trees that are off the curve
#   5. Diagnostic plots of the fitted tapers
#   6. Taper tables + the two volume functions (examples of use)
#   7. Stem volume of all trees and comparison with the reference volumes
#   8. Optional checks (DBH / height ratio, knot layout cross-validation)
#   9. Export
#
# Requires  : 01_Functions.R (must be in the working directory)
#
# Inputs    : VolumeEquation.csv   tree-level metadata (one row per tree)
#             CSVDiam/<TreeID>PCDiam.csv   per-tree diameter profiles
#             destructive-sample table (only to EXCLUDE those trees from the
#             fit, so the later validation is independent)
#
# Outputs   : species_taper_models.rds         named list of species GAMs
#             species_taper_tables.rds         curve tables (volume function 2)
#             species_taper_parameters.csv     fit statistics per species
#             species_taper_removed_trees.csv  trees left out of the fit
#             profile_cleaning_QC.csv          cleaning summary per tree
#             species_taper_volumes.csv        volumes of all trees
#             species_taper_vol_accuracy_*.csv accuracy vs reference volumes
#             species_taper_assortments.csv    volumes by diameter class
#             taper_*.png                      diagnostic plots
#
# Next      : 03_ScriptValidationDiam.R, 04_ModelValidationAgainstDestructive.R
#             (comparison with the destructive measurements)
#
# TIP       : save this file with UTF-8 encoding (species names contain accents).
################################################################################


# ==============================================================================
# 0. SETTINGS - everything you may need to edit is in this block
# ==============================================================================

source("E:/Justin/EquationCubage/ScriptClean/01_Functions.R")      # packages, default parameters and all functions

# --- 0.1 Paths ---------------------------------------------------------------
WD          <- "E:/Justin/EquationCubage"
META_FILE   <- "VolumeEquation.csv"            # tree metadata (inside WD)
DIAM_DIR    <- "CSVDiam"                       # folder of <TreeID>PCDiam.csv (inside WD)
DEST_FILE   <- "E:/Justin/Interreg/ArtTrois/VolumeEquationPlyn2DegBoul.csv"
# destructive sample (excluded from the fit)
setwd(WD)


# --- 0.2 Species -------------------------------------------------------------
SP_TO_FIT <- c("Bouleau", "Hêtre", "Chênes indigènes","Epicéa commun","Sapin de Douglas")
#SP_TO_FIT <- c("Bouleau", "Hêtre", "Chênes indigènes")
MIN_TREES <- 5     # a species needs at least this many (cleaned) trees to be fitted

# --- 0.3 Data screening ------------------------------------------------------
H_REL_MAX <- 1.05  # keep points up to 105 % of H_tot (tolerance for HPC overshoot)
D_REL_MAX <- 2     # keep points with D / DBH <= 2
USE_PROFILE_CLEANING <- TRUE   # clean_profile(): outlying points inside each profile
#USE_PROFILE_CLEANING <- FALSE   # clean_profile(): outlying points inside each profile
USE_RATIO_FILTER     <- TRUE   # drop whole trees with Htot / (pi * DBH) < H_CBH_MIN
H_CBH_MIN            <- 0.2
H_CBH_SPECIES        <- "Bouleau"
# Cleaning (CLEAN), trimming (TRIM) and GAM (KNOTS_H, GAM_GAMMA, W_ANCHOR,
# GAM_FAMILY) parameters are defined in 01_Functions.R. To change one:
#   CLEAN$k_up <- 3 ;  TRIM$k_high <- 5 ;  GAM_GAMMA <- 1.2

# --- 0.4 Volume settings -----------------------------------------------------
# DBH used to compute volumes. Must be the SAME definition as in the destructive
# validation (04 and 05 use the inventory DBH = circumference / pi).
#   "DBH_inv" = inventory circumference / pi      "DBH_cm" = point-cloud DBH at 1.30 m
DBH_FOR_VOLUME  <- "DBH_inv"
VOL_MAX_M3      <- 15          # reference volumes above this are treated as errors
ASSORT_LIMITS   <- c(20, 7)    # diameter limits (cm) of the volume classes
ASSORT_LIMITS = c(10,7)
# Structure of the size models (see fit_species_taper_size in 01_Functions.R):
SIZE_RANDOM_TREE <- TRUE    # random intercept per tree, s(TreeID, bs = "re")
SIZE_RHO         <- "scan"  # AR(1) correlation along each tree: 0 = none,
# a number in [0, 1) = fixed, "scan" = chosen on a grid
# by minimising the fREML score (slower)
# SIZE_RANDOM_TREE = FALSE and SIZE_RHO = 0 reproduces the previous plain-gam models.
use_new <- SIZE_RANDOM_TREE || !identical(SIZE_RHO, 0)


# --- 0.5 Plots ---------------------------------------------------------------
SAVE_PLOTS <- FALSE
save_plot <- function(p, file, width = 14, height = 9) {
  if (SAVE_PLOTS) ggsave(file, p, width = width, height = height, dpi = 150)
}
library(dagnelie)

SpCode <- getSpeciesCodes()
names(SpCode) <- c("code", "Spec", "Species")             # 3rd column = French species name
SpCode <- SpCode |> distinct(Species, .keep_all = TRUE)   # one code per French name
# Dagnelie volume (tarif3) from CBH (cm), height (m) and species code
dagnelie_vol <- function(cbh, h, code) {
  vapply(seq_along(cbh), function(i) {
    if (is.na(code[i]) || !is.finite(cbh[i]) || !is.finite(h[i])) return(NA_real_)
    tryCatch(as.numeric(tarif3(cbh[i], h[i], code[i])), error = function(e) NA_real_)
  }, numeric(1))
}


# ==============================================================================
# 1. DATA LOADING AND PREPARATION
# ==============================================================================

# --- 1.1 Tree-level metadata -------------------------------------------------

meta_raw <- read.csv2(
  META_FILE,
  header = TRUE, sep = ";", dec = ",", encoding = "latin1",
  stringsAsFactors = FALSE, na.strings = c("NA", "N/A", "")
)




# Remove the trees measured destructively: they are kept aside for validation
dat_dest   <- read.csv2(DEST_FILE)
common_ids <- intersect(unique(meta_raw$TreeID), unique(dat_dest$IdArb))
meta_raw   <- meta_raw[!meta_raw$TreeID %in% common_ids, ]

cat("Raw metadata:", nrow(meta_raw), "trees,", ncol(meta_raw), "columns\n")
cat("Trees excluded because they belong to the destructive sample:",
    length(common_ids), "\n")

# Columns used (names as in the metadata file):
#   Sp            species
#   CBH           inventory circumference at 1.30 m (cm)  -> DBH_inv = CBH / pi
#   HPC           total height from the point cloud (m)
#   VolDagn       Dagnelie reference volume (m3)
#   VolIntegrPC   point-cloud integrated volume (divided by 10000 -> m3)
meta <- meta_raw |>
  mutate(
    TreeID   = as.character(TreeID),
    Species  = Sp,
    DBH_inv  = as.numeric(CBH) / pi,          # cm
    Htot_m   = as.numeric(HPC),               # m
    VolDagn  = as.numeric(VolDagn),
    VolIntgr = as.numeric(VolIntegrPC) / 10000
  ) |>
  filter(!is.na(Htot_m), Htot_m > 0,
         !is.na(DBH_inv), DBH_inv > 0) |>
  dplyr::select(TreeID, Species, DBH_inv, Htot_m, VolDagn, VolIntgr)

cat("Trees with valid Htot and DBH_inv:", nrow(meta), "\n\n")

# Trees of the main data set: CBH = DBH_inv * pi (DBH_inv = CBH / pi)
meta     <- left_join(meta, SpCode[, c("code", "Species")], by = "Species")
meta <- meta[meta$code!=210,]

meta$VolDagn <- dagnelie_vol(meta$DBH_inv * pi, meta$Htot_m, meta$code)

# --- 1.2 Diameter profiles (one file per tree) --------------------------------

csv_files <- list.files(file.path(WD, DIAM_DIR), pattern = "PCDiam\\.csv$",
                        full.names = TRUE)
cat("CSVDiam files found:", length(csv_files), "\n")

cat("Loading diameter profiles ... ")
diam_all <- bind_rows(lapply(csv_files, safe_read_diam))     # TreeID, h, D
cat("done.\n")
cat("  Observations:", nrow(diam_all), "| Trees:", n_distinct(diam_all$TreeID), "\n\n")


# --- 1.3 DBH from the point-cloud profile --------------------------------------
# D at 1.30 m is interpolated from each tree's own profile. This is more
# consistent than the tape measurement (different date, method or reference
# height). Trees whose profile does not bracket 1.30 m fall back to DBH_inv.

dbh_pc <- diam_all |>
  group_by(TreeID) |>
  summarise(
    DBH_pc = {
      if (min(h) <= 1.30 && max(h) >= 1.30) {
        val <- approx(h, D, xout = 1.30, rule = 1)$y     # rule = 1: no extrapolation
        ifelse(is.finite(val) && val > 0, val, NA_real_)
      } else NA_real_
    },
    .groups = "drop"
  )

cat("PC-derived DBH:    ", sum(!is.na(dbh_pc$DBH_pc)), "trees\n")
cat("Inventory fallback:", sum( is.na(dbh_pc$DBH_pc)), "trees\n\n")

meta <- meta |>
  left_join(dbh_pc, by = "TreeID") |>
  mutate(
    DBH_cm     = if_else(!is.na(DBH_pc) & DBH_pc > 0, DBH_pc, DBH_inv),
    DBH_source = if_else(!is.na(DBH_pc) & DBH_pc > 0, "PC_1.3m", "Inventory"),
    DBH_ratio  = DBH_cm / DBH_inv                         # PC DBH / inventory DBH
  )
## meta$DBH_cm <- meta$DBH_inv
## meta$DBH_ratio <- 1

# --- 1.4 Normalised coordinates -------------------------------------------------
#   h_rel = h / Htot_m    relative height   (0 = ground, 1 = tip)
#   d_rel = D / DBH_cm    relative diameter (about 1 at breast height)

diam_norm <- diam_all |>
  inner_join(dplyr::select(meta, TreeID, Species, DBH_cm, Htot_m), by = "TreeID") |>
  filter(!is.na(DBH_cm), DBH_cm > 0, !is.na(Htot_m), Htot_m > 0) |>
  mutate(h_rel = h / Htot_m,
         d_rel = D / DBH_cm) |>
  filter(h_rel >= 0, h_rel <= H_REL_MAX,
         d_rel >= 0, d_rel <= D_REL_MAX)

n_orphan <- length(setdiff(unique(diam_all$TreeID), meta$TreeID))
if (n_orphan > 0)
  cat("Note:", n_orphan, "profile files have no matching (or retained) metadata row.\n\n")


# ==============================================================================
# 2. PROFILE CLEANING (tree by tree, see clean_profile() in 01_Functions.R)
# ==============================================================================

# --- 2.1 Filter 1: outlying points in each profile (optional) ----------------------
# Without it every valid point is kept (keep = TRUE, no smoothed profile).
if (USE_PROFILE_CLEANING) {
  diam_flagged <- bind_rows(
    lapply(split(diam_norm, diam_norm$TreeID), clean_profile)
  )
} else {
  cat("Profile cleaning switched off (USE_PROFILE_CLEANING = FALSE).\n")
  diam_flagged <- diam_norm |>
    mutate(keep = is.finite(h) & is.finite(D) & D > 0, D_smooth = NA_real_)
}

# --- 2.2 Filter 2: height / girth ratio per tree (optional) ------------------------
# ratio_H_CBH = Htot_m / (pi * DBH_cm): metres of height per cm of circumference.
# It is always computed (to check the distribution below); trees below H_CBH_MIN are
# dropped only if USE_RATIO_FILTER = TRUE, and only for the species in H_CBH_SPECIES.
diam_flagged <- diam_flagged |>
  mutate(ratio_H_CBH = Htot_m / (pi * DBH_cm))

# --- 2.3 Quality-control table: one row per tree ---------------------------------------
# A tree is dropped entirely if (drop_reason, in this order of priority):
#   "H/CBH ratio"              ratio below H_CBH_MIN (only if USE_RATIO_FILTER; species in H_CBH_SPECIES only)
#   "too few points"           fewer than CLEAN$min_pts valid points
#   "too many points removed"  more than CLEAN$max_removed of its points flagged
#                              (only if USE_PROFILE_CLEANING)
tree_qc <- diam_flagged |>
  group_by(TreeID) |>
  summarise(
    n_raw       = n(),
    n_kept      = sum(keep),
    pct_removed = 100 * (1 - n_kept / n_raw),
    ratio_H_CBH = first(ratio_H_CBH),
    .groups     = "drop"
  ) |>
  left_join(dplyr::select(meta, TreeID, Species), by = "TreeID") |>
  mutate(
    bad_ratio        = USE_RATIO_FILTER & Species %in% H_CBH_SPECIES &
                       !is.na(ratio_H_CBH) & ratio_H_CBH < H_CBH_MIN,
    too_few          = n_kept < CLEAN$min_pts,
    too_many_removed = USE_PROFILE_CLEANING & pct_removed / 100 > CLEAN$max_removed,
    dropped_tree     = bad_ratio | too_few | too_many_removed,
    drop_reason      = case_when(bad_ratio        ~ "H/CBH ratio",
                                 too_few          ~ "too few points",
                                 too_many_removed ~ "too many points removed",
                                 TRUE             ~ NA_character_)
  ) |>
  dplyr::select(-bad_ratio, -too_few, -too_many_removed)


cat("===== Profile cleaning summary =====\n")
cat("Trees:", nrow(tree_qc), "| dropped entirely:", sum(tree_qc$dropped_tree), "\n")
cat("Points removed (kept trees only):",
    round(mean(tree_qc$pct_removed[!tree_qc$dropped_tree]), 1), "% on average\n\n")

print(
  tree_qc |>
    group_by(Species) |>
    summarise(n_trees     = n(),
              n_dropped   = sum(dropped_tree),
              mean_pct_rm = round(mean(pct_removed), 1),
              max_pct_rm  = round(max(pct_removed), 1),
              .groups = "drop") |>
    arrange(desc(mean_pct_rm)),
  n = Inf
)

write.csv(tree_qc, "profile_cleaning_QC.csv", row.names = FALSE)

# Keep only retained points of retained trees
diam_norm <- diam_flagged |>
  filter(keep, !TreeID %in% tree_qc$TreeID[tree_qc$dropped_tree])

cat("Cleaned dataset:", nrow(diam_norm), "observations |",
    n_distinct(diam_norm$TreeID), "trees\n\n")

# Visual check of the cleaning on a few random trees
# (grey = kept, red = removed, green = smoothed profile)
#set.seed(45)
ids_plot <- sample(unique(diam_flagged$TreeID),
                   min(12, n_distinct(diam_flagged$TreeID)))

p_clean <- ggplot(filter(diam_flagged, TreeID %in% ids_plot), aes(x = h)) +
  geom_point(aes(y = D, colour = keep), size = 1.1, alpha = 0.8) +
  geom_line(data = ~ filter(.x, keep), aes(y = D_smooth),
            colour = "#1a9850", linewidth = 0.8) +
  scale_colour_manual(values = c(`TRUE` = "grey40", `FALSE` = "#d73027"),
                      labels = c(`TRUE` = "kept", `FALSE` = "removed"), name = NULL) +
  facet_wrap(~ TreeID, scales = "free") +
  labs(x = "Height (m)", y = "Diameter (cm)",
       title = "Raw PC diameters (grey = kept, red = removed) and smoothed profile (green)") +
  theme_bw(base_size = 9)
save_plot(p_clean, "taper_00_cleaning_check.png")
print(p_clean)


# ==============================================================================
# 3. SPECIES SAMPLE SIZE AND EXPLORATORY PLOTS
# ==============================================================================

sp_summary <- diam_norm |>
  group_by(Species) |>
  summarise(
    n_trees  = n_distinct(TreeID),
    n_obs    = n(),
    med_DBH  = round(median(DBH_cm, na.rm = TRUE), 1),
    med_Htot = round(median(Htot_m, na.rm = TRUE), 1),
    .groups  = "drop"
  ) |>
  arrange(desc(n_trees))

cat("===== Observations per species =====\n")
print(sp_summary, n = Inf)

# Species actually fitted: requested AND enough trees
sp_to_fit <- intersect(SP_TO_FIT, sp_summary$Species[sp_summary$n_trees >= MIN_TREES])
cat("\nSpecies fitted:", paste(sp_to_fit, collapse = ", "), "\n\n")

diam_eda <- diam_norm |>
  filter(Species %in% sp_to_fit) |>
  group_by(Species) |>
  mutate(DBH_norm = (DBH_cm - min(DBH_cm)) / (max(DBH_cm) - min(DBH_cm))) |>
  ungroup()

# (a) All points, coloured by relative DBH of the tree
p_raw <- ggplot(diam_eda, aes(h_rel, d_rel, group = TreeID, colour = DBH_norm)) +
  geom_point(alpha = 0.20, size = 1) +
  scale_colour_gradient(low = "red", high = "yellow", name = "Relative DBH") +
  facet_wrap(~ Species, scales = "free_y", ncol = 4) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, NA)) +
  labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
       title = "Normalised taper profiles, all trees") +
  theme_bw(base_size = 9)
save_plot(p_raw, "taper_01_raw_profiles.png")
print(p_raw)

# (b) Median profile with inter-quartile ribbon (0.05 relative-height bins)
taper_summary <- diam_eda |>
  mutate(h_bin = round(h_rel * 20) / 20) |>
  group_by(Species, h_bin) |>
  summarise(d_med = median(d_rel),
            d_q25 = quantile(d_rel, 0.25),
            d_q75 = quantile(d_rel, 0.75),
            .groups = "drop")

p_median <- ggplot(taper_summary, aes(h_bin)) +
  geom_ribbon(aes(ymin = d_q25, ymax = d_q75), fill = "#4575b4", alpha = 0.25) +
  geom_line(aes(y = d_med), colour = "#4575b4", linewidth = 0.9) +
  facet_wrap(~ Species, ncol = 4) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
       title = "Median taper per species (ribbon = IQR)") +
  theme_bw(base_size = 9)
save_plot(p_median, "taper_02_median_profiles.png")
print(p_median)


# ==============================================================================
# 4. SPECIES TAPER FITTING (GAM + removal of off-curve trees)
# ==============================================================================
# One GAM per species: d_rel ~ s(h_rel). Trees whose whole profile lies too far
# above or below the species curve (typically a wrong DBH) are removed and the
# curve refitted (see fit_species_taper_robust() and TRIM in 01_Functions.R).

cat("===== SPECIES-LEVEL TAPER FITTING (GAM + tree trimming) =====\n\n")

species_mods   <- list()   # named list of gam objects
species_pars   <- list()   # fit statistics per species
species_curves <- list()   # predicted curves, for plots
removed_list   <- list()   # trees removed per species
zhist_list     <- list()   # first-pass tree z-scores, for the histogram

for (sp in sp_to_fit) {
  
  sp_data <- filter(diam_norm, Species == sp)
  
  mod <- fit_species_taper_robust(sp_data, sp)
  species_mods[[sp]] <- mod
  if (is.null(mod)) next
  
  removed_list[[sp]] <- mod$removed_trees |> mutate(Species = sp)
  zhist_list[[sp]]   <- mod$tree_resid0   |> mutate(Species = sp)
  
  # Goodness of fit on the KEPT trees only (tip pseudo-observations excluded)
  kept        <- filter(sp_data, TreeID %in% mod$kept_trees)
  fitted_full <- as.numeric(predict(mod, newdata = data.frame(h_rel = kept$h_rel)))
  resids_full <- kept$d_rel - fitted_full
  ss_res <- sum(resids_full^2)
  ss_tot <- sum((kept$d_rel - mean(kept$d_rel))^2)
  sm     <- summary(mod)
  
  species_pars[[sp]] <- tibble(
    Species   = sp,
    n_trees   = n_distinct(kept$TreeID),
    n_removed = nrow(mod$removed_trees),
    n_obs     = nrow(kept),
    edf       = unname(sm$s.table[1, "edf"]),   # effective d.o.f. of the spline
    dev_expl  = sm$dev.expl,
    RMSE_drel = sqrt(mean(resids_full^2)),
    R2        = 1 - ss_res / ss_tot
  )
  
  # Predicted curve over [0, 1]
  h_seq <- seq(0, 1, length.out = 300)
  d_seq <- pmax(as.numeric(predict(mod, newdata = data.frame(h_rel = h_seq))), 0)
  species_curves[[sp]] <- tibble(Species = sp, h_rel = h_seq, d_rel = d_seq)
  
  # A GAM does not enforce monotonicity: warn if the curve rises above h_rel 0.10
  n_up <- sum(diff(d_seq[h_seq > 0.10]) > 1e-3)
  
  cat(sprintf(
    "  %-20s trees kept=%3d removed=%3d | R2=%6.4f | RMSE=%6.4f | edf=%5.2f%s\n",
    sp, n_distinct(kept$TreeID), nrow(mod$removed_trees),
    1 - ss_res / ss_tot, sqrt(mean(resids_full^2)), sm$s.table[1, "edf"],
    if (n_up > 0) sprintf(" | WARNING: curve rises on %d grid steps above h_rel 0.10", n_up) else ""
  ))
}

pars_tab  <- bind_rows(species_pars)
curves_df <- bind_rows(species_curves)
fitted_sp <- names(species_mods)        # species with a successful fit

cat("\n===== SPECIES TAPER SUMMARY =====\n")
print(pars_tab |> arrange(desc(n_removed)), n = Inf)


# --- 4.1 Which trees were left out, and why? -----------------------------------

removed_all <- bind_rows(removed_list)

if (nrow(removed_all) > 0) {
  removed_all <- removed_all |>
    left_join(dplyr::select(meta, TreeID, DBH_cm, DBH_inv, DBH_source, Htot_m),
              by = "TreeID") |>
    mutate(DBH_ratio = DBH_cm / DBH_inv) |>
    dplyr::select(Species, TreeID, pass, n_obs, mean_res, z,
                  DBH_cm, DBH_inv, DBH_ratio, DBH_source, Htot_m)
} else {
  removed_all <- tibble(Species = character(), TreeID = character(),
                        pass = numeric(), n_obs = integer(), mean_res = numeric(),
                        z = numeric(), DBH_cm = numeric(), DBH_inv = numeric(),
                        DBH_ratio = numeric(), DBH_source = character(),
                        Htot_m = numeric())
}

cat("\n===== Trees left out of the species curves =====\n")
print(removed_all |> arrange(Species, z), n = 40)

## If removed trees have a DBH_ratio well above 1, their PC diameter at 1.30 m is
## inflated (the normaliser is wrong, not the stem).
#cat("\nMedian DBH_pc / DBH_inventory - removed vs kept trees:\n")
#print(
#  meta |>
#    mutate(group = ifelse(TreeID %in% removed_all$TreeID, "removed", "kept")) |>
#    filter(Species %in% fitted_sp) |>
#    group_by(Species, group) |>
#    summarise(n = n(), median_ratio = round(median(DBH_ratio, na.rm = TRUE), 3),
#              .groups = "drop") |>
#    tidyr::pivot_wider(names_from = group, values_from = c(n, median_ratio)),
#  n = Inf
#)

# Two versions of the normalised data:
#   diam_norm_all : every cleaned tree (use for later individual-vs-species work)
#   diam_norm     : trees kept in the species fits (use for plots / diagnostics)
diam_norm_all <- diam_norm
diam_norm     <- filter(diam_norm_all, !TreeID %in% removed_all$TreeID)


# ==============================================================================
# 5. DIAGNOSTIC PLOTS OF THE FITTED TAPERS
# ==============================================================================

obs_fitted <- filter(diam_norm, Species %in% fitted_sp)

# --- 5.1 Kept trees (grey), removed trees (orange), species curve (red) ---------
p_trim <- ggplot() +
  geom_line(data = obs_fitted,
            aes(h_rel, d_rel, group = TreeID),
            colour = "grey55", alpha = 0.15, linewidth = 0.25) +
  geom_line(data = semi_join(filter(diam_norm_all, Species %in% fitted_sp),
                             removed_all, by = "TreeID"),
            aes(h_rel, d_rel, group = TreeID),
            colour = "#ff7f00", alpha = 0.55, linewidth = 0.35) +
  geom_line(data = curves_df, aes(h_rel, d_rel),
            colour = "#d62728", linewidth = 1.1) +
  facet_wrap(~ Species, ncol = 4, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, NA)) +
  labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
       title = "Species taper (red) | kept trees (grey) | trees left out (orange)") +
  theme_bw(base_size = 9)
save_plot(p_trim, "taper_03_fitted_curves.png")
print(p_trim)


# --- 5.2 First-pass tree offsets: use it to tune TRIM$k_low / TRIM$k_high --------
z_df <- bind_rows(zhist_list)

p_z <- ggplot(z_df, aes(z)) +
  geom_histogram(bins = 40, fill = "#4575b4", colour = "white") +
  geom_vline(xintercept = c(-TRIM$k_low, TRIM$k_high),
             colour = "red", linetype = "dashed") +
  facet_wrap(~ Species, scales = "free_y", ncol = 4) +
  labs(x = "Robust z-score of tree mean residual (first pass)", y = "Trees",
       title = "Tree-level offset from the species curve (dashed = trimming thresholds)") +
  theme_bw(base_size = 9)
save_plot(p_z, "taper_03b_tree_offsets.png", width = 14, height = 8)
print(p_z)

# --- 5.3 Residuals (kept trees) ----------------------------------------------------
resid_df <- bind_rows(lapply(fitted_sp, function(sp) {
  dat <- filter(diam_norm, Species == sp)
  mutate(dat,
         fitted = as.numeric(predict(species_mods[[sp]],
                                     newdata = data.frame(h_rel = dat$h_rel))),
         resid  = d_rel - fitted)
}))

# residuals vs fitted value (pattern check)
p_resid <- ggplot(resid_df, aes(fitted, resid)) +
  geom_point(alpha = 0.12, size = 1, colour = "#4575b4") +
  geom_hline(yintercept = 0, colour = "red", linewidth = 0.7) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "orange", linewidth = 0.7, linetype = "dashed") +
  facet_wrap(~ Species, ncol = 4, scales = "free") +
  labs(x = "Fitted d_rel", y = "Residual (obs - fitted)",
       title = "Species taper - residuals vs. fitted values") +
  theme_bw(base_size = 9)
save_plot(p_resid, "taper_04_residuals.png")
print(p_resid)

# residuals vs relative height (height-bias check)
p_resid_h <- ggplot(resid_df, aes(h_rel, resid)) +
  geom_point(alpha = 0.12, size = 0.6, colour = "#4575b4") +
  geom_hline(yintercept = 0, colour = "red", linewidth = 0.7) +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE,
              colour = "orange", linewidth = 0.7, linetype = "dashed") +
  facet_wrap(~ Species, ncol = 4, scales = "free_y") +
  labs(x = "Relative height (h_rel)", y = "Residual (obs - fitted)",
       title = "Species taper - residuals vs. relative height") +
  theme_bw(base_size = 9)
save_plot(p_resid_h, "taper_04b_residuals_vs_height.png")
print(p_resid_h)

# --- 5.4 All species curves on one panel -------------------------------------------
p_allsp <- ggplot(curves_df, aes(h_rel, d_rel, colour = Species)) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 1, linetype = "dotted", colour = "grey50", linewidth = 0.5) +
  annotate("text", x = 0.02, y = 1.03, label = "D = DBH",
           size = 2.8, colour = "grey40", hjust = 0) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, NA)) +
  labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
       title = "Species taper curves - normalised comparison", colour = NULL) +
  theme_bw(base_size = 11)
save_plot(p_allsp, "taper_05_species_comparison.png", width = 12, height = 7)
print(p_allsp)


# ==============================================================================
# 6. TAPER TABLES AND THE TWO VOLUME FUNCTIONS
# ==============================================================================
# The tables are required by predict_sp_volume_diam() and predict_sp_assortments()
# (default argument `tables = taper_tables`). Rebuild them if species_mods changes.

taper_tables <- build_taper_tables(species_mods)

# --- Examples of use (replace with your own values) ------------------------------------

ex_sp <- fitted_sp[1]

# Diameter along the stem of a tree of DBH 35 cm and height 28 m
cat("\n===== EXAMPLE - diameter profile:", ex_sp, "| DBH 35 cm, H 28 m =====\n")
print(round(predict_sp_diam(h_m = seq(0, 28, by = 2), DBH_cm = 35, Htot_m = 28,
                            sp_mod = species_mods[[ex_sp]]), 3))

# Volume function 1: total stem volume (m3)
cat("\n===== EXAMPLE - total volume (m3):", ex_sp, "| DBH 35 cm, H 28 m =====\n")
print(predict_sp_volume(DBH_cm = 35, Htot_m = 28, sp_mod = species_mods[[ex_sp]]))

# Volume function 2: volume between two diameters (m3)
#   base -> 20 cm | 20 -> 7 cm | 7 cm -> tip | total
cat("\n===== EXAMPLE - volume by diameter class:", ex_sp, "=====\n")
print(predict_sp_assortments(DBH_cm = 35, Htot_m = 28, Species = ex_sp,
                             limits = ASSORT_LIMITS))
# A single section, e.g. from 20 cm down to 7 cm:
#   predict_sp_volume_diam(35, 28, ex_sp, d_start_cm = 20, d_end_cm = 7)


# ==============================================================================
# 7. STEM VOLUME OF ALL TREES AND COMPARISON WITH REFERENCE VOLUMES
# ==============================================================================
# Volume of each tree from the species taper (volume function 1), compared with:
#   VolDagn   Dagnelie reference tariff volume
#   VolIntgr  volume integrated from the point cloud

cat("\n===== VOLUME ESTIMATION FROM SPECIES TAPER =====\n")

vol_est <- meta |>
  mutate(DBH_vol = .data[[DBH_FOR_VOLUME]]) |>
  filter(!is.na(DBH_vol), !is.na(Htot_m), Species %in% fitted_sp) |>
  mutate(
    VolSpTaper = mapply(
      function(dbh, ht, sp) {
        tryCatch(predict_sp_volume(dbh, ht, species_mods[[sp]]),
                 error = function(e) NA_real_)
      },
      DBH_vol, Htot_m, Species
    )
  ) |>
  filter(!is.na(VolSpTaper))

cat("Trees with a species-taper volume:", nrow(vol_est), "\n")

# Accuracy against each reference (overall, then per species)
#   Bias = mean(taper - ref)   RelBias_pc = mean relative error in %
#   RMSE  = root mean square error   RelRMSE_pc = relative RMSE in %
vol_accuracy <- function(df, ref, by_species) {
  df <- df |> filter(!is.na(.data[[ref]]), .data[[ref]] > 0, .data[[ref]] < VOL_MAX_M3)
  if (by_species) df <- group_by(df, Species)
  df |>
    summarise(
      n          = n(),
      Bias_m3    = mean(VolSpTaper - .data[[ref]]),
      RelBias_pc = mean((VolSpTaper - .data[[ref]]) / .data[[ref]]) * 100,
      RMSE_m3    = sqrt(mean((VolSpTaper - .data[[ref]])^2)),
      RelRMSE_pc = sqrt(mean(((VolSpTaper - .data[[ref]]) / .data[[ref]])^2)) * 100,
      .groups    = "drop"
    )
}

for (ref in c("VolDagn", "VolIntgr")) {
  cat("\n--- Overall accuracy vs", ref, "---\n")
  print(vol_accuracy(vol_est, ref, by_species = FALSE))
  
  acc_sp <- vol_accuracy(vol_est, ref, by_species = TRUE) |> arrange(desc(RelRMSE_pc))
  cat("\n--- Per-species accuracy vs", ref, "---\n")
  print(acc_sp, n = Inf)
  write.csv(acc_sp, paste0("species_taper_vol_accuracy_", ref, ".csv"), row.names = FALSE)
}

# Scatter: taper volume vs reference volumes
vol_long <- vol_est |>
  tidyr::pivot_longer(c(VolDagn, VolIntgr), names_to = "Reference", values_to = "VolRef") |>
  filter(!is.na(VolRef), VolRef > 0, VolRef < VOL_MAX_M3)

p_vol <- ggplot(vol_long, aes(VolRef, VolSpTaper, colour = Species)) +
  geom_point(alpha = 0.65, size = 2) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "red") +
  facet_wrap(~ Reference) +
  labs(x = "Reference volume (m3)", y = "Species taper volume (m3)",
       title = "Species-taper volume vs reference volumes", colour = NULL) +
  theme_bw(base_size = 11)
save_plot(p_vol, "taper_06_volume_vs_reference.png", width = 12, height = 6)
print(p_vol)

# Volume by diameter class for every tree (volume function 2)
vol_assort <- predict_sp_assortments(
  DBH_cm  = vol_est$DBH_vol,
  Htot_m  = vol_est$Htot_m,
  Species = vol_est$Species,
  limits  = ASSORT_LIMITS
)
vol_assort <- bind_cols(TreeID = vol_est$TreeID, vol_assort)
cat("\nVolume by diameter class (first rows):\n")
print(head(vol_assort))


# ==============================================================================
# 8. OPTIONAL CHECKS
# ==============================================================================

# --- 8.1 DBH_pc / Htot_m ratio: detects inflated point-cloud diameters ------------------
# Unusually high ratios (thick but short stems) usually mean a wrong DBH_pc.
# Dashed red lines = 5th, 50th and 95th percentiles. Use it to decide on
# a screening threshold or to filter trees; nothing is filtered here.
vol_ratio <- vol_est |> mutate(CpDbHt = DBH_pc / Htot_m)

p_ratio <- ggplot(vol_ratio, aes(CpDbHt)) +
  geom_density(fill = "#4575b4", colour = "#4575b4", alpha = 0.4, na.rm = TRUE) +
  geom_rug(alpha = 0.15, na.rm = TRUE) +
  facet_wrap(~ Species, scales = "free") +
  labs(x = "DBH_pc / Htot_m  (cm per m)", y = "Density",
       title = "Distribution of DBH_pc / Htot_m per species") +
  theme_bw(base_size = 11)
print(p_ratio)

# --- 8.2 Knot layout / smoothing: tree-grouped cross-validation -------------------------
# Compares knot layouts on one species (slow). Set to TRUE to run.
RUN_KNOT_CV <- FALSE

if (RUN_KNOT_CV) {
  sp_test   <- sp_to_fit[1]
  knot_sets <- list(
    coarse     = c(0, 0.05, 0.15, 0.30, 0.50, 0.70, 0.90, 1.05),
    base_dense = KNOTS_H,
    very_dense = c(0, 0.0025, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05,
                   0.06, 0.08, 0.10, 0.125, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45,
                   0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1, 1.05)
  )
  cv_tab <- purrr::map_dfr(names(knot_sets), function(nm)
    cv_taper_gam(filter(diam_norm, Species == sp_test), knot_sets[[nm]]) |>
      mutate(knots = nm, n_knots = length(knot_sets[[nm]])))
  print(cv_tab)
}


# ==============================================================================
# 9. EXPORT
# ==============================================================================

write.csv(pars_tab,    "species_taper_parameters.csv",    row.names = FALSE)
write.csv(removed_all, "species_taper_removed_trees.csv", row.names = FALSE)
write.csv(vol_est,     "species_taper_volumes.csv",       row.names = FALSE)
write.csv(vol_assort,  "species_taper_assortments.csv",   row.names = FALSE)

# Model objects for 04 / 05 (and any later use)
saveRDS(species_mods, "species_taper_models.rds")
saveRDS(taper_tables, "species_taper_tables.rds")

cat("\n===== DONE =====\n")
cat("Models (RDS)   : species_taper_models.rds, species_taper_tables.rds\n")
cat("Tables         : species_taper_parameters.csv, species_taper_removed_trees.csv,\n")
cat("                 species_taper_volumes.csv, species_taper_assortments.csv,\n")
cat("                 species_taper_vol_accuracy_VolDagn.csv / _VolIntgr.csv,\n")
cat("                 profile_cleaning_QC.csv\n")
cat("Plots          : taper_00 ... taper_06 (.png) if SAVE_PLOTS = TRUE\n")
cat("Next step      : run 03_ScriptValidationDiam.R, then 04_ModelValidationAgainstDestructive.R\n")





# ==============================================================================
# 9b. SUPPLEMENTARY: RECOMPUTE THE DAGNELIE REFERENCE VOLUMES (tarif3)
# ==============================================================================
#
# NOTE: this runs AFTER sections 7 and 10, so the accuracy tables "vs VolDagn" above
# still use the VolDagn of the metadata file. Move this block before section 7 if
# they should use the recomputed values.


# Destructive sample
DatDestCode         <- left_join(dat_dest, SpCode[, c("code", "Species")], by = c("Sp" = "Species"))
DatDestCode$VolDagn <- dagnelie_vol(as.numeric(DatDestCode$CBH), as.numeric(DatDestCode$HPC),
                                    DatDestCode$code)

# Bouleau: Dagnelie and point-cloud volumes vs destructive volume
DatBoul <- subset(DatDestCode, DatDestCode$Sp == "Bouleau")
DatBoul$VolDagn         <- as.numeric(DatBoul$VolDagn)
DatBoul$VolumeDestruct  <- as.numeric(DatBoul$VolumeDestruct)
DatBoul$Residuals_Dagn  <- DatBoul$VolDagn - DatBoul$VolumeDestruct
DatBoul$Residuals_IntegrPC <- as.numeric(DatBoul$VolIntegrPC) / 10000 - DatBoul$VolumeDestruct
DatBoul <- DatBoul[-which(abs(DatBoul$Residuals_IntegrPC)==max(abs(DatBoul$Residuals_IntegrPC))),]

op <- par(mfrow = c(1, 2))
plot(DatBoul$VolumeDestruct, DatBoul$VolDagn, xlim = c(0, 4), ylim = c(0, 4),
     xlab = "Destructive volume (m3)", ylab = "Dagnelie volume (m3)"); abline(0, 1)
plot(DatBoul$VolumeDestruct, as.numeric(DatBoul$VolIntegrPC) / 10000, xlim = c(0, 4), ylim = c(0, 4),
     xlab = "Destructive volume (m3)", ylab = "Point-cloud volume (m3)"); abline(0, 1)
plot(DatBoul$VolumeDestruct, DatBoul$Residuals_Dagn, ylim = c(-1.5, 1.5),
     xlab = "Destructive volume (m3)", ylab = "Dagnelie - destructive (m3)"); abline(0, 0)
plot(DatBoul$VolumeDestruct, DatBoul$Residuals_IntegrPC, ylim = c(-1.5, 1.5),
     xlab = "Destructive volume (m3)", ylab = "Point cloud - destructive (m3)"); abline(0, 0)
par(op)

cat("\n===== BOULEAU: error vs destructive volume =====\n")
print(data.frame(
  Reference = c("Dagnelie", "Point cloud"),
  Bias_m3   = c(mean(DatBoul$Residuals_Dagn, na.rm = TRUE), mean(DatBoul$Residuals_IntegrPC, na.rm = TRUE)),
  SD   = c(sd(DatBoul$Residuals_Dagn, na.rm = TRUE), sd(DatBoul$Residuals_IntegrPC, na.rm = TRUE)),
  RMSE_m3   = c(sqrt(mean(DatBoul$Residuals_Dagn^2, na.rm = TRUE)),
                sqrt(mean(DatBoul$Residuals_IntegrPC^2, na.rm = TRUE)))))




SP_RENAME <- c("Chêne rouge d'Amérique" = "Chênes indigènes",
               "Epicea"                 = "Epicéa commun",
               "Douglas"                = "Sapin de Douglas")
dat_dest_sp <- dat_dest
for (old in names(SP_RENAME)) dat_dest_sp$Sp[dat_dest_sp$Sp == old] <- SP_RENAME[[old]]

DatDestCode         <- left_join(dat_dest_sp, SpCode[, c("code", "Species")], by = c("Sp" = "Species"))
DatDestCode$VolDagn <- dagnelie_vol(as.numeric(DatDestCode$CBH), as.numeric(DatDestCode$HPC),
                                    DatDestCode$code)






# Bias, SD and RMSE (m3) vs the destructive volume, per species and reference
SP_FIVE <- c("Chênes indigènes", "Epicéa commun", "Sapin de Douglas", "Hêtre", "Bouleau")

err_long <- DatDestCode |>
  filter(Sp %in% SP_FIVE) |>
  transmute(Species     = Sp,
            obs         = as.numeric(VolumeDestruct),
            Dagnelie    = as.numeric(VolDagn) - obs,                      # pred - obs
            Point_cloud = as.numeric(VolIntegrPC) / 10000 - obs) |>
  tidyr::pivot_longer(c(Dagnelie, Point_cloud), names_to = "Reference", values_to = "err") |>
  filter(is.finite(err))

# Optional: drop the single largest point-cloud error of a species (as done for Bouleau)
# err_long <- err_long |> group_by(Species, Reference) |>
#   filter(!(Reference == "Point_cloud" & abs(err) == max(abs(err)))) |> ungroup()

err_tab <- err_long |>
  group_by(Species, Reference) |>
  summarise(n        = n(),
            Bias_m3  = mean(err),
            SD_m3    = sd(err),
            RMSE_m3  = sqrt(mean(err^2)),
            Bias_pct = 100 * mean(err) / mean(obs[is.finite(err)]),   # % of mean observed volume
            .groups = "drop") |>
  mutate(Species = factor(Species, levels = SP_FIVE)) |>
  arrange(Species, Reference)

cat("\n===== ERROR vs DESTRUCTIVE VOLUME (pred - obs), all species =====\n")
print(err_tab |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)
write.csv(err_tab, "dagnelie_vs_pointcloud_error.csv", row.names = FALSE)
# ==============================================================================
# 10. SIZE-DEPENDENT TAPER: DBH AND / OR TOTAL HEIGHT AS COVARIATES
# ==============================================================================
# EXPERIMENTAL. Question: does the relative shape of the stem change with the
# tree's DBH and / or total height (allometry changing with age and size)?
# Models compared on each species (details in section 8 of 01_Functions.R):
#
#   M0   species curve                                 (section 4 above)
#   M1   one curve per DBH class
#   M2a  varying-coefficient GAM, DBH correction only
#   M2b  varying-coefficient GAM, height correction only
#   M2c  varying-coefficient GAM, DBH + height corrections
#

# --- 10.0 Settings --------------------------------------------------------------------------

MIN_TREES_SIZE   <- 30      # species with fewer (kept) trees are not tested
BEST_SIZE_MODEL  <- "DBH_H" # size model used for the effect plots and volumes below:
#   "DBH" (M2a) | "H" (M2b) | "DBH_H" (M2c)
RUN_SIZE_CV      <- TRUE    # cross-validation is the slowest step; FALSE to skip

sp_n    <- diam_norm |> group_by(Species) |> summarise(n = n_distinct(TreeID), .groups = "drop")
sp_size <- intersect(sp_n$Species[sp_n$n >= MIN_TREES_SIZE], names(species_mods))

cat("\n===== SIZE-EFFECT TEST - species with >=", MIN_TREES_SIZE, "trees:",
    paste(sp_size, collapse = ", "), "\n")

  # --- 10.1 Fit the size-dependent models on all kept trees -----------------------------------------
  
  size_mods  <- list()    # size_mods[[species]]$DBH / $H / $DBH_H  (M2a / M2b / M2c)
  class_mods <- list()    # class_mods[[species]]                    (M1)
  
  for (sp in sp_size) {
    
    sp_data <- filter(diam_norm, Species == sp)
    
    class_mods[[sp]] <- fit_species_taper_classes(sp_data, sp, fallback = species_mods[[sp]])
    size_args <- list(random_tree = SIZE_RANDOM_TREE, rho = SIZE_RHO,rho_grid=seq(0.5,0.95, by = 0.05))
    fit_sz <- function(use_dbh, use_h)
      do.call(fit_species_taper_size,
              c(list(sp_data = sp_data, sp_name = sp, use_dbh = use_dbh, use_h = use_h),
                size_args))
    size_mods[[sp]]  <- list(
      DBH   = fit_sz(TRUE,  FALSE),
      H     = fit_sz(FALSE, TRUE),
      DBH_H = fit_sz(TRUE,  TRUE)
    )
    
    # rho chosen for each size model (and the lag-1 residual autocorrelation of the
    # rho = 0 fit, for reference); plot the scan with plot(rho_scan$rho, rho_scan$score)
    if (use_new) {
      cat("rho used:", paste(names(size_mods[[sp]]),
                             sapply(size_mods[[sp]], function(m) if (is.null(m)) NA else round(m$rho, 2)),
                             sep = " = ", collapse = " | "), "\n")
      m_dh <- size_mods[[sp]]$DBH_H
      if (!is.null(m_dh) && !is.null(m_dh$rho_scan)) {
        cat("rho_acf (lag-1 residual autocorrelation, rho = 0 fit) =", round(m_dh$rho_acf, 3),
            "| rho_opt (fREML) =", m_dh$rho, "\n")
        plot(m_dh$rho_scan$rho, m_dh$rho_scan$score, type = "b",
             xlab = "rho", ylab = "fREML score", main = paste(sp, "- rho scan (DBH + H model)"))
      }
    }
    
    cat("\n--- ", sp, " --- trees per DBH class: ",
        paste(class_mods[[sp]]$labels, class_mods[[sp]]$n_trees, sep = " n=", collapse = " | "),
        "\n", sep = "")
    
    m_best <- size_mods[[sp]][[BEST_SIZE_MODEL]]
    if (!is.null(m_best)) {
      # s(h_rel) = curve of the median tree; the lnDBH / lnH terms = size effects.
      # CAUTION: the p-values are optimistic (points of one tree are autocorrelated).
      # Use the cross-validation below to decide, not these p-values.
      cat("Smooth terms of the", BEST_SIZE_MODEL, "model (edf, F, p-value; p optimistic):\n")
      print(round(summary(m_best)$s.table, 4))
    }
    
    # In-sample AIC (indicative only): same data, same tip anchors as the species curve
    # (skipped with random intercept / AR(1): bam and gam AIC are not comparable)
    if (!use_new) {
      aic <- c(M0 = AIC(species_mods[[sp]]),
               sapply(size_mods[[sp]], function(m) if (is.null(m)) NA_real_ else AIC(m)))
      cat("AIC (in-sample, indicative):", paste(names(aic), round(aic, 1), collapse = " | "), "\n")
    }
  }
  
  
  
  
  size_mods$Bouleau
  
  
  # --- 10.2 Tree-held-out cross-validation ---------------------------------------------------------------
  # Negative dRMSE_vs_M0_pc = better than the species curve. Read RMSE_base too
  # (h_rel < 0.2): the size effect often acts on the butt swell.
  if (RUN_SIZE_CV) {
    
    cv_all <- list()
    for (sp in sp_size) {
      cat("Cross-validating", sp, "... ")
      # the rho found on the full data (DBH + H model) is reused in every fold:
      # scanning rho in each fold would be very slow
      cv_args <- if (use_new) {
        r <- size_mods[[sp]]$DBH_H$rho
        list(random_tree = SIZE_RANDOM_TREE, rho = if (is.null(r) || is.na(r)) 0 else r)
      } else list()
      cv_all[[sp]] <- cv_size_effect(filter(diam_norm, Species == sp), sp, size_args = cv_args)
      cat("done\n")
    }
    
    cv_tab <- summarise_cv(bind_rows(cv_all))
    
    cat("\n===== TREE-HELD-OUT CROSS-VALIDATION =====\n")
    cat("(negative dRMSE_vs_M0_pc = better than the species curve M0)\n")
    print(cv_tab |> mutate(across(where(is.numeric), \(x) round(x, 4))), n = Inf)
    write.csv(cv_tab, "taper_size_effect_cv.csv", row.names = FALSE)
    
    # Plot: improvement over M0 (below 0 = better), diameters and volume
    p_cv <- cv_tab |>
      filter(model != "M0 global") |>
      tidyr::pivot_longer(c(dRMSE_vs_M0_pc, RMSE_base),
                          names_to = "criterion", values_to = "value") |>
      mutate(criterion = recode(criterion,
                                dRMSE_vs_M0_pc = "RMSE of d_rel: change vs M0 (%)",
                                RMSE_base      = "RMSE of d_rel at h_rel < 0.2")) |>
      ggplot(aes(model, value, fill = model)) +
      geom_col(show.legend = FALSE) +
      geom_hline(yintercept = 0) +
      facet_grid(criterion ~ Species, scales = "free_y") +
      labs(x = NULL, y = NULL, title = "Cross-validated gain of the size-dependent tapers") +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1))
    save_plot(p_cv, "taper_07_size_cv.png", width = 12, height = 7)
    print(p_cv)
  }
  
  # --- 10.3 Plots: what do the size effects look like? -----------------------------------------------------
  h_seq <- seq(0, 1, length.out = 200)
  
  # (a) M1: one curve per DBH class
  cls_curves <- bind_rows(lapply(sp_size, function(sp) {
    o <- class_mods[[sp]]
    bind_rows(lapply(seq_along(o$models), function(i) {
      m <- if (!is.null(o$models[[i]])) o$models[[i]] else o$fallback
      tibble(Species = sp, class = o$labels[i], h_rel = h_seq,
             d_rel = pmax(as.numeric(predict(m, newdata = data.frame(h_rel = h_seq))), 0))
    }))
  }))
  
  p_cls <- ggplot(cls_curves, aes(h_rel, d_rel, colour = class)) +
    geom_line(linewidth = 0.9) +
    facet_wrap(~ Species, ncol = 2) +
    scale_colour_viridis_d(option = "D", end = 0.9) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.3)) +
    labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
         colour = NULL, title = "M1 - taper by DBH class") +
    theme_bw(base_size = 10)
  save_plot(p_cls, "taper_08_dbh_classes.png", width = 12, height = 6)
  print(p_cls)
  
  # (b) M2: effect of DBH (at median H) and of H (at median DBH)
  # READ: curves of different colours that overlap = no size effect. Curves that
  # fan out = the shape changes with size (e.g. thicker trees keep a thicker upper stem).
  eff <- bind_rows(lapply(sp_size, function(sp) {
    m <- size_mods[[sp]][[BEST_SIZE_MODEL]]
    if (is.null(m)) return(NULL)
    tr <- unique(filter(diam_norm, Species == sp)[, c("TreeID", "DBH_cm", "Htot_m")])
    dbh_q <- quantile(tr$DBH_cm, c(0.125, 0.375, 0.625, 0.875), names = FALSE)
    h_q   <- quantile(tr$Htot_m, c(0.10, 0.50, 0.90), names = FALSE)
    d_med <- median(tr$DBH_cm); h_med <- median(tr$Htot_m)
    
    lab <- sprintf("%s\n(median DBH %.0f cm, H %.0f m)", sp, d_med, h_med)
    bind_rows(
      bind_rows(Map(function(d, pc) tibble(
        Species = lab, effect = "DBH effect (H at median)",
        level = sprintf("DBH %s pct: %.0f cm", pc, d), h_rel = h_seq,
        d_rel = pmax(predict_taper_size(m, h_seq, d, h_med), 0)),
        dbh_q, c("12.5th", "37.5th", "62.5th", "87.5th"))),
      bind_rows(Map(function(hh, pc) tibble(
        Species = lab, effect = "H effect (DBH at median)",
        level = sprintf("H %s pct: %.0f m", pc, hh), h_rel = h_seq,
        d_rel = pmax(predict_taper_size(m, h_seq, d_med, hh), 0)),
        h_q, c("10th", "50th", "90th")))
    )
  }))
  
  eff$level <- factor(eff$level, levels = unique(eff$level))
  
  p_eff <- ggplot(eff, aes(h_rel, d_rel, colour = level)) +
    geom_line(linewidth = 0.9) +
    facet_grid(Species ~ effect) +
    scale_colour_viridis_d(option = "C", end = 0.85) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1.3)) +
    labs(x = "Relative height (h / H_tot)", y = "Relative diameter (D / D_1.3)",
         colour = NULL,
         title = paste0("M2 (", BEST_SIZE_MODEL, ") - taper predicted by the size GAM")) +
    theme_bw(base_size = 10)
  save_plot(p_eff, "taper_09_size_gam_effects.png", width = 13,
            height = 4 * length(sp_size))
  print(p_eff)
  
  # --- 10.4 Volumes with the size model (in-sample comparison) -----------------------------------------------
  # Volume of every tree from M0 (species curve) and from the size model, compared
  # with the reference volumes. NOTE: these trees were used to fit the models, so
  # this is optimistic: the real test is the destructive sample (see below).
  
  vol_cmp <- vol_est |>
    filter(Species %in% sp_size) |>
    mutate(VolSizeTaper = mapply(
      function(dbh, ht, sp) {
        m <- size_mods[[sp]][[BEST_SIZE_MODEL]]
        if (is.null(m)) return(NA_real_)
        tryCatch(predict_sp_volume_size(dbh, ht, m), error = function(e) NA_real_)
      },
      DBH_vol, Htot_m, Species)) |>
    filter(!is.na(VolSizeTaper))
  
  for (ref in c("VolDagn", "VolIntgr")) {
    cmp <- bind_rows(
      vol_accuracy(vol_cmp, ref, by_species = TRUE) |> mutate(Model = "M0 species curve"),
      vol_accuracy(mutate(vol_cmp, VolSpTaper = VolSizeTaper), ref, by_species = TRUE) |>
        mutate(Model = paste0("M2 size GAM (", BEST_SIZE_MODEL, ")"))
    ) |> arrange(Species, Model)
    cat("\n--- Volume accuracy vs", ref, ": species curve vs size model (in-sample) ---\n")
    print(cmp |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)
  }
  # --- 10.5 Export -----------------------------------------------------------------------------------------------
  saveRDS(list(size = size_mods, classes = class_mods, best = BEST_SIZE_MODEL),
          "species_taper_size_models.rds")
  cat("\nSize-dependent models saved: species_taper_size_models.rds\n")
  
  # --- 10.6 How to test the size model on the destructive sample --------------------------------------------------
  # In 04 / 05, the species-curve volume is
  #     predict_sp_volume(DBH_cm, Htot_m, species_mods[[sp]])
  # With the size model, replace it by
  #     sm <- readRDS("species_taper_size_models.rds")
  #     predict_sp_volume_size(DBH_cm, Htot_m, sm$size[[sp]][[sm$best]])
  # and for diameters (03_ScriptValidationDiam.R), replace predict_sp_diam() by
  #     DBH_cm * predict_taper_size(sm$size[[sp]][[sm$best]], h_m / Htot_m, DBH_cm, Htot_m)
  # Compare the five descriptors of 05 for M0 and for the size model on the SAME
  # destructive trees: this is the decisive test.
  
  
  
  # --- 10.7 Assortment volumes built on the CHOSEN taper model ------------------------------------------------
  # Section 7 gives the volume classes with the species curve (M0). Here the same
  # classes (ASSORT_LIMITS) are computed with the model you choose, so that the
  # diameter limits are located on the size-dependent stem. Use
  # predict_sp_assortments_variant() wherever predict_sp_assortments() was used:
  #
  #   old:  predict_sp_assortments(DBH, H, Species, limits = ...)
  #   new:  predict_sp_assortments_variant(variant, DBH, H, Species, species_mods, SM,
  #                                        limits = ...)
  #
  # (the old function stays valid for M0 only: its tables are built per species).
  
  ASSORT_VARIANT <- "M2c"     # "M0" | "M1" | "M2a" | "M2b" | "M2c" | "best"
  # ("best" = BEST_SIZE_MODEL: DBH -> M2a, H -> M2b, DBH_H -> M2c)
  
  SM <- list(size = size_mods, classes = class_mods, best = BEST_SIZE_MODEL)   # as saved in the rds
  assort_id <- if (ASSORT_VARIANT == "best") {
    c(DBH = "M2a", H = "M2b", DBH_H = "M2c")[[BEST_SIZE_MODEL]]
  } else ASSORT_VARIANT
  
  ASSORT_LIMITS = c(10,7)
  
  #ASSORT_LIMITS = c(20,7)
  vol_assort_v <- predict_sp_assortments_variant(
    variant = assort_id,
    DBH_cm  = vol_est$DBH_vol,
    Htot_m  = vol_est$Htot_m,
    Species = vol_est$Species,
    M0      = species_mods,
    SM      = SM,
    limits  = ASSORT_LIMITS
  )
  vol_assort_v <- bind_cols(TreeID = vol_est$TreeID, vol_assort_v)
  
  write.csv(vol_assort_v, paste0("species_taper_assortments_", assort_id, ".csv"), row.names = FALSE)
  
  # Mean volume per class and species: species curve (M0) vs chosen model
  cat("\n===== ASSORTMENT VOLUMES: M0 vs", TAPER_VARIANTS[[assort_id]], "(mean m3 per tree) =====\n")
  print(
    bind_rows(mutate(vol_assort,   Model = "M0 global"),
              mutate(vol_assort_v, Model = TAPER_VARIANTS[[assort_id]])) |>
      filter(Species %in% sp_size) |>
      group_by(Species, Model) |>
      summarise(across(starts_with("Vol_"), \(x) round(mean(x, na.rm = TRUE), 3)),
                .groups = "drop"),
    n = Inf, width = Inf
  )
  


  
  
  
  # ==============================================================================
  # 11. COMPILED COMPARISON OF ALL TAPER MODELS (AIC AND OTHER DESCRIPTORS)
  # ==============================================================================
  # One table: every model of every species, with AIC, BIC, degrees of freedom,
  # in-sample fit and (if available) the cross-validation results of section 10.
  # Requires section 10 to have been run (size_mods, class_mods, sp_size).
  #
  # Models:  M0   species curve                      M1  DBH classes
  #          M0b  baseline with tree random intercept / AR(1), no covariate
  #               (only when SIZE_RANDOM_TREE / SIZE_RHO are used)
  #          M2a  DBH   M2b  height   M2c  DBH + height  (size GAMs)
  #
  # WHICH AICs CAN BE COMPARED? Only models that share the same data AND the same
  # error structure:
  #   group "plain"   M0, M1 (sum of the class models; NA if a class used the
  #                   fallback curve) and, when no random intercept / AR(1) is used,
  #                   M2a, M2b, M2c
  #   group "RE/AR1"  M0b, M2a, M2b, M2c fitted with a COMMON rho (the one found
  #                   for the DBH + height model), so that they are comparable
  # Never compare an AIC of the "plain" group with one of the "RE/AR1" group, nor
  # models fitted with different rho: AR(1) models are fitted on whitened data.
  # dAIC is computed within each group (0 = best of the group; > 2 = clearly worse);
  # dAIC_vs_ref is relative to the reference of the group (M0 or M0b): negative =
  # the model improves on the reference, i.e. the size covariates are worth keeping.
  # In-sample AIC always rewards flexibility: confirm with the cross-validation
  # columns (CV_*) and with the destructive sample (04_ModelValidationAgainstDestructive.R).
  
  if (length(sp_size) > 0) {
    
    lab_all <- c(TAPER_VARIANTS, M0b = "M0b baseline RE/AR1")
    
    nrow_or_na <- function(m) { n <- nrow(m$model); if (is.null(n)) NA_real_ else n }
    
    # Descriptors of one model on the observed points of its species (kept trees)
    describe_model <- function(id, m, sp, sp_data) {
      if (is.null(m)) return(NULL)
      h <- sp_data$h_rel
      
      if (id == "M1") {                       # DBH classes: set of separate models
        if (any(sapply(m$models, is.null))) {
          aic <- bic <- dfm <- nfit <- NA_real_   # a class used the fallback: no joint likelihood
        } else {
          aic  <- sum(sapply(m$models, AIC))
          bic  <- sum(sapply(m$models, BIC))
          dfm  <- sum(sapply(m$models, function(x) attr(logLik(x), "df")))
          nfit <- sum(sapply(m$models, nrow_or_na))
        }
        dev  <- NA_real_
        rho  <- NA_real_
        pred <- predict_taper_classes(m, h, sp_data$DBH_cm)
      } else {                                # gam / bam
        aic  <- AIC(m); bic <- BIC(m)
        dfm  <- attr(logLik(m), "df")
        nfit <- nrow_or_na(m)
        dev  <- summary(m)$dev.expl
        rho  <- if (is.null(m$rho)) 0 else m$rho
        pred <- if (id == "M0") as.numeric(predict(m, newdata = data.frame(h_rel = h)))
        else predict_taper_size(m, h, sp_data$DBH_cm, sp_data$Htot_m)
      }
      
      res <- sp_data$d_rel - pred             # in-sample, population-level prediction
      data.frame(Species = sp, Model_id = id, Model = unname(lab_all[id]),
                 df = dfm, n_fit = nfit, AIC = aic, BIC = bic, dev_expl = dev,
                 RMSE_drel = sqrt(mean(res^2)),
                 R2 = 1 - sum(res^2) / sum((sp_data$d_rel - mean(sp_data$d_rel))^2),
                 RMSE_base = sqrt(mean(res[h < 0.2]^2)),   # butt-swell zone
                 rho = rho, stringsAsFactors = FALSE)
    }
    
    aic_table <- bind_rows(lapply(sp_size, function(sp) {
      
      sp_data <- filter(diam_norm, Species == sp)
      
      # common structure for the size models and the baseline (same rho for all)
      rho_c <- if (use_new) {
        r <- size_mods[[sp]]$DBH_H$rho
        if (is.null(r) || is.na(r)) 0 else r
      } else 0
      sargs <- if (use_new) list(random_tree = SIZE_RANDOM_TREE, rho = rho_c) else list()
      fit_cmp <- function(use_dbh, use_h)
        do.call(fit_species_taper_size,
                c(list(sp_data = sp_data, sp_name = sp, use_dbh = use_dbh, use_h = use_h), sargs))
      
      mods <- list(M0  = species_mods[[sp]],
                   M1  = class_mods[[sp]],
                   M0b = if (use_new) fit_cmp(FALSE, FALSE) else NULL,
                   M2a = fit_cmp(TRUE,  FALSE),
                   M2b = fit_cmp(FALSE, TRUE),
                   M2c = fit_cmp(TRUE,  TRUE))
      
      bind_rows(lapply(names(mods), function(id)
        describe_model(id, mods[[id]], sp, sp_data)))
    }))
    
    # AIC group, reference model and delta-AIC within group
    aic_table <- aic_table |>
      mutate(AIC_group = ifelse(use_new & Model_id %in% c("M0b", "M2a", "M2b", "M2c"),
                                "RE/AR1", "plain"),
             ref_id    = ifelse(AIC_group == "plain", "M0", "M0b")) |>
      group_by(Species, AIC_group) |>
      mutate(dAIC        = AIC - min(AIC, na.rm = TRUE),
             dAIC_vs_ref = AIC - AIC[match(ref_id[1], Model_id)]) |>
      ungroup() |>
      dplyr::select(-ref_id)
    
    # Cross-validation results of section 10 (if they were computed)
    if (exists("cv_tab") && "model" %in% names(cv_tab)) {
      cv_join <- cv_tab |>
        transmute(Species, Model = model,
                  CV_RMSE_drel     = RMSE_drel,
                  CV_RMSE_base     = RMSE_base,
                  CV_VolRMSE_pc    = VolRMSE_pc,
                  CV_dRMSE_vs_M0_pc = dRMSE_vs_M0_pc)
      aic_table <- left_join(aic_table, cv_join, by = c("Species", "Model"))
    }
    
    aic_table <- aic_table |>
      mutate(Model_id = factor(Model_id, levels = c("M0", "M1", "M0b", "M2a", "M2b", "M2c"))) |>
      arrange(Species, AIC_group, Model_id) |>
      dplyr::select(Species, Model_id, Model, AIC_group, everything())
    
    cat("\n================ COMPARISON OF ALL TAPER MODELS ================\n")
    cat("AIC only comparable inside the same AIC_group; dAIC: 0 = best of the group;\n")
    cat("dAIC_vs_ref < 0 = better than the group reference (M0 or M0b); CV_* = cross-validation\n\n")
    print(aic_table |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf, width = Inf)
    
    write.csv(aic_table, "taper_models_comparison.csv", row.names = FALSE)
    cat("\nTable saved: taper_models_comparison.csv\n")
    
    # Plot: dAIC of each model within its group
    p_aic <- aic_table |>
      filter(!is.na(dAIC)) |>
      ggplot(aes(Model_id, dAIC, fill = AIC_group)) +
      geom_col() +
      facet_wrap(~ Species, scales = "free_y") +
      labs(x = NULL, y = "dAIC within group (0 = best)", fill = "AIC group",
           title = "In-sample AIC of the taper models (compare only within a group)") +
      theme_bw(base_size = 10)
    save_plot(p_aic, "taper_10_aic_comparison.png", width = 12, height = 5)
    print(p_aic)
    
  }   # end of if (length(sp_size) > 0)

################################################################################
# END OF 02_Processing.R
################################################################################
