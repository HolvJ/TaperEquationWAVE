################################################################################
# 03_ScriptValidationDiam.R
# ACCURACY OF THE SPECIES-TAPER DIAMETER PREDICTIONS vs DESTRUCTIVE PROFILES
#
# Purpose   : Check how well the species taper predicts the stem diameter at a
#             given height, by comparing it with the diameters measured on the
#             felled trees ("<TreeID>DestDiam.csv").
#
#   PART A (this version)
#   1. Load models and destructive sample, build observed vs predicted diameters
#   2. Accuracy of the diameters: overall per species, by relative height, by tree
#   3. Plots
#        3.1 observed profile vs predicted profile, tree by tree
#        3.2 observed vs predicted diameter (1:1)
#        3.3 prediction error along the stem (where does the taper go wrong?)
#        3.4 tree-level bias (is a whole tree shifted up or down?)
#   4. Export
#
#   PART B (section 5): accuracy of the partial volumes (diameter limits
#   DIAM_LIMITS, see settings) against the destructive measurements.
#
# Requires  : 01_Functions.R   (predict_sp_diam, predict_sp_assortments, diam_metrics)
#             species_taper_models.rds   (written by 02_Processing.R)
#
# Inputs    : destructive-sample table (IdArb, Sp, CBH, HPC, ...)
#             <TreeID>DestDiam.csv : one file per felled tree, columns
#                 Step  height above ground (m)
#                 Diam  measured diameter (cm)
#
# Outputs   : diam_validation_by_species.csv     overall accuracy per species
#             diam_validation_by_height.csv      accuracy by relative-height class
#             diam_validation_by_tree.csv        accuracy per tree
#             diam_validation_points.csv         every observed / predicted point
#             lots_validation_trees.csv          observed / predicted lots, per tree (part B)
#             lots_validation_summary.csv        accuracy of the lots per species (part B)
#             diam_*.png                         plots
#
# IMPORTANT : these trees must NOT have been used to fit the tapers.
#             02_Processing.R removes them from the fit automatically.
################################################################################


# ==============================================================================
# 0. SETTINGS
# ==============================================================================

source("E:/Justin/EquationCubage/ScriptClean/01_Functions.R")

WD             <- "E:/Justin/EquationCubage"
DEST_FILE      <- "E:/Justin/Interreg/ArtTrois/VolumeEquationPlyn2DegBoul.csv"
DEST_DIAM_DIR  <- "E:/Justin/Interreg/ArtTrois/CSVDiam/"   # <TreeID>DestDiam.csv files
MODELS         <- "species_taper_models.rds"
setwd(WD)

# Species labels in the destructive table -> label of the fitted species
SP_RENAME <- c("Chêne rouge d'Amérique" = "Chênes indigènes",
               "Epicea"                 = "Epicéa commun",
               "Douglas"                = "Sapin de Douglas")

# Total height used for the prediction (h_rel = h / Htot):
#   "HPC"      height from the point cloud (as in the volume validation of script 05, recommended:
#              the same inputs as in the volume validation)
#   "max_step" highest measurement of the destructive profile
H_SOURCE <- "HPC"

SIZE_MODELS  <- "species_taper_size_models.rds"  # written by 02_Processing.R (section 10), in WD
LOTS_VARIANT <- "M2c"    # "M0" | "M1" | "M2a" | "M2b" | "M2c"
LOTS_VARIANTS <- c("M0", "M1", "M2c")
#LOTS_VARIANTS <- c("M0","M2a", "M2b")
# Observations kept for the accuracy statistics
D_MIN_CM  <- 0       # ignore measured diameters thinner than this (cm); the very
# thin tip is hard to measure and dominates relative errors
H_REL_MAX <- 1       # ignore measurements above this relative height (h > Htot)

# Relative-height classes for the "error along the stem" analysis
REL_H_BREAKS <- seq(0, 1, by = 0.1)

# Partial volumes (PART B): diameter limits in cm, read from the base upwards,
# c(20, 7) -> >20 | 20-7 | <7
DIAM_LIMITS <- c(20, 7)  
DIAM_LIMITS <- c(10, 7)   

# Profile plots (one page = N_PER_PAGE trees)
N_PER_PAGE     <- 12
PRINT_PROFILES <- TRUE    # print the first page of each species on screen
SAVE_PLOTS     <- TRUE
save_plot <- function(p, file, width = 14, height = 9) {
  if (SAVE_PLOTS) ggsave(file, p, width = width, height = height, dpi = 150)
}
safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", iconv(x, to = "ASCII//TRANSLIT"))


# ==============================================================================
# 1. DATA: OBSERVED vs PREDICTED DIAMETERS
# ==============================================================================

species_mods <- readRDS(MODELS)
sp_to_fit    <- names(species_mods)

DatAllDest <- read.csv2(DEST_FILE)
DatAllDest <- DatAllDest[!is.na(DatAllDest$Sp), ]
for (old in names(SP_RENAME)) DatAllDest$Sp[DatAllDest$Sp == old] <- SP_RENAME[[old]]

# Keep the species that have a taper model
DatDestSpFit <- DatAllDest |> filter(Sp %in% sp_to_fit)
cat("Destructive trees:", nrow(DatAllDest), "| with a taper model:", nrow(DatDestSpFit), "\n")
cat("Species without a taper model (ignored):",
    paste(setdiff(unique(DatAllDest$Sp), sp_to_fit), collapse = ", "), "\n\n")

# For each felled tree: read its measured profile and predict the diameters at
# the same heights with the species taper
#   DBH = inventory circumference / pi (as in the volume validation of script 05)
missing_files <- character(0)

diam_list <- lapply(seq_len(nrow(DatDestSpFit)), function(i) {
  
  id <- as.character(DatDestSpFit$IdArb[i])
  sp <- DatDestSpFit$Sp[i]
  f  <- file.path(DEST_DIAM_DIR, paste0(id, "DestDiam.csv"))
  
  if (!file.exists(f)) { missing_files <<- c(missing_files, id); return(NULL) }
  
  tryCatch({
    df        <- read.csv2(f, stringsAsFactors = FALSE)
    names(df) <- tolower(trimws(names(df)))
    h <- as.numeric(df$step)
    D <- as.numeric(df$diam)
    ok <- is.finite(h) & is.finite(D) & h >= 0 & D >= 0
    h <- h[ok]; D <- D[ok]
    if (!length(h)) return(NULL)
    
    DBH  <- as.numeric(DatDestSpFit$CBH[i]) / pi
    Htot <- if (H_SOURCE == "HPC") as.numeric(DatDestSpFit$HPC[i]) else max(h)
    if (!is.finite(DBH) || !is.finite(Htot) || DBH <= 0 || Htot <= 0) return(NULL)
    
    pr <- predict_sp_diam(h_m = h, DBH_cm = DBH, Htot_m = Htot, sp_mod = species_mods[[sp]])
    
    data.frame(TreeID = id, Species = sp, DBH_cm = DBH, Htot_m = Htot,
               h = h, h_rel = h / Htot, D_obs = D, D_pred = pr$D_cm,
               stringsAsFactors = FALSE)
  }, error = function(e) {
    message("  Error for tree ", id, ": ", conditionMessage(e)); NULL
  })
})

if (length(missing_files))
  cat("No DestDiam file for", length(missing_files), "trees:",
      paste(head(missing_files, 10), collapse = ", "),
      if (length(missing_files) > 10) "..." else "", "\n")

diam_acc <- bind_rows(diam_list) |>
  filter(D_obs >= D_MIN_CM, h_rel <= H_REL_MAX) |>
  arrange(Species, TreeID, h) |>
  mutate(err        = D_pred - D_obs,                  # cm (+ = over-prediction)
         err_pctDBH = 100 * err / DBH_cm)              # error in % of the tree's DBH

# Relative-height class of each point (class label + midpoint, for the plots)
idx <- findInterval(diam_acc$h_rel, REL_H_BREAKS, all.inside = TRUE)
diam_acc$h_mid   <- (REL_H_BREAKS[idx] + REL_H_BREAKS[idx + 1]) / 2
diam_acc$h_class <- factor(sprintf("%.1f-%.1f", REL_H_BREAKS[idx], REL_H_BREAKS[idx + 1]),
                           levels = sprintf("%.1f-%.1f", head(REL_H_BREAKS, -1), REL_H_BREAKS[-1]))

cat("Points used:", nrow(diam_acc), "| trees:", n_distinct(diam_acc$TreeID), "\n")
print(table(diam_acc$Species[!duplicated(diam_acc$TreeID)]))


# ==============================================================================
# 2. ACCURACY OF THE DIAMETERS
# ==============================================================================
# HOW TO READ (error = predicted - observed diameter; + = over-prediction)
#
#   Bias_cm, Bias_pct   Mean error (cm) and in % of the mean observed diameter.
#   RMSE_cm, RMSE_pct   Typical error on one diameter (cm and %); large errors weigh
#                       more. A RMSE much larger than |Bias| means scatter from tree
#                       to tree rather than a systematic shift.
#   R2                  Squared correlation obs vs pred (precision only; read it
#                       together with the bias).
#   Bias_pctDBH         (by height class and by tree) mean error in % of the tree's
#                       DBH. Relative to DBH rather than to the local diameter so
#                       that the thin upper stem does not blow up the percentages.

# --- 2.1 Per species ---------------------------------------------------------------
by_species <- bind_rows(lapply(split(diam_acc, diam_acc$Species), function(g)
  cbind(Species = g$Species[1], diam_metrics(g))))

cat("\n================ DIAMETER ACCURACY BY SPECIES ================\n")
print(transform(by_species,
                Bias_cm = round(Bias_cm, 2), RMSE_cm = round(RMSE_cm, 2),
                Bias_pct = round(Bias_pct, 1), RMSE_pct = round(RMSE_pct, 1),
                R2 = round(R2, 3)),
      row.names = FALSE)

# --- 2.2 Per relative-height class (where along the stem?) ----------------------------
by_height <- diam_acc |>
  group_by(Species, h_class, h_mid) |>
  summarise(n           = n(),
            n_trees     = n_distinct(TreeID),
            Bias_cm     = mean(err),
            RMSE_cm     = sqrt(mean(err^2)),
            Bias_pctDBH = mean(err_pctDBH),
            RMSE_pctDBH = sqrt(mean(err_pctDBH^2)),
            SD_pctDBH   = sd(err_pctDBH),
            .groups = "drop")

cat("\n================ DIAMETER ERROR BY RELATIVE HEIGHT (h / Htot) ================\n")
print(by_height |>
        transmute(Species, h_class, n, n_trees,
                  Bias_cm = round(Bias_cm, 2), RMSE_cm = round(RMSE_cm, 2),
                  Bias_pctDBH = round(Bias_pctDBH, 1), RMSE_pctDBH = round(RMSE_pctDBH, 1)),
      n = Inf)

# --- 2.3 Per tree ----------------------------------------------------------------------
by_tree <- diam_acc |>
  group_by(Species, TreeID, DBH_cm, Htot_m) |>
  summarise(n           = n(),
            Bias_cm     = mean(err),
            RMSE_cm     = sqrt(mean(err^2)),
            Bias_pctDBH = mean(err_pctDBH),
            .groups = "drop")

# Trees with the largest errors: often a measurement problem (DBH, height,
# destructive diameters) rather than a taper problem: check them one by one.
cat("\n================ 3 WORST TREES PER SPECIES (largest RMSE, cm) ================\n")
print(by_tree |>
        group_by(Species) |> slice_max(RMSE_cm, n = 3, with_ties = FALSE) |> ungroup() |>
        transmute(Species, TreeID, DBH_cm = round(DBH_cm, 1), Htot_m = round(Htot_m, 1),
                  Bias_cm = round(Bias_cm, 2), RMSE_cm = round(RMSE_cm, 2)),
      n = Inf)


# ==============================================================================
# 3. PLOTS
# ==============================================================================

# --- 3.1 Observed vs predicted profile, tree by tree ---------------------------------------
# One page per N_PER_PAGE trees and species; all pages are saved as
# diam_profiles_<species>_p<k>.png. Each panel title gives the tree and its RMSE.
# READ: black points = measured diameters, red line = species taper prediction.
# A red line parallel to the points but shifted = the tree's DBH differs from the
# species norm; a line that diverges higher up = a taper-shape problem.

diam_plot <- diam_acc |>
  left_join(dplyr::select(by_tree, TreeID, RMSE_cm), by = "TreeID") |>
  mutate(panel = sprintf("%s | RMSE %.1f cm", TreeID, RMSE_cm))

for (sp in unique(diam_plot$Species)) {
  
  ids   <- unique(diam_plot$TreeID[diam_plot$Species == sp])
  pages <- split(ids, ceiling(seq_along(ids) / N_PER_PAGE))
  
  for (k in seq_along(pages)) {
    p <- ggplot(filter(diam_plot, TreeID %in% pages[[k]]), aes(x = h)) +
      geom_point(aes(y = D_obs, colour = "Measured"), size = 1.1, alpha = 0.8) +
      geom_line(aes(y = D_pred, colour = "Predicted (species taper)"), linewidth = 0.8) +
      scale_colour_manual(values = c("Measured" = "grey20",
                                     "Predicted (species taper)" = "#d62728"), name = NULL) +
      facet_wrap(~ panel, scales = "free") +
      labs(x = "Height (m)", y = "Diameter (cm)",
           title = sprintf("%s - measured vs predicted diameter (page %d/%d)",
                           sp, k, length(pages))) +
      theme_bw(base_size = 9) + theme(legend.position = "bottom")
    
    save_plot(p, sprintf("diam_profiles_%s_p%d.png", safe_name(sp), k))
    if (PRINT_PROFILES && k == 1) print(p)
  }
}

# --- 3.2 Observed vs predicted diameter -------------------------------------------------------
# READ: points on the dashed 1:1 line = perfect. Colour = relative height: if only
# the low heights (dark) leave the line the problem is the butt swell; if the high
# ones (light) leave it, the upper stem.
p_11 <- ggplot(diam_acc, aes(D_pred, D_obs, colour = h_rel)) +
  geom_point(alpha = 0.5, size = 1) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "black") +
  scale_colour_viridis_c(name = "h / Htot", option = "D", end = 0.9) +
  facet_wrap(~ Species, scales = "free") +
  labs(x = "Predicted diameter (cm)", y = "Measured diameter (cm)",
       title = "Measured vs predicted diameters (all points)") +
  theme_bw(base_size = 10)
save_plot(p_11, "diam_01_obs_vs_pred.png", width = 12, height = 6)
print(p_11)

# --- 3.3 Prediction error along the stem ---------------------------------------------------------
# READ: grey points = individual errors, red line = mean error per height class,
# band = +-1 SD. Error in % of the tree's DBH (+ = over-prediction). A red line
# away from 0 at some height = the species taper is systematically too thick
# (above 0) or too thin (below 0) there; a wide band = large tree-to-tree variation.
p_err <- ggplot(diam_acc, aes(h_rel, err_pctDBH)) +
  geom_point(alpha = 0.12, size = 0.7, colour = "grey40") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_ribbon(data = by_height,
              aes(h_mid, ymin = Bias_pctDBH - SD_pctDBH, ymax = Bias_pctDBH + SD_pctDBH),
              inherit.aes = FALSE, fill = "#d62728", alpha = 0.2) +
  geom_line(data = by_height, aes(h_mid, Bias_pctDBH),
            inherit.aes = FALSE, colour = "#d62728", linewidth = 1) +
  facet_wrap(~ Species) +
  coord_cartesian(ylim = c(-60, 60)) +
  labs(x = "Relative height (h / Htot)", y = "Error (% of DBH)",
       title = "Diameter prediction error along the stem (red = mean +- 1 SD per class)") +
  theme_bw(base_size = 10)
save_plot(p_err, "diam_02_error_along_stem.png", width = 12, height = 6)
print(p_err)

# --- 3.4 Tree-level bias ---------------------------------------------------------------------------
# READ: each point = one tree (mean error over its whole profile, % of DBH). Boxes
# centred on 0 = no systematic bias. Isolated far points = trees whose profile is
# shifted as a whole (often a wrong DBH or height): check them.
p_tree <- ggplot(by_tree, aes(Species, Bias_pctDBH)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.15, alpha = 0.6, colour = "#4575b4", size = 1.5) +
  labs(x = NULL, y = "Mean error per tree (% of DBH)",
       title = "Tree-level bias of the predicted diameters") +
  theme_bw(base_size = 10)
save_plot(p_tree, "diam_03_tree_bias.png", width = 8, height = 6)
print(p_tree)


# ==============================================================================
# 4. EXPORT
# ==============================================================================

write.csv(by_species, "diam_validation_by_species.csv", row.names = FALSE)
write.csv(by_height,  "diam_validation_by_height.csv",  row.names = FALSE)
write.csv(by_tree,    "diam_validation_by_tree.csv",    row.names = FALSE)
write.csv(diam_acc,   "diam_validation_points.csv",     row.names = FALSE)

cat("\n===== DONE (part A: diameters) =====\n")
cat("Tables : diam_validation_by_species.csv, _by_height.csv, _by_tree.csv, _points.csv\n")
cat("Plots  : diam_profiles_<species>_p<k>.png, diam_01_obs_vs_pred.png,\n")
cat("         diam_02_error_along_stem.png, diam_03_tree_bias.png\n")


# ==============================================================================
# 5. PART B: VOLUME LOTS (DIAMETER CLASSES) vs DESTRUCTIVE PROFILES
# ==============================================================================
# Observed lots : volume of the measured profile, split at the heights where the
#                 profile crosses the limits (Smalian, over bark). Each segment is
#                 assigned to a class by its mean diameter.
# Predicted lots: predict_sp_assortments() (species curve M0, first crossing of the
#                 monotone envelope of the curve).
# The two rules differ on wiggly stems, which is part of the difference observed.
# Classes: > limit1 | limit1-limit2 | < limit2 (limits = DIAM_LIMITS, 2 values).

#' Observed volume by diameter class from a destructive profile
#' @param data  data.frame with Step (height, m) and Diam (diameter, cm)
#' @return      list(DiameterTable, Volumes) ; Volumes has Volume_Before (> t1),
#'              Volume_Between (t1-t2), Volume_After (< t2) and Total_Volume (m3)
CalculateVolumeThresholds <- function(data, threshold1 = 20, threshold2 = 7) {
  
  data <- data.frame(Step = as.numeric(data$Step), Diam = as.numeric(data$Diam))
  data <- data[is.finite(data$Step) & is.finite(data$Diam), ]
  data <- data[order(data$Step), ]
  
  # points where the profile crosses a limit (linear interpolation of the height)
  InterpolateThreshold <- function(data, threshold) {
    n  <- nrow(data)
    d1 <- data$Diam[-n]; d2 <- data$Diam[-1]
    i  <- which((d1 > threshold & d2 < threshold) | (d1 < threshold & d2 > threshold))
    if (!length(i)) return(NULL)
    data.frame(Step = data$Step[i] + (threshold - d1[i]) * (data$Step[i + 1] - data$Step[i]) /
                 (d2[i] - d1[i]),
               Diam = threshold)
  }
  
  data <- rbind(data, InterpolateThreshold(data, threshold1), InterpolateThreshold(data, threshold2))
  data <- data[order(data$Step), ]
  rownames(data) <- NULL
  n <- nrow(data)
  
  # volume of each segment (m3): pi/4 * mean(d1^2, d2^2) * dh, with d in m
  d1 <- data$Diam[-n] / 100; d2 <- data$Diam[-1] / 100
  Volume   <- pi / 8 * (d1^2 + d2^2) * (data$Step[-1] - data$Step[-n])
  MeanDiam <- (data$Diam[-n] + data$Diam[-1]) / 2
  
  list(DiameterTable = data,
       Volumes = data.frame(Volume_Before  = sum(Volume[MeanDiam > threshold1]),
                            Volume_Between = sum(Volume[MeanDiam <= threshold1 & MeanDiam > threshold2]),
                            Volume_After   = sum(Volume[MeanDiam <= threshold2]),
                            Total_Volume   = sum(Volume)))
}

stopifnot(length(DIAM_LIMITS) == 2)
DiamLim       <- sort(DIAM_LIMITS, decreasing = TRUE)
#taper_tables  <- build_taper_tables(species_mods)    # needed by predict_sp_assortments()
SM <- readRDS(SIZE_MODELS)    # list: $size, $classes, $best
lots_list <- lapply(seq_len(nrow(DatDestSpFit)), function(i) {
  
  id <- as.character(DatDestSpFit$IdArb[i])
  sp <- DatDestSpFit$Sp[i]
  f  <- file.path(DEST_DIAM_DIR, paste0(id, "DestDiam.csv"))
  if (!file.exists(f)) return(NULL)
  
  tryCatch({
    DBH <- as.numeric(DatDestSpFit$CBH[i]) / pi
    HPC <- as.numeric(DatDestSpFit$HPC[i])
    if (!is.finite(DBH) || !is.finite(HPC) || DBH <= 0 || HPC <= 0) return(NULL)
    
    # predicted lots (species taper)
   # pred <- predict_sp_assortments(DBH_cm = DBH, Htot_m = HPC, Species = sp,
    #                               limits = DiamLim, tables = taper_tables)
    pred <- predict_sp_assortments_variant(variant = LOTS_VARIANT,
                                           DBH_cm  = DBH, Htot_m = HPC, Species = sp,
                                           M0 = species_mods, SM = SM,
                                           limits = DiamLim)
    # observed lots (destructive profile)
    prof <- read.csv2(f, stringsAsFactors = FALSE)
    names(prof) <- tolower(trimws(names(prof)))
  #  obs  <- CalculateVolumeThresholds(data.frame(Step = prof$step, Diam = prof$diam),
  #                                    DiamLim[1], DiamLim[2])$Volumes
  #  
  #  data.frame(TreeID = id, Species = sp, DBH_cm = DBH, Htot_m = HPC,
  #             Class = c("over_limit1", "between", "under_limit2", "total"),
  #             obs   = c(obs$Volume_Before, obs$Volume_Between, obs$Volume_After, obs$Total_Volume),
  #             pred  = c(pred[[4]], pred[[5]], pred[[6]], pred$Vol_total),
  #             stringsAsFactors = FALSE)
    obs <- CalculateVolumeThresholds(data.frame(Step = prof$step, Diam = prof$diam),
                                     DiamLim[1], DiamLim[2])$Volumes
    
    bind_rows(lapply(LOTS_VARIANTS, function(v) {
      pred <- predict_sp_assortments_variant(v, DBH, HPC, sp, species_mods, SM, limits = DiamLim)
      data.frame(TreeID = id, Species = sp, Variant = v, DBH_cm = DBH, Htot_m = HPC,
                 Class = c("over_limit1", "between", "under_limit2", "total"),
                 obs   = c(obs$Volume_Before, obs$Volume_Between, obs$Volume_After, obs$Total_Volume),
                 pred  = c(pred[[4]], pred[[5]], pred[[6]], pred$Vol_total),
                 stringsAsFactors = FALSE)
    }))
    
    
    }, error = function(e) { message("  Lots: error for tree ", id, ": ", conditionMessage(e)); NULL })
})

lots <- bind_rows(lots_list) |>
  mutate(err = pred - obs)

# accuracy per species and class (classes with ~0 observed volume are skipped)
lots_summary <- lots |>
  filter(is.finite(obs), is.finite(pred), obs > 0) |>
  group_by(Species, Variant, Class) |>
  summarise(n          = n(),
            mean_obs   = mean(obs),
            Bias_m3    = mean(err),
            Bias_pct   = 100 * mean(err) / mean(obs),
            RMSE_m3    = sqrt(mean(err^2)),
            RMSE_pct   = 100 * sqrt(mean(err^2)) / mean(obs),
            R2         = if (n() > 2) cor(obs, pred)^2 else NA_real_,
            .groups = "drop")

                 # in lots_summary

cat("\n================ VOLUME LOTS vs DESTRUCTIVE PROFILES ================\n")
cat("Classes: over_limit1 (>", DiamLim[1], "cm) | between (", DiamLim[1], "-", DiamLim[2],
    "cm) | under_limit2 (<", DiamLim[2], "cm) | total.  error = predicted - observed\n\n")
print(lots_summary |> mutate(across(where(is.numeric), \(x) round(x, 3))), n = Inf)

p_lots <- ggplot(filter(lots, Class != "total"),aes(pred, obs, colour = Variant)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ Class, scales = "free") +
  labs(x = "Predicted volume (m3)", y = "Observed volume, destructive profile (m3)",
       title = "Volume lots: predicted (species taper) vs observed") +
  theme_bw(base_size = 10) #+ facet_grid(Species ~ Class, scales = "free")   # in p_lots
save_plot(p_lots, "lots_01_obs_vs_pred.png", width = 12, height = 5)
print(p_lots)

p_lots <- ggplot(filter(lots[lots$Variant=="M0",], Class != "total"),aes(pred, obs, colour = Species)) +
  geom_point(alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~ Class, scales = "free") +
  labs(x = "Predicted volume (m3)", y = "Observed volume, destructive profile (m3)",
       title = "Volume lots: predicted (species taper) vs observed") +
  theme_bw(base_size = 10) #+ facet_grid(Species ~ Class, scales = "free")   # in p_lots
#save_plot(p_lots, "lots_01_obs_vs_pred.png", width = 12, height = 5)
print(p_lots)


for (sp in unique(lots$Species)) {
  
  p_sp <- ggplot(filter(lots, Species == sp, Class != "total"),
                 aes(pred, obs, colour = Variant)) +
    geom_point(alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_wrap(~ Class, scales = "free") +
    labs(x = "Predicted volume (m3)", y = "Observed volume, destructive profile (m3)",
         title = paste("Volume lots: predicted vs observed -", sp)) +
    theme_bw(base_size = 10)
  
  save_plot(p_sp, sprintf("lots_02_obs_vs_pred_%s.png", safe_name(sp)), width = 12, height = 5)
  print(p_sp)
}

write.csv(lots,         "lots_validation_trees.csv",   row.names = FALSE)
write.csv(lots_summary, "lots_validation_summary.csv", row.names = FALSE)

cat("\n===== DONE (part B: lots) =====\n")
cat("Tables : lots_validation_trees.csv, lots_validation_summary.csv\n")





# ==============================================================================
# 6. BIAS ALONG THE CHOICE OF DIAMETER LIMITS (scan of 10-cm windows)
# ==============================================================================
# Windows (upper / lower) = (hi, hi - SCAN_WIDTH), hi going from the largest DBH
# down to SCAN_MIN_LOWER + SCAN_WIDTH, so that the lowest window ends at 5 cm:
#   e.g. 60/50, 59/49, ..., 16/6, 15/5.
# For each window and each class (over upper limit | between | under lower limit):
#   Bias_m3  = mean(pred - obs)                      (m3 per tree)
#   Bias_pct = 100 * mean(pred - obs) / mean(obs)    (pooled relative bias)
# Predicted lots use the taper variant LOTS_VARIANT; observed lots come from the
# destructive profiles (same rules as in section 5).

SCAN_WIDTH      <- 10   # cm between the two limits
SCAN_MIN_LOWER  <- 5    # smallest lower limit (final cut, cm)
MIN_TREES_SCAN  <- 5    # a window/class is shown only if >= this many trees have obs > 0

max_dbh <- floor(max(as.numeric(DatDestSpFit$CBH) / pi, na.rm = TRUE))
hi_seq  <- seq(max_dbh, SCAN_MIN_LOWER + SCAN_WIDTH, by = -1)

scan_list <- lapply(seq_len(nrow(DatDestSpFit)), function(i) {
  
  id <- as.character(DatDestSpFit$IdArb[i])
  sp <- DatDestSpFit$Sp[i]
  f  <- file.path(DEST_DIAM_DIR, paste0(id, "DestDiam.csv"))
  if (!file.exists(f)) return(NULL)
  
  tryCatch({
    DBH <- as.numeric(DatDestSpFit$CBH[i]) / pi
    HPC <- as.numeric(DatDestSpFit$HPC[i])
    if (!is.finite(DBH) || !is.finite(HPC) || DBH <= 0 || HPC <= 0) return(NULL)
    
    # taper table of the tree: built ONCE, then every window is read from it
    tb <- build_tree_taper_table(LOTS_VARIANT, sp, DBH, HPC, species_mods, SM)
    if (is.null(tb)) return(NULL)
    
    prof <- read.csv2(f, stringsAsFactors = FALSE)
    names(prof) <- tolower(trimws(names(prof)))
    prof <- data.frame(Step = as.numeric(prof$step), Diam = as.numeric(prof$diam))
    
    bind_rows(lapply(hi_seq, function(hi) {
      lo <- hi - SCAN_WIDTH
      o  <- CalculateVolumeThresholds(prof, hi, lo)$Volumes
      p  <- section_volumes_tree(tb, DBH, HPC, c(hi, lo))   # over hi | hi-lo | under lo
      data.frame(TreeID = id, Species = sp, Upper = hi, Lower = lo,
                 Class = c("over", "between", "under"),
                 obs   = c(o$Volume_Before, o$Volume_Between, o$Volume_After),
                 pred  = p,
                 stringsAsFactors = FALSE)
    }))
  }, error = function(e) { message("  Scan: error for tree ", id, ": ", conditionMessage(e)); NULL })
})

scan_df <- bind_rows(scan_list) |>
  mutate(Class = factor(Class, levels = c("over", "between", "under"),
                        labels = c("Over upper limit", "Between limits", "Under lower limit")))

scan_sum <- scan_df |>
  filter(is.finite(obs), is.finite(pred)) |>
  group_by(Species, Upper, Lower, Class) |>
  summarise(n          = n(),
            n_obs_pos  = sum(obs > 0),
            mean_obs   = mean(obs),
            Bias_m3    = mean(pred - obs),
            Bias_pct   = 100 * mean(pred - obs) / mean(obs),
            .groups = "drop") |>
  filter(n_obs_pos >= MIN_TREES_SCAN, mean_obs > 0)

write.csv(scan_sum, "lots_scan_bias.csv", row.names = FALSE)

# --- Relative bias (%) -------------------------------------------------------------
# READ: x = upper limit of the window (lower limit = x - SCAN_WIDTH). One curve per
# class; above 0 = over-prediction. Curves are noisy where few trees have wood in the class.
p_scan_pct <- ggplot(scan_sum, aes(Upper, Bias_pct, colour = Class)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1) +
  facet_wrap(~ Species, scales = "free_x") +
  labs(x = paste0("Upper diameter limit (cm); lower limit = upper - ", SCAN_WIDTH),
       y = "Relative bias (% of mean observed volume)", colour = NULL,
       title = paste0("Volume lots: relative bias along the diameter limits (", LOTS_VARIANT, ")")) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
save_plot(p_scan_pct, "lots_03_scan_bias_pct.png", width = 12, height = 6)
print(p_scan_pct)

# --- Bias in m3 -----------------------------------------------------------------------
p_scan_m3 <- ggplot(scan_sum, aes(Upper, Bias_m3, colour = Class)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1) +
  facet_wrap(~ Species, scales = "free") +
  labs(x = paste0("Upper diameter limit (cm); lower limit = upper - ", SCAN_WIDTH),
       y = "Bias (m3 per tree)", colour = NULL,
       title = paste0("Volume lots: bias in m3 along the diameter limits (", LOTS_VARIANT, ")")) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
save_plot(p_scan_m3, "lots_04_scan_bias_m3.png", width = 12, height = 6)
print(p_scan_m3)











################################################################################
# END OF 03_ScriptValidationDiam.R
################################################################################
