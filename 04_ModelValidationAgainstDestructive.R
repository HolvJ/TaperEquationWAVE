################################################################################
# 04_ModelValidationAgainstDestructive.R
# VALIDATION OF THE SIZE-DEPENDENT TAPERS AGAINST DESTRUCTIVE MEASUREMENTS
#
# Purpose   : Do the tapers that depend on DBH and / or total height (section 10
#             of 02_Processing.R) predict the felled trees better than the
#             species curve? All variants are tested on the SAME felled trees:
#
#               M0   species curve
#               M1   DBH classes
#               M2a  size GAM, DBH only
#               M2b  size GAM, height only
#               M2c  size GAM, DBH + height
#
#   1. Load the models and the destructive sample
#   2. TOTAL VOLUME: five descriptors per species and variant + paired
#      comparison with M0
#   3. DIAMETERS: accuracy per species and variant, and along the stem
#   4. Export
#
# Requires  : 01_Functions.R
#             species_taper_models.rds        (02_Processing.R, section 9)
#             species_taper_size_models.rds   (02_Processing.R, section 10)
#             diam_validation_points.csv      (03_ScriptValidationDiam.R; used for
#                                              the diameter part, which is skipped
#                                              if the file is missing)
#
# Outputs   : size_validation_volume_summary.csv   five descriptors + paired comparison
#             size_validation_volume_trees.csv     predicted volume of each tree, each variant
#             size_validation_diam_summary.csv     diameter accuracy per species and variant
#             size_validation_diam_by_height.csv   error along the stem per variant
#             size_*.png                           plots
#
# IMPORTANT : the felled trees must NOT have been used to fit any of the models.
#             02_Processing.R removes them from the fit automatically.
################################################################################


# ==============================================================================
# 0. SETTINGS
# ==============================================================================

source("E:/Justin/EquationCubage/ScriptClean/01_Functions.R")

WD            <- "E:/Justin/EquationCubage"
DEST_FILE     <- "E:/Justin/Interreg/ArtTrois/VolumeEquationPlyn2DegBoul.csv"
MODELS        <- "species_taper_models.rds"
SIZE_MODELS   <- "species_taper_size_models.rds"
DIAM_POINTS   <- "diam_validation_points.csv"     # written by 03_ScriptValidationDiam.R
setwd(WD)

# Species labels in the destructive table -> label of the fitted species
SP_RENAME <- c("Chêne rouge d'Amérique" = "Chênes indigènes",
               "Epicea"                 = "Epicéa commun",
               "Douglas"                = "Sapin de Douglas")

# Variants to compare (see TAPER_VARIANTS in 01_Functions.R); M0 must stay first:
# every other variant is compared with it.
VARIANTS <- c("M0", "M1", "M2a", "M2b", "M2c")

N_BOOT       <- 2000   # bootstrap replicates (confidence intervals)
MIN_N_TESTS  <- 5      # a species needs at least this many felled trees for the
# confidence intervals and tests; below, point estimates only
MAKE_PLOTS   <- TRUE
SAVE_PLOTS   <- TRUE
set.seed(123)

save_plot <- function(p, file, width = 13, height = 8) {
  if (SAVE_PLOTS) ggsave(file, p, width = width, height = height, dpi = 150)
}
vlabel <- function(v) factor(TAPER_VARIANTS[v], levels = TAPER_VARIANTS[VARIANTS])


# ==============================================================================
# 1. MODELS AND DESTRUCTIVE SAMPLE
# ==============================================================================

species_mods <- readRDS(MODELS)
SM           <- readRDS(SIZE_MODELS)       # list: $size, $classes, $best
sp_size      <- names(SM$size)             # species for which size models exist
cat("Species with size models:", paste(sp_size, collapse = ", "), "\n")

DatAllDest <- read.csv2(DEST_FILE)

DatAllDest <- DatAllDest[!is.na(DatAllDest$Sp), ]
for (old in names(SP_RENAME)) DatAllDest$Sp[DatAllDest$Sp == old] <- SP_RENAME[[old]]

DatDest <- DatAllDest |> filter(Sp %in% sp_size)
cat("Destructive trees:", nrow(DatAllDest), "| with size models:", nrow(DatDest), "\n")


# ==============================================================================
# 2. TOTAL VOLUME
# ==============================================================================
# Predicted volume of each felled tree with each variant.
# DBH = inventory circumference / pi, height = HPC (as in 03_ScriptValidationDiam.R).
# NOTE: negative relative diameters are set to 0 for all variants (as in
# predict_sp_volume() of 01_Functions.R).


DatDest$CBH <- as.numeric(DatDest$CBH)
DatDest$HPC <- as.numeric(DatDest$HPC)

vol_long <- bind_rows(lapply(VARIANTS, function(v) {
  data.frame(
    TreeID  = DatDest$IdArb,
    Species = as.character(DatDest$Sp),
    Variant = v,
    obs     = as.numeric(DatDest$VolumeDestruct),
    pred    = mapply(function(cbh, h, sp)
      tryCatch(predict_volume_variant(v, sp, as.numeric(cbh) / pi, as.numeric(h),
                                      species_mods, SM),
               error = function(e) NA_real_),
      DatDest$CBH, DatDest$HPC, DatDest$Sp),
    stringsAsFactors = FALSE
  )
}))

# Keep, within each species, the variants that exist, and only the trees that
# have a valid prediction for ALL of them: the comparison is paired (same trees).
vol_long <- vol_long |> mutate(valid = is.finite(pred) & pred > 0 & is.finite(obs) & obs > 0)

var_ok <- vol_long |> group_by(Species, Variant) |>
  summarise(any_ok = any(valid), .groups = "drop") |> filter(any_ok)
vol_long <- inner_join(vol_long, var_ok[, c("Species", "Variant")], by = c("Species", "Variant"))

tree_ok <- vol_long |> group_by(Species, TreeID) |>
  summarise(all_ok = all(valid), .groups = "drop") |> filter(all_ok)
vol_long <- semi_join(vol_long, tree_ok, by = c("Species", "TreeID")) |>
  mutate(err = pred - obs, rel_err = 100 * err / obs)

cat("\nFelled trees used per species (same trees for all variants):\n")
print(table(distinct(vol_long, Species, TreeID)$Species))

# --- 2.1 Five descriptors per species and variant ---------------------------------------------
# HOW TO READ
#   Bias %  [CI]   mean error in % of the mean observed volume; + = over-prediction.
#                  CI containing 0 = no detectable bias.
#   RMSE %         typical error on one tree (%).
#   R2             precision only (read it with the bias).
#   Slope b [CI]   slope of observed on predicted; b = 1 = no size-dependent bias.
#   p (log-ratio)  p-value of the t-test on log(pred / obs), H0: no bias.
#
# PAIRED COMPARISON WITH M0 (same trees)
#   dRMSE % [CI]   RMSE_pct of the variant minus RMSE_pct of M0, with a paired
#                  bootstrap CI (trees resampled). NEGATIVE = better than M0.
#                  A CI that excludes 0 = a detectable difference.
#   % trees better share of felled trees whose absolute error is smaller than with M0.
#                  Around 50 % = no real difference; well above, consistently,
#                  = the variant helps.
# With a few felled trees per species the CIs are wide: a CI containing 0 means
# "cannot tell", not "no difference".

rmse_pct <- function(o, p) 100 * sqrt(mean((p - o)^2)) / mean(o)

vol_summary <- bind_rows(lapply(unique(vol_long$Species), function(sp) {
  
  g_sp <- filter(vol_long, Species == sp)
  p0   <- g_sp |> filter(Variant == "M0") |> arrange(TreeID)
  
  bind_rows(lapply(unique(g_sp$Variant), function(v) {
    
    g <- g_sp |> filter(Variant == v) |> arrange(TreeID)
    r <- validation_tests(g[, c("TreeID", "obs", "pred")],
                          n_boot = N_BOOT, min_n = MIN_N_TESTS,
                          verbose = FALSE, label = sp)
    s <- r$summary
    
    sl <- if (!is.null(r$fit)) {
      ci <- confint(r$fit, "pred", level = 0.95)
      c(unname(coef(r$fit)["pred"]), ci[1], ci[2])
    } else c(NA_real_, NA_real_, NA_real_)
    
    # paired comparison with M0 (same trees, same order)
    d_est <- d_low <- d_high <- NA_real_
    pct_better <- NA_real_
    if (v != "M0" && nrow(p0) == nrow(g)) {
      d_est      <- rmse_pct(g$obs, g$pred) - rmse_pct(p0$obs, p0$pred)
      pct_better <- 100 * mean(abs(g$pred - g$obs) < abs(p0$pred - p0$obs))
      if (nrow(g) >= MIN_N_TESTS) {
        b <- replicate(N_BOOT, {
          i <- sample(nrow(g), replace = TRUE)
          rmse_pct(g$obs[i], g$pred[i]) - rmse_pct(p0$obs[i], p0$pred[i])
        })
        d_low  <- unname(quantile(b, 0.025, na.rm = TRUE))
        d_high <- unname(quantile(b, 0.975, na.rm = TRUE))
      }
    }
    
    data.frame(Species = sp, Variant = v, n = s$n,
               Bias_pct = s$ME_pct, Bias_low = s$ME_pct_low, Bias_high = s$ME_pct_high,
               RMSE_pct = s$RMSE_pct, R2 = s$R2,
               Slope_b = sl[1], Slope_low = sl[2], Slope_high = sl[3],
               p_logratio = s$p_logratio,
               dRMSE_vs_M0 = d_est, dRMSE_low = d_low, dRMSE_high = d_high,
               pct_trees_better = pct_better,
               stringsAsFactors = FALSE)
  }))
}))

vol_summary$Variant <- factor(vol_summary$Variant, levels = VARIANTS)
vol_summary <- arrange(vol_summary, Species, Variant)

cat("\n================ TOTAL VOLUME vs DESTRUCTIVE MEASUREMENTS ================\n\n")
print(vol_summary |>
        transmute(
          Species, Variant = TAPER_VARIANTS[as.character(Variant)], n,
          `Bias % [95% CI]` = ifelse(is.na(Bias_low), sprintf("%+.1f", Bias_pct),
                                     sprintf("%+.1f [%+.1f, %+.1f]", Bias_pct, Bias_low, Bias_high)),
          `RMSE %` = round(RMSE_pct, 1),
          R2       = round(R2, 3),
          `Slope b [95% CI]` = ifelse(is.na(Slope_low), NA_character_,
                                      sprintf("%.3f [%.3f, %.3f]", Slope_b, Slope_low, Slope_high)),
          `p (log-ratio)` = signif(p_logratio, 3),
          `dRMSE vs M0 [95% CI]` = ifelse(is.na(dRMSE_vs_M0), NA_character_,
                                          ifelse(is.na(dRMSE_low), sprintf("%+.1f", dRMSE_vs_M0),
                                                 sprintf("%+.1f [%+.1f, %+.1f]",
                                                         dRMSE_vs_M0, dRMSE_low, dRMSE_high))),
          `% trees better than M0` = round(pct_trees_better)
        ),
      row.names = FALSE)
cat("\ndRMSE: negative = better than M0 | % trees better: ~50 = no difference\n")

# --- 2.2 Plots --------------------------------------------------------------------------------
if (MAKE_PLOTS) {
  
  vol_plot <- vol_long |> mutate(Variant = vlabel(Variant))
  
  # (a) Observed vs predicted, one panel per species and variant
  # READ: points on the dashed 1:1 line = perfect. Compare, between columns, how
  # tight the points are around the line for each variant.
  p_v11 <- ggplot(vol_plot, aes(pred, obs)) +
    geom_point(alpha = 0.7, colour = "#4575b4") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_grid(Species ~ Variant, scales = "free") +
    labs(x = "Predicted volume (m3)", y = "Destructive volume (m3)",
         title = "Volume: destructive vs predicted, by taper variant") +
    theme_bw(base_size = 9)
  save_plot(p_v11, "size_01_volume_obs_vs_pred.png", width = 15, height = 8)
  print(p_v11)
  
  # (b) Relative error vs tree volume, one line per variant
  # READ: a line far from 0 = bias; a line with a slope = size-dependent bias. A
  # size model is useful if its line is flatter / closer to 0 than M0's.
  p_verr <- ggplot(vol_plot, aes(obs, rel_err, colour = Variant)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(alpha = 0.5, size = 1.2) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) +
    scale_x_log10() +
    scale_colour_viridis_d(option = "D", end = 0.9) +
    facet_wrap(~ Species, scales = "free") +
    labs(x = "Destructive volume (m3, log scale)", y = "Relative error (%)", colour = NULL,
         title = "Volume: relative error vs tree volume, by taper variant") +
    theme_bw(base_size = 10)
  save_plot(p_verr, "size_02_volume_rel_error.png", width = 13, height = 6)
  print(p_verr)
  
  # (c) RMSE per variant with the change vs M0
  p_vr <- vol_summary |>
    mutate(Variant = vlabel(as.character(Variant))) |>
    ggplot(aes(Variant, RMSE_pct, fill = Variant)) +
    geom_col(show.legend = FALSE) +
    facet_wrap(~ Species) +
    scale_fill_viridis_d(option = "D", end = 0.9) +
    labs(x = NULL, y = "Relative RMSE (%)",
         title = "Volume: relative RMSE by taper variant (lower = better)") +
    theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  save_plot(p_vr, "size_03_volume_rmse.png", width = 12, height = 5)
  print(p_vr)
}


# ==============================================================================
# 3. DIAMETERS
# ==============================================================================
# Re-uses the observed diameters prepared by 03_ScriptValidationDiam.R
# (diam_validation_points.csv: TreeID, Species, DBH_cm, Htot_m, h, h_rel, D_obs,
# h_mid, ...), so the same points, DBH and height definitions as in 04 apply.
# The diameter at height h is  D = DBH * d_rel(h / Htot)  for each variant.

if (!file.exists(DIAM_POINTS)) {
  
  cat("\n", DIAM_POINTS, "not found: run 03_ScriptValidationDiam.R first. Diameter part skipped.\n")
  diam_summary <- diam_height <- NULL
  
} else {
  
  pts <- read.csv(DIAM_POINTS, stringsAsFactors = FALSE) |>
    filter(Species %in% sp_size)
  cat("\nDiameter points:", nrow(pts), "| trees:", n_distinct(pts$TreeID), "\n")
  
  # predicted diameter for each variant (species by species, vectorised)
  diam_long <- bind_rows(lapply(VARIANTS, function(v) {
    bind_rows(lapply(split(pts, pts$Species), function(g) {
      d_rel <- predict_taper_variant(v, g$Species[1], g$h_rel, g$DBH_cm, g$Htot_m,
                                     species_mods, SM)
      g$Variant <- v
      g$D_pred  <- g$DBH_cm * pmax(d_rel, 0)
      g
    }))
  }))
  
  # same rule as for volumes: variants that exist, points valid for all of them
  diam_long <- diam_long |> mutate(valid = is.finite(D_pred))
  dv_ok <- diam_long |> group_by(Species, Variant) |>
    summarise(any_ok = any(valid), .groups = "drop") |> filter(any_ok)
  diam_long <- inner_join(diam_long, dv_ok[, c("Species", "Variant")], by = c("Species", "Variant"))
  pt_ok <- diam_long |> group_by(Species, TreeID, h) |>
    summarise(all_ok = all(valid), .groups = "drop") |> filter(all_ok)
  diam_long <- semi_join(diam_long, pt_ok, by = c("Species", "TreeID", "h")) |>
    mutate(err = D_pred - D_obs, err_pctDBH = 100 * err / DBH_cm)
  
  # --- 3.1 Accuracy per species and variant -------------------------------------------------
  # HOW TO READ (error = predicted - observed diameter; + = over-prediction)
  #   Bias_cm, RMSE_cm, Bias_pct, RMSE_pct, R2   as in 03_ScriptValidationDiam.R
  #   dRMSE_cm       RMSE of the variant minus RMSE of M0 (cm). NEGATIVE = better.
  #   % trees better share of trees whose profile RMSE is smaller than with M0
  #                  (~50 % = no difference). Trees, not points, are the unit
  #                  because points of one tree are not independent.
  tree_rmse <- diam_long |>
    group_by(Species, Variant, TreeID) |>
    summarise(RMSE_tree = sqrt(mean(err^2)), .groups = "drop")
  
  diam_summary <- bind_rows(lapply(split(diam_long, list(diam_long$Species, diam_long$Variant), drop = TRUE),
                                   function(g) cbind(Species = g$Species[1], Variant = g$Variant[1],
                                                     diam_metrics(g))))
  
  vs_m0 <- tree_rmse |>
    left_join(filter(tree_rmse, Variant == "M0") |>
                dplyr::select(Species, TreeID, RMSE_M0 = RMSE_tree), by = c("Species", "TreeID")) |>
    group_by(Species, Variant) |>
    summarise(pct_trees_better = ifelse(Variant[1] == "M0", NA_real_,
                                        100 * mean(RMSE_tree < RMSE_M0, na.rm = TRUE)),
              .groups = "drop")
  
  m0_rmse <- diam_summary |> filter(Variant == "M0") |> dplyr::select(Species, RMSE_M0_cm = RMSE_cm)
  
  diam_summary <- diam_summary |>
    left_join(m0_rmse, by = "Species") |>
    left_join(vs_m0, by = c("Species", "Variant")) |>
    mutate(dRMSE_cm = ifelse(Variant == "M0", NA_real_, RMSE_cm - RMSE_M0_cm),
           Variant = factor(Variant, levels = VARIANTS)) |>
    dplyr::select(-RMSE_M0_cm) |>
    arrange(Species, Variant)
  
  cat("\n================ DIAMETERS vs DESTRUCTIVE PROFILES ================\n\n")
  print(diam_summary |>
          transmute(Species, Variant = TAPER_VARIANTS[as.character(Variant)], n, n_trees,
                    Bias_cm = round(Bias_cm, 2), RMSE_cm = round(RMSE_cm, 2),
                    Bias_pct = round(Bias_pct, 1), RMSE_pct = round(RMSE_pct, 1),
                    R2 = round(R2, 3),
                    dRMSE_cm = round(dRMSE_cm, 2),
                    `% trees better than M0` = round(pct_trees_better)),
        row.names = FALSE)
  
  # --- 3.2 Error along the stem, per variant ---------------------------------------------------
  diam_height <- diam_long |>
    group_by(Species, Variant, h_mid) |>
    summarise(n = n(),
              Bias_pctDBH = mean(err_pctDBH),
              RMSE_pctDBH = sqrt(mean(err_pctDBH^2)),
              .groups = "drop") |>
    mutate(Variant = factor(Variant, levels = VARIANTS))
  
  if (MAKE_PLOTS) {
    
    # READ: top row = mean error (should stay near 0); bottom row = RMSE (lower
    # = better). Error in % of the tree's DBH, along the relative height. A size
    # model earns its place if its line is below M0's over a part of the stem
    # (often the butt swell, h_rel < 0.2) without being worse elsewhere.
    p_dh <- diam_height |>
      mutate(Variant = vlabel(as.character(Variant))) |>
      tidyr::pivot_longer(c(Bias_pctDBH, RMSE_pctDBH), names_to = "metric", values_to = "value") |>
      mutate(metric = case_when(metric == "Bias_pctDBH" ~ "Mean error (% of DBH)",
                                metric == "RMSE_pctDBH" ~ "RMSE (% of DBH)")) |>
      ggplot(aes(h_mid, value, colour = Variant)) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
      geom_line(linewidth = 0.9) +
      facet_grid(metric ~ Species, scales = "free_y") +
      scale_colour_viridis_d(option = "D", end = 0.9) +
      labs(x = "Relative height (h / Htot)", y = NULL, colour = NULL,
           title = "Diameter error along the stem, by taper variant") +
      theme_bw(base_size = 10)
    save_plot(p_dh, "size_04_diam_error_along_stem.png", width = 13, height = 7)
    print(p_dh)
    
    # Per-tree RMSE by variant: does the size model help most trees?
    # READ: each line joins one tree across variants; lines going down from M0 =
    # the variant improves that tree.
    p_tr <- tree_rmse |>
      mutate(Variant = vlabel(Variant)) |>
      ggplot(aes(Variant, RMSE_tree, group = TreeID)) +
      geom_line(alpha = 0.35, colour = "grey40") +
      geom_point(aes(colour = Variant), size = 1.8, show.legend = FALSE) +
      scale_colour_viridis_d(option = "D", end = 0.9) +
      facet_wrap(~ Species, scales = "free_y") +
      labs(x = NULL, y = "Profile RMSE of the tree (cm)",
           title = "Diameter RMSE per felled tree, by taper variant") +
      theme_bw(base_size = 10) +
      theme(axis.text.x = element_text(angle = 35, hjust = 1))
    save_plot(p_tr, "size_05_diam_rmse_per_tree.png", width = 12, height = 6)
    print(p_tr)
  }
}


# ==============================================================================
# 5. EXPORT
# ==============================================================================
write.csv(vol_summary, "size_validation_volume_summary.csv", row.names = FALSE)
write.csv(vol_long |> dplyr::select(Species, TreeID, Variant, obs, pred, rel_err),
          "size_validation_volume_trees.csv", row.names = FALSE)
if (!is.null(diam_summary)) {
  write.csv(diam_summary, "size_validation_diam_summary.csv",   row.names = FALSE)
  write.csv(diam_height,  "size_validation_diam_by_height.csv", row.names = FALSE)
}

cat("\n===== DONE =====\n")
cat("Tables : size_validation_volume_summary.csv, size_validation_volume_trees.csv,\n")
cat("         size_validation_diam_summary.csv, size_validation_diam_by_height.csv\n")
cat("Plots  : size_01 ... size_05 (.png) if SAVE_PLOTS = TRUE\n")

# ------------------------------------------------------------------------------
# HOW TO DECIDE
#   Keep a size-dependent taper over the species curve M0 only if, on the felled
#   trees, it (1) lowers the volume RMSE with a dRMSE CI that excludes 0 or at
#   least a consistent gain across species, (2) does not worsen the bias or the
#   slope b, (3) lowers the diameter RMSE, ideally over the whole stem, and
#   (4) agrees with the cross-validation of 02_Processing.R (section 10). With few
#   felled trees per species, a "no difference" result is often the honest answer:
#   prefer the simpler M0 in that case.
# ------------------------------------------------------------------------------



# ==============================================================================
# 6. MODEL CHECKS PER SPECIES (optional)
# ==============================================================================

RUN_MODEL_CHECKS <- FALSE

if (RUN_MODEL_CHECKS) {
  for (sp in sp_size) {
    m_dh <- SM$size[[sp]]$DBH_H
    if (is.null(m_dh)) next
    op <- par(mfrow = c(2, 2))
    gam.check(m_dh)
    mtext(sp, outer = TRUE, side = 3, line = -1.5, cex = 1.5, font = 2)
    par(op)
    print(AIC(species_mods[[sp]], SM$size[[sp]]$DBH, SM$size[[sp]]$H, m_dh))
  }
}


# ==============================================================================
# 7. VOLUME: TAPER VARIANTS vs DAGNELIE (optional plot)
# ==============================================================================

if (MAKE_PLOTS) {
    VolPredDagn <- vol_long |>
    mutate(Variant = vlabel(Variant)) |>
    left_join(DatDest, by = c("TreeID" = "IdArb"))
  for(i in sp_size){

  
  VolPredSub <- VolPredDagn[VolPredDagn$Sp == i,]
  p_v11 <- ggplot(VolPredSub, aes(pred, obs)) +
    geom_point(alpha = 0.7, colour = "#4575b4") +
    geom_point(aes(as.numeric(VolDagn), obs), alpha = 0.7, colour = "red") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    facet_grid(Species ~ Variant, scales = "free") +
    labs(x = "Predicted volume (m3)  [blue = taper variant, red = Dagnelie]",
         y = "Destructive volume (m3)",
         title = paste(i,"Volume: destructive vs predicted, by taper variant")) +
    theme_bw(base_size = 9)
  print(p_v11)
  
  }
  
}

################################################################################
# END OF 04_ModelValidationAgainstDestructive.R
################################################################################
