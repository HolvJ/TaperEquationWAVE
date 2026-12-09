################################################################################
# 01_Functions.R
# SPECIES-LEVEL STEM TAPER FROM MLS POINT-CLOUD DATA - FUNCTION LIBRARY
#
# Purpose   : Single place where every function used by the taper workflow is
#             defined. This script only DEFINES things (no data is read, no
#             model is fitted), so it can be sourced safely at the top of the
#             other scripts:
#
#                 source("01_Functions.R")
#
# Workflow  : 01_Functions.R   (this file)  functions + default parameters
#             02_Processing.R  data cleaning, taper fitting, volume functions
#             03_ScriptValidationDiam.R / 04_ModelValidationAgainstDestructive.R
#                              comparison with destructive measurements
#
# Contents  :
#   0. Packages
#   1. Default parameters (cleaning, trimming, GAM) - can be overridden
#   2. Reading the point-cloud diameter profiles
#   3. Cleaning one diameter profile (loess + iterative outlier removal)
#   4. Species taper model (GAM) and its robust, tree-trimmed version
#   5. Cross-validation of the taper GAM (knots / smoothing choice)
#   6. Taper-based predictions
#        6.1 diameter at a given height
#        6.2 total stem volume                       (volume function 1)
#        6.3 stem volume between two diameters       (volume function 2)
#   7. Validation metrics (used against the destructive sample)
#   8. Size-dependent tapers (DBH classes, varying-coefficient GAMs), variant
#      interface, assortments for any variant, diameter accuracy metrics
#
# TAPER MODEL IN ONE LINE
#   d_rel = f(h_rel)        fitted with a GAM (cubic regression spline), where
#   d_rel = D(h) / DBH      relative diameter (about 1 at breast height)
#   h_rel = h / H_tot       relative height (0 = ground, 1 = tip)
#   One curve per species. The absolute diameter of any tree is recovered with
#   D(h) = DBH * d_rel(h / H_tot).
#
# NOTE ON UNITS
#   Diameters in cm, heights in m, volumes in m3 unless stated otherwise.
#
# NOTE ON WHAT WAS REMOVED FROM THE ORIGINAL SCRIPT
#   - All pooled (all-species) models and plots.
#   - The older nonlinear-least-squares tapers (polynomial-exponential and
#     (1 - h_rel^a)^b), which were superseded by the GAM.
#   - Older duplicate definitions of fit_species_taper() and integrate_sp_vol();
#     predict_sp_volume() (section 6.2) does the same job as integrate_sp_vol().
#   - The commented-out size-effect experiments (DBH classes, varying-
#     coefficient GAM). Ask if you want them kept in a separate "experimental"
#     script.
################################################################################


# ==============================================================================
# 0. PACKAGES
# ==============================================================================

required_pkgs <- c(
  "tidyverse",   # dplyr, tidyr, ggplot2, purrr, tibble ...
  "mgcv"         # gam() for the species taper
)

new_pkgs <- required_pkgs[!required_pkgs %in% installed.packages()[, "Package"]]
if (length(new_pkgs)) install.packages(new_pkgs)
invisible(lapply(required_pkgs, library, character.only = TRUE))


# ==============================================================================
# 1. DEFAULT PARAMETERS
# ==============================================================================
# These objects are used as DEFAULT ARGUMENTS of the functions below. They are
# looked up when a function is called, so you can change any of them in your
# processing script after sourcing this file, e.g.:
#
#     source("01_Functions.R")
#     CLEAN$k_up <- 3          # change one value
#     GAM_GAMMA  <- 1.2        # or replace a whole parameter
#
# or pass a modified copy directly to the function (clean_profile(df, p = ...)).

# --- 1.1 Profile cleaning (clean_profile) ------------------------------------
CLEAN <- list(
  min_pts_m     = 1.5,  
  min_pts     = 8,    # profiles with fewer valid points are dropped ===> minimum point, 1/metre 
  k_up        = 3, #2.5     # upward outliers (overestimates):  resid >  k_up   * SD
  k_down      = 3,  # 2  # downward outliers (underestimates): resid < -k_down * SD
  sd_floor    = 0.15,   # minimum SD on the log scale 
  #   tolerance on very smooth profiles
  n_iter      = 4,      # maximum number of outlier-removal iterations
  monotone    = FALSE,  # TRUE = force non-increasing diameter with height
  max_removed = 0.40    # (used in the processing script) trees losing more than
  #   40 % of their points are dropped
)

# --- 1.2 Tree trimming (fit_species_taper_robust) ----------------------------
TRIM <- list(
  h_min    = 0.15,  # ignore the root-flare zone when judging a tree
  k_low    = 2.5,   # flag trees with z < -k_low   (profile too LOW)
  k_high   = 3,     # flag trees with z >  k_high  (profile too HIGH)
  sd_floor = 0.02,  # minimum between-tree SD (d_rel units)
  max_iter = 3,     # number of refit passes
  max_frac = 0.30   # never remove more than 30 % of a species' trees
)

# --- 1.3 GAM taper (fit_species_taper) ---------------------------------------
# Knot positions on h_rel: dense near the base (root flare), sparse higher up.
KNOTS_H <- c(0, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.15, 0.20,
             0.30, 0.40, 0.50, 0.60)

# Smoothing inflation factor. > 1 = smoother fit. Residuals of one tree are
# autocorrelated and plain REML then tends to over-fit (wiggles); 1.2-1.5 is a
# standard guard. Use 1 for the unpenalised default.
GAM_GAMMA <- 1.4

# Weight of the tip pseudo-observation (h_rel = 1, d_rel = 0) added per tree.
W_ANCHOR  <- 5

# mgcv family. gaussian() = mean regression. Alternative: scat() (scaled-t),
# which down-weights points far from the curve.
GAM_FAMILY <- gaussian()


# --- 1.4 Size-dependent taper (section 8) ---------------------------------------
N_CLASSES       <- 4     # number of DBH classes (model M1)
DBH_BREAKS      <- NULL  # NULL = classes of equal tree count (quartiles of DBH,
# computed per species). Or fixed inner cut-points in cm,
# e.g. c(25, 35, 45) -> <25, 25-35, 35-45, >45.
MIN_TREES_CLASS <- 15    # a class with fewer trees falls back to the species curve


# ==============================================================================
# 2. READING THE POINT-CLOUD DIAMETER PROFILES
# ==============================================================================
# Each tree has one file "<TreeID>PCDiam.csv" (written with write.csv2) with at
# least two columns: Step (height above ground, m) and Diam (diameter, cm).
# write.csv2 also adds an unnamed row-index column, which is ignored.

#' Derive the TreeID from the path of a profile file
#' @param path  path of a "<TreeID>PCDiam.csv" file
#' @return      TreeID as character
extract_id <- function(path) sub("PCDiam\\.csv$", "", basename(path))

#' Read one diameter-profile file (returns NULL if unreadable)
#'
#' @param path  path of a "<TreeID>PCDiam.csv" file
#' @return      data.frame with columns TreeID, h (m), D (cm); rows with missing
#'              or negative values are removed. NULL on any error or if the
#'              Step / Diam columns are missing.
safe_read_diam <- function(path) {
  tryCatch({
    df        <- read.csv2(path, stringsAsFactors = FALSE)
    names(df) <- tolower(trimws(names(df)))    # normalise header
    
    if (!all(c("step", "diam") %in% names(df))) {
      message("  Skip - missing Step/Diam: ", basename(path))
      return(NULL)
    }
    
    transmute(df,
              TreeID = extract_id(path),
              h      = as.numeric(step),   # measurement height above ground (m)
              D      = as.numeric(diam)    # stem diameter at that height (cm)
    ) |>
      filter(!is.na(h), !is.na(D), h >= 0, D >= 0)
    
  }, error = function(e) {
    message("  Error reading ", basename(path), ": ", conditionMessage(e))
    NULL
  })
}


# ==============================================================================
# 3. CLEANING ONE DIAMETER PROFILE
# ==============================================================================

#' Flag outliers in one tree's profile and smooth it
#'
#' Fits a robust loess of log(D) on h, flags points whose residual is too far
#' from the curve (asymmetric thresholds, scale = MAD), refits, and repeats until
#' no point changes status (max p$n_iter iterations). A final loess on the kept
#' points gives D_smooth.
#'
#' Use on a list of trees:
#'     bind_rows(lapply(split(diam_norm, diam_norm$TreeID), clean_profile))
#'
#' @param df  data.frame for ONE tree with columns h and D (extra columns are kept)
#' @param p   cleaning parameters, see the CLEAN list (section 1.1)
#' @return    df ordered by h, with two new columns:
#'              keep      logical, TRUE = point retained
#'              D_smooth  smoothed diameter (NA where keep is FALSE)
#'            If the tree has too few valid points, keep is FALSE everywhere.
clean_profile <- function(df, p = CLEAN) {
  
  df      <- df[order(df$h), ]
  df$keep <- is.finite(df$h) & is.finite(df$D) & df$D > 0
  df$D_smooth <- NA_real_
  
  if (sum(df$keep) < p$min_pts) { df$keep <- FALSE; return(df) }
  
  # Robust loess on log(D); window ~ 10 points or 35 % of the data
  smooth_fit <- function(sub) {
    span <- min(0.9, max(0.35, 10 / nrow(sub)))
    tryCatch(
      loess(log(D) ~ h, data = sub, span = span, degree = 2,
            family  = "symmetric",
            control = loess.control(surface = "direct")),
      error = function(e) NULL
    )
  }
  
  # --- iterative outlier flagging --------------------------------------------
  for (it in seq_len(p$n_iter)) {
    sub <- df[df$keep, ]
    if (nrow(sub) < p$min_pts) { df$keep <- FALSE; return(df) }
    
    fit <- smooth_fit(sub)
    if (is.null(fit)) { df$keep <- FALSE; return(df) }
    
    pred <- suppressWarnings(predict(fit, newdata = data.frame(h = df$h)))
    res  <- log(pmax(df$D, 1e-6)) - pred
    
    # robust residual scale (MAD), never below sd_floor
    s <- max(1.4826 * mad(res[df$keep], na.rm = TRUE), p$sd_floor)
    
    new_keep <- df$D > 0 & is.finite(df$D) &
      (is.na(res) | (res <= p$k_up * s & res >= -p$k_down * s))
    
    if (identical(as.vector(new_keep), as.vector(df$keep))) break   # converged
    df$keep <- new_keep
  }
  
  # --- final smoothing on the kept points ------------------------------------
  sub <- df[df$keep, ]
  if (nrow(sub) < p$min_pts) { df$keep <- FALSE; return(df) }
  fit <- smooth_fit(sub)
  if (is.null(fit)) { df$keep <- FALSE; return(df) }
  
  D_s <- exp(as.numeric(fitted(fit)))
  
  # --- optional monotone (non-increasing) constraint --------------------------
  if (p$monotone) {
    iso <- isoreg(sub$h, -D_s)      # non-decreasing fit of -D <=> non-increasing D
    D_s <- -iso$yf
  }
  
  df$D_smooth[df$keep] <- D_s
  df
}



clean_profile_Point_m <- function(df, p = CLEAN) {
  
  df      <- df[order(df$h), ]
  df$keep <- is.finite(df$h) & is.finite(df$D) & df$D > 0
  df$D_smooth <- NA_real_
  
  if ((sum(df$keep)/as.numeric(df$Htot_m[1])) < p$min_pts_m) { df$keep <- FALSE; return(df) }
  
  # Robust loess on log(D); window ~ 10 points or 35 % of the data
  smooth_fit <- function(sub) {
    span <- min(0.9, max(0.35, 10 / nrow(sub)))
    tryCatch(
      loess(log(D) ~ h, data = sub, span = span, degree = 2,
            family  = "symmetric",
            control = loess.control(surface = "direct")),
      error = function(e) NULL
    )
  }
  
  # --- iterative outlier flagging --------------------------------------------
  for (it in seq_len(p$n_iter)) {
    sub <- df[df$keep, ]
    if (nrow(sub)/as.numeric(df$Htot_m[1]) < p$min_pts_m) { df$keep <- FALSE; return(df) }
    
    fit <- smooth_fit(sub)
    if (is.null(fit)) { df$keep <- FALSE; return(df) }
    
    pred <- suppressWarnings(predict(fit, newdata = data.frame(h = df$h)))
    res  <- log(pmax(df$D, 1e-6)) - pred
    
    # robust residual scale (MAD), never below sd_floor
    s <- max(1.4826 * mad(res[df$keep], na.rm = TRUE), p$sd_floor)
    
    new_keep <- df$D > 0 & is.finite(df$D) &
      (is.na(res) | (res <= p$k_up * s & res >= -p$k_down * s))
    
    if (identical(as.vector(new_keep), as.vector(df$keep))) break   # converged
    df$keep <- new_keep
  }
  
  # --- final smoothing on the kept points ------------------------------------
  sub <- df[df$keep, ]
  if (nrow(sub)/as.numeric(df$Htot_m[1]) < p$min_pts_m) { df$keep <- FALSE; return(df) }
  fit <- smooth_fit(sub)
  if (is.null(fit)) { df$keep <- FALSE; return(df) }
  
  D_s <- exp(as.numeric(fitted(fit)))
  
  # --- optional monotone (non-increasing) constraint --------------------------
  if (p$monotone) {
    iso <- isoreg(sub$h, -D_s)      # non-decreasing fit of -D <=> non-increasing D
    D_s <- -iso$yf
  }
  
  df$D_smooth[df$keep] <- D_s
  df
}


# ==============================================================================
# 4. SPECIES TAPER MODEL (GAM)
# ==============================================================================

#' Fit the species-level taper with a GAM
#'
#' Model: d_rel ~ s(h_rel), cubic regression spline with hand-placed knots.
#' To force the curve to close at the tip, each tree contributes one
#' pseudo-observation (h_rel = 1, d_rel = 0) with weight w_anchor.
#' Observations outside the knot range or with d_rel <= 0 are ignored.
#'
#' @param sp_data   data.frame with columns TreeID, h_rel, d_rel (one species)
#' @param sp_name   species label (used in messages only)
#' @param knots_h   knot positions on h_rel (k = number of knots)
#' @param gamma     smoothing inflation factor passed to mgcv::gam
#' @param w_anchor  weight of the tip pseudo-observation
#' @param family    mgcv family: gaussian() or the robust scat()
#' @return          a gam object, or NULL if too few observations / fit failed.
#'                  Predict with predict(mod, newdata = data.frame(h_rel = ...)).
fit_species_taper <- function(sp_data, sp_name,
                              knots_h  = KNOTS_H,
                              gamma    = GAM_GAMMA,
                              w_anchor = W_ANCHOR,
                              family   = GAM_FAMILY) {
  
  sp_data <- sp_data[is.finite(sp_data$h_rel) & is.finite(sp_data$d_rel) &
                       sp_data$d_rel > 0 &
                       sp_data$h_rel >= min(knots_h) & sp_data$h_rel <= max(knots_h), ]
  
  if (nrow(sp_data) < 3 * length(knots_h)) {
    message("  [", sp_name, "] Too few obs (", nrow(sp_data), "). Skipping.")
    return(NULL)
  }
  
  # observations (weight 1) + one tip pseudo-observation per tree (weight w_anchor)
  dat <- rbind(
    data.frame(TreeID = sp_data$TreeID, h_rel = sp_data$h_rel,
               d_rel = sp_data$d_rel,   w = 1),
    data.frame(TreeID = unique(sp_data$TreeID), h_rel = 1,
               d_rel = 0,               w = w_anchor)
  )
  
  tryCatch(
    gam(d_rel ~ s(h_rel, bs = "cr", k = length(knots_h)),
        data    = dat,
        weights = w,
        knots   = list(h_rel = knots_h),
        method  = "REML",
        gamma   = gamma,
        family  = family),
    error = function(e) {
      message("  [", sp_name, "] GAM failed: ", conditionMessage(e)); NULL
    }
  )
}


# --- 4.1 Robust version: remove trees whose whole profile is off-curve ---------

#' Mean residual of each tree around a fitted species curve
#'
#' Points below h_min (root flare) are ignored.
#'
#' @param sp_data  data.frame with TreeID, h_rel, d_rel
#' @param mod      gam object from fit_species_taper()
#' @param h_min    minimum relative height used (default TRIM$h_min)
#' @return         tibble: TreeID, n_obs, mean_res
tree_resid_table <- function(sp_data, mod, h_min = TRIM$h_min) {
  d       <- sp_data[sp_data$h_rel >= h_min, ]
  d$res   <- d$d_rel - as.numeric(predict(mod, newdata = data.frame(h_rel = d$h_rel)))
  d |>
    group_by(TreeID) |>
    summarise(n_obs = n(), mean_res = mean(res), .groups = "drop")
}

#' Species taper GAM with iterative removal of off-band trees
#'
#' Loop: fit -> compute each tree's mean residual -> robust z-score (median/MAD)
#' -> remove trees with z < -k_low or z > k_high (most extreme first, never more
#' than max_frac of the species' trees in total) -> refit. Stops when no tree is
#' flagged or after max_iter passes.
#' Typical cause of removed trees: wrong DBH used as normaliser (the whole
#' profile is shifted up or down in relative units).
#'
#' @param sp_data  data.frame with TreeID, h_rel, d_rel (one species)
#' @param sp_name  species label
#' @param trim     trimming parameters, see the TRIM list (section 1.2)
#' @param ...      passed to fit_species_taper() (knots_h, gamma, ...)
#' @return         the final gam object with three extra elements:
#'                   $removed_trees  tibble of removed trees (TreeID, z, pass ...)
#'                   $tree_resid0    first-pass tree table (for a z histogram)
#'                   $kept_trees     TreeIDs used in the final fit
#'                 or NULL if the fit failed.
fit_species_taper_robust <- function(sp_data, sp_name, trim = TRIM, ...) {
  
  cur       <- sp_data
  n_trees0  <- n_distinct(sp_data$TreeID)
  removed   <- tibble()
  first_tab <- NULL
  it        <- 0
  
  repeat {
    mod <- fit_species_taper(cur, sp_name, ...)
    if (is.null(mod)) return(NULL)
    if (it >= trim$max_iter) break
    
    tr    <- tree_resid_table(cur, mod, trim$h_min)
    s     <- max(1.4826 * mad(tr$mean_res), trim$sd_floor)
    tr$z  <- (tr$mean_res - median(tr$mean_res)) / s
    if (is.null(first_tab)) first_tab <- tr
    
    flag  <- tr[tr$z < -trim$k_low | tr$z > trim$k_high, ]
    room  <- floor(trim$max_frac * n_trees0) - nrow(removed)
    if (nrow(flag) == 0 || room <= 0) break
    
    flag    <- flag[order(-abs(flag$z)), ][seq_len(min(nrow(flag), room)), ]
    removed <- bind_rows(removed, mutate(flag, pass = it + 1))
    cur     <- cur[!cur$TreeID %in% flag$TreeID, ]
    it      <- it + 1
  }
  
  mod$removed_trees <- removed
  mod$tree_resid0   <- first_tab        # first-pass table, for the z histogram
  mod$kept_trees    <- unique(cur$TreeID)
  mod
}


# ==============================================================================
# 5. CROSS-VALIDATION OF THE TAPER GAM
# ==============================================================================
# A GAM always fits its own data better than a 4-parameter curve, so in-sample
# R2 cannot show whether the extra flexibility is real. Here whole TREES are
# held out (not random points, which would leak information between neighbouring
# points of the same tree).

#' Tree-grouped k-fold cross-validation of the species taper GAM
#'
#' Use it to compare knot layouts or smoothing values on one species.
#'
#' @param sp_data  data.frame with TreeID, h_rel, d_rel (one species)
#' @param knots_h  knot positions (default KNOTS_H)
#' @param gamma    smoothing inflation factor (default GAM_GAMMA)
#' @param k_folds  number of folds
#' @param seed     random seed for the fold assignment
#' @return         one-row data.frame: RMSE_cv and Bias_cv (pred - obs) in d_rel units
cv_taper_gam <- function(sp_data, knots_h = KNOTS_H, gamma = GAM_GAMMA,
                         k_folds = 5, seed = 1) {
  set.seed(seed)
  trees <- unique(sp_data$TreeID)
  fold  <- sample(rep_len(seq_len(k_folds), length(trees)))
  names(fold) <- trees
  sp_data$fold <- fold[as.character(sp_data$TreeID)]
  
  out <- lapply(seq_len(k_folds), function(f) {
    train <- sp_data[sp_data$fold != f, ]
    test  <- sp_data[sp_data$fold == f, ]
    m <- fit_species_taper(train, "cv", knots_h, gamma)
    if (is.null(m)) return(NULL)
    data.frame(obs  = test$d_rel,
               pred = as.numeric(predict(m, newdata = data.frame(h_rel = test$h_rel))))
  })
  out <- do.call(rbind, out)
  data.frame(RMSE_cv = sqrt(mean((out$obs - out$pred)^2)),
             Bias_cv = mean(out$pred - out$obs))
}


# ==============================================================================
# 6. TAPER-BASED PREDICTIONS
# ==============================================================================

# --- 6.1 Diameter at a given height ------------------------------------------

#' Predict stem diameter at one or more heights
#'
#' @param h_m     heights above ground (m), vector
#' @param DBH_cm  diameter at breast height of the tree (cm)
#' @param Htot_m  total height of the tree (m)
#' @param sp_mod  species taper gam object (element of species_mods)
#' @return        data.frame: h_m, h_rel, D_cm   (D_cm = DBH_cm * d_rel, >= 0)
predict_sp_diam <- function(h_m, DBH_cm, Htot_m, sp_mod) {
  h_rel <- pmin(h_m / Htot_m, 1)
  d_rel <- pmax(predict(sp_mod, newdata = data.frame(h_rel = h_rel)), 0)
  data.frame(
    h_m   = h_m,
    h_rel = h_rel,
    D_cm  = DBH_cm * d_rel
  )
}


# --- 6.2 VOLUME FUNCTION 1: total stem volume ---------------------------------

#' Total stem volume of one tree (ground to tip)
#'
#' Integrates the cross-sectional area of the tapered stem with the trapezoidal
#' rule:  V = integral of pi * (D(h) / 200)^2 dh,  D(h) = DBH * d_rel(h / H).
#'
#' @param DBH_cm   diameter at breast height (cm), single value
#' @param Htot_m   total height (m), single value
#' @param sp_mod   species taper gam object
#' @param n_steps  number of integration points
#' @return         stem volume (m3)
predict_sp_volume <- function(DBH_cm, Htot_m, sp_mod, n_steps = 1000) {
  
  # relative height positions
  h_rel <- seq(0, 1, length.out = n_steps)
  
  # relative diameters from the species curve
  pred <- predict(sp_mod, newdata = data.frame(h_rel = h_rel), type = "response")

  pred <- pmax(pred, 0)
  
  # absolute diameters (m) and cross-sectional areas (m2)
  D_m  <- (DBH_cm / 100) * pred
  Area <- pi / 4 * D_m^2
  
  # trapezoidal integration along the stem
  sum((Area[-1] + Area[-length(Area)]) / 2 * diff(h_rel * Htot_m))
}


# --- 6.3 VOLUME FUNCTION 2: volume between two diameters ----------------------
#
# IDEA
#   The species taper gives the diameter at any height. A diameter limit is
#   converted into a height (where the stem narrows to that diameter), then the
#   volume between the two heights is integrated:
#         V = pi/40000 * DBH^2 * H * integral of d_rel(x)^2 dx       (m3)
#   The integral depends only on the species curve, so it is computed once per
#   species (build_taper_tables) and each tree is then a simple lookup.
#
# THE SECTION IS DEFINED BY DIAMETERS, READ FROM THE BASE UPWARDS
#   d_start_cm = diameter at the lower end of the section (larger diameter)
#                NULL = start at the base of the stem (stump height h_stump)
#   d_end_cm   = diameter at the upper end of the section (smaller diameter)
#                NULL = go up to the tip
#
#   base -> 20 cm      d_start_cm = NULL, d_end_cm = 20
#   20 cm -> 7 cm      d_start_cm = 20,   d_end_cm = 7
#   7 cm -> tip        d_start_cm = 7,    d_end_cm = NULL
#   whole stem         d_start_cm = NULL, d_end_cm = NULL
#   The three first sections add up exactly to the whole stem.
#
# THINGS TO KNOW
#   * Diameters are those of the point-cloud taper, i.e. OVER BARK. If your
#     limits (20 cm, 7 cm) are meant under bark, convert them before calling.
#   * DBH_cm must be defined like the DBH used to fit the taper: the point-cloud
#     diameter at 1.30 m, not necessarily the inventory circumference / pi.
#   * A tree thinner than d_start_cm everywhere has no wood thicker than that
#     limit: its section "base -> d_start" is ~0, and the section
#     "d_start -> d_end" simply starts at the base. The column `note` flags the
#     case where not even the base flare reaches d_start.
#   * The FIRST crossing is used: the stem is taken to be "thinner than the
#     limit" from the first height where it drops below it, so small wiggles of
#     the GAM curve cannot create a second crossing.

#' Pre-compute the species curve tables
#'
#' For each species: the curve d_rel(x), its monotone (non-increasing) envelope,
#' and the cumulative integral of d_rel^2, on a fine grid of x = h / H.
#' Rebuild whenever species_mods changes.
#'
#' @param mods    named list of species taper gam objects (NULL entries allowed)
#' @param n_grid  number of grid points on [0, 1]
#' @return        named list (one element per species) with x, d, d_env, cum
build_taper_tables <- function(mods, n_grid = 2001) {
  x <- seq(0, 1, length.out = n_grid)
  lapply(mods, function(m) {
    if (is.null(m)) return(NULL)
    d    <- pmax(as.numeric(predict(m, newdata = data.frame(h_rel = x))), 0)
    a    <- d^2
    cum  <- c(0, cumsum(diff(x) * (head(a, -1) + tail(a, -1)) / 2))
    list(x = x, d = d, d_env = cummin(d), cum = cum)
  })
}

#' Relative height at which the stem narrows to a given diameter
#'
#' @param tb  one element of the taper tables (one species)
#' @param t   target diameter divided by DBH (vector): d_cm / DBH_cm
#' @return    x in [0, 1]. 0 if the stem is never as thick as the target,
#'            1 if it never gets as thin (only for t <= 0).
x_at_relative_diam <- function(tb, t) {
  n <- length(tb$x)
  # d_env is non-increasing, so -d_env is non-decreasing: findInterval gives the
  # index of the last grid point whose diameter is still >= t
  i   <- findInterval(-t, -tb$d_env)
  out <- rep(0, length(t))                      # i == 0: never that thick -> 0
  ok  <- i >= 1 & i < n
  j   <- i[ok]
  # linear interpolation between grid points j and j + 1
  out[ok] <- tb$x[j] + (tb$d_env[j] - t[ok]) /
    (tb$d_env[j] - tb$d_env[j + 1]) * (tb$x[j + 1] - tb$x[j])
  out[i >= n] <- 1
  out
}

#' Stem volume between two diameters
#'
#' @param DBH_cm      diameter at 1.30 m (cm); vector
#' @param Htot_m      total height (m); vector
#' @param Species     species name(s), must match names(tables); one value or a vector
#' @param d_start_cm  diameter at the start of the section (cm); NULL = base of stem
#' @param d_end_cm    diameter at the end of the section (cm);   NULL = tip
#' @param h_stump     minimum starting height (m), e.g. 0.3 for a stump; default 0
#' @param tables      output of build_taper_tables()  (default: object `taper_tables`
#'                    in the global environment - create it in the processing script)
#' @return data.frame: Species, DBH_cm, Htot_m, H_start_m, H_end_m, Length_m,
#'         Vol_m3, note
predict_sp_volume_diam <- function(DBH_cm, Htot_m, Species,
                                   d_start_cm = NULL,
                                   d_end_cm   = NULL,
                                   h_stump    = 0,
                                   tables     = taper_tables) {
  
  if (!is.null(d_start_cm) && !is.null(d_end_cm) && d_end_cm >= d_start_cm)
    stop("d_end_cm must be smaller than d_start_cm: the section is read from the ",
         "base upwards, so it starts at the larger diameter.")
  
  # recycle inputs to a common length
  n       <- max(length(DBH_cm), length(Htot_m), length(Species))
  DBH_cm  <- rep_len(DBH_cm, n)
  Htot_m  <- rep_len(Htot_m, n)
  Species <- rep_len(as.character(Species), n)
  
  vol  <- rep(NA_real_, n)
  x0v  <- rep(NA_real_, n)
  x1v  <- rep(NA_real_, n)
  note <- rep("", n)
  
  for (sp in unique(Species)) {
    
    tb <- tables[[sp]]
    if (is.null(tb)) {
      warning("No taper model for species '", sp, "' -> NA volume.", call. = FALSE)
      note[Species == sp] <- "no taper model"
      next
    }
    
    idx <- which(Species == sp & is.finite(DBH_cm) & is.finite(Htot_m) &
                   DBH_cm > 0 & Htot_m > 0)
    if (!length(idx)) next
    
    H <- Htot_m[idx]
    D <- DBH_cm[idx]
    
    # lower end of the section (relative height)
    x0 <- pmin(h_stump / H, 1)
    if (!is.null(d_start_cm)) {
      x_s <- x_at_relative_diam(tb, d_start_cm / D)
      note[idx[x_s == 0]] <- "stem never reaches d_start: section starts at the base"
      x0  <- pmax(x0, x_s)
    }
    
    # upper end of the section (relative height)
    x1 <- rep(1, length(idx))
    if (!is.null(d_end_cm)) x1 <- x_at_relative_diam(tb, d_end_cm / D)
    x1 <- pmax(x1, x0)                      # never a negative section
    
    # integral of d_rel^2 between x0 and x1, then back-scaled to m3
    I <- approx(tb$x, tb$cum, xout = x1)$y - approx(tb$x, tb$cum, xout = x0)$y
    
    vol[idx] <- pi / 40000 * D^2 * H * I
    x0v[idx] <- x0
    x1v[idx] <- x1
  }
  
  data.frame(Species   = Species,
             DBH_cm    = DBH_cm,
             Htot_m    = Htot_m,
             H_start_m = x0v * Htot_m,
             H_end_m   = x1v * Htot_m,
             Length_m  = (x1v - x0v) * Htot_m,
             Vol_m3    = vol,
             note      = note,
             stringsAsFactors = FALSE)
}

#' Volumes of all the classes of a cutting scheme in one call
#'
#' limits = c(20, 7) gives the columns:  Vol_over20 | Vol_20_7 | Vol_under7 | Vol_total
#' The classes add up to Vol_total.

#'
#' @param DBH_cm,Htot_m,Species  as in predict_sp_volume_diam()
#' @param limits   diameter limits (cm); sorted in decreasing order internally
#' @param h_stump  minimum starting height (m)
#' @param tables   output of build_taper_tables()
#' @return data.frame: Species, DBH_cm, Htot_m, one Vol_* column per class, Vol_total
predict_sp_assortments <- function(DBH_cm, Htot_m, Species,
                                   limits   = c(20, 7),  
                                   h_stump  = 0,
                                   tables   = taper_tables) {
  
  limits <- sort(limits, decreasing = TRUE)
  starts <- c(NA, limits)                    # NA = base of the stem
  ends   <- c(limits, NA)                    # NA = tip
  
  # column names of the classes
  labs <- vapply(seq_along(starts), function(i) {
    if (i == 1)                      sprintf("Vol_over%g",  ends[i])
    else if (i == length(starts))    sprintf("Vol_under%g", starts[i])
    else                             sprintf("Vol_%g_%g",   starts[i], ends[i])
  }, character(1))
  
  res <- NULL
  for (i in seq_along(starts)) {
    r <- predict_sp_volume_diam(DBH_cm, Htot_m, Species,
                                d_start_cm = if (is.na(starts[i])) NULL else starts[i],
                                d_end_cm   = if (is.na(ends[i]))   NULL else ends[i],
                                h_stump = h_stump, tables = tables)
    if (is.null(res)) res <- r[, c("Species", "DBH_cm", "Htot_m")]
    res[[labs[i]]] <- r$Vol_m3
  }
  res$Vol_total <- predict_sp_volume_diam(DBH_cm, Htot_m, Species,
                                          h_stump = h_stump, tables = tables)$Vol_m3
  res
}


# ==============================================================================
# 7. VALIDATION METRICS (comparison with the destructive sample)
# ==============================================================================
# All metrics are computed on error = predicted - observed. How to read them is
# explained in 04_ModelValidationAgainstDestructive.R, next to the results.

#' Lin's concordance correlation coefficient
#'
#' Precision AND accuracy in one number (= R2 when there is no bias, lower
#' otherwise). 1 = perfect agreement.
#'
#' @param x,y  numeric vectors of equal length (e.g. observed and predicted)
ccc <- function(x, y) {
  vx <- mean((x - mean(x))^2); vy <- mean((y - mean(y))^2)
  2 * mean((x - mean(x)) * (y - mean(y))) / (vx + vy + (mean(x) - mean(y))^2)
}

#' Accuracy metrics of predicted vs observed volumes
#'
#' @param obs,pred  observed and predicted volumes (m3), strictly positive
#' @return named numeric vector:
#'   n, mean_obs                    sample size, mean observed volume
#'   ME, ME_pct                     mean error (bias), absolute and % of mean obs
#'   MAE                            mean absolute error
#'   RMSE, RMSE_pct                 root mean square error, absolute and %
#'   GMR                            geometric mean ratio pred/obs (1 = unbiased)
#'   R2                             squared correlation (precision only)
#'   EF                             model efficiency (Nash-Sutcliffe)
#'   CCC                            Lin's concordance correlation
val_metrics <- function(obs, pred) {
  e <- pred - obs
  c(
    n         = length(obs),
    mean_obs  = mean(obs),
    ME        = mean(e),                                   # bias (m3)
    ME_pct    = 100 * mean(e) / mean(obs),                 # bias (% of mean observed)
    MAE       = mean(abs(e)),
    RMSE      = sqrt(mean(e^2)),
    RMSE_pct  = 100 * sqrt(mean(e^2)) / mean(obs),
    GMR       = exp(mean(log(pred / obs))),                # geometric mean ratio
    R2        = cor(obs, pred)^2,                          # precision only
    EF        = 1 - sum(e^2) / sum((obs - mean(obs))^2),   # Nash-Sutcliffe
    CCC       = ccc(obs, pred)                             # precision + accuracy
  )
}

#' One-row summary of a group of trees (species or volume class)
#'
#' @param g  data.frame with columns obs, pred and logr (= log(pred / obs))
#' @return   one-row data.frame: n, ME_m3, ME_pct, RMSE_pct, GMR, R2, CCC, p_logratio
#'           p_logratio = p-value of the t-test on logr (H0: GMR = 1); NA if n < 5
summ_group <- function(g) {
  m <- val_metrics(g$obs, g$pred)
  p <- if (nrow(g) >= 5) t.test(g$logr)$p.value else NA_real_
  data.frame(n = nrow(g),
             ME_m3 = m[["ME"]], ME_pct = m[["ME_pct"]], RMSE_pct = m[["RMSE_pct"]],
             GMR = m[["GMR"]], R2 = m[["R2"]], CCC = m[["CCC"]],
             p_logratio = p)
}



# ------------------------------------------------------------------------------
# 7.1 Full set of tests for ONE group of trees (e.g. one species)
# ------------------------------------------------------------------------------

#' Accuracy metrics and statistical tests for one group of trees
#'
#' Runs, on ONE group (typically one species), everything that 04_ModelValidationAgainstDestructive.R
#' reports: accuracy metrics with bootstrap CIs, tests of bias (paired t-test,
#' Wilcoxon, log-ratio t-test, TOST equivalence), regression on the 1:1 line
#' (obs = a + b * pred, with joint F-test), Bland-Altman limits, proportional-bias
#' and Breusch-Pagan tests. Call it once per species (see 04_ModelValidationAgainstDestructive.R).
#'
#' With fewer than `min_n` trees only the descriptive metrics are returned and all
#' tests are NA (they would have almost no power and some cannot be computed).
#'
#' @param d          data.frame with columns obs and pred (m3), one row per tree
#' @param eq_margin  TOST equivalence margin on the volume ratio (0.10 = +-10 %)
#' @param n_boot     number of bootstrap replicates for the confidence intervals
#' @param min_n      minimum number of trees to run the tests
#' @param verbose    print the results to the console
#' @param label      name of the group (species), used in the output
#' @return list with
#'   label, n, data     group name, sample size, data with err / rel_err / logr / avg
#'   metrics            named vector from val_metrics()
#'   metrics_tab        metrics with bootstrap 95 % CI (NULL if n < min_n)
#'   fit                lm(obs ~ pred) (NULL if n < min_n)
#'   ba_mean, loa       Bland-Altman mean difference and 95 % limits of agreement
#'   summary            ONE-ROW data.frame with the key results and p-values
#'                      (column `reading` gives the verdict of the log-ratio test
#'                      combined with TOST, see 04_ModelValidationAgainstDestructive.R)
validation_tests <- function(d, eq_margin = 0.10, n_boot = 2000, min_n = 5,
                             verbose = TRUE, label = "All") {
  
  d <- d[is.finite(d$obs) & is.finite(d$pred) & d$obs > 0 & d$pred > 0, ]
  n <- nrow(d)
  
  d$err     <- d$pred - d$obs                 # error (m3)
  d$rel_err <- 100 * d$err / d$obs            # relative error (%)
  d$logr    <- log(d$pred / d$obs)            # log ratio (multiplicative error)
  d$avg     <- (d$pred + d$obs) / 2
  
  if (verbose) cat(sprintf("\n############ %s  (n = %d) ############\n", label, n))
  
  if (n < 2) {
    message("  [", label, "] fewer than 2 valid trees: nothing computed.")
    return(list(label = label, n = n, data = d, metrics = NULL, metrics_tab = NULL,
                fit = NULL, summary = data.frame(Species = label, n = n)))
  }
  
  metrics <- val_metrics(d$obs, d$pred)
  
  # --- descriptive part of the summary row (always available) ------------------
  summ <- data.frame(Species = label, n = n,
                     mean_obs = metrics[["mean_obs"]],
                     ME_m3 = metrics[["ME"]], ME_pct = metrics[["ME_pct"]],
                     RMSE_pct = metrics[["RMSE_pct"]], GMR = metrics[["GMR"]],
                     R2 = metrics[["R2"]], EF = metrics[["EF"]], CCC = metrics[["CCC"]])
  
  # --- columns filled by the tests (NA if n < min_n) -----------------------------
  test_cols <- c("ME_pct_low", "ME_pct_high", "CCC_low", "CCC_high",
                 "p_ttest", "p_shapiro", "p_wilcoxon", "p_logratio",
                 "GMR_low", "GMR_high", "p_tost",
                 "a", "p_a", "b", "p_b1", "p_joint",
                 "BA_mean", "LoA_low", "LoA_high", "LoA_ratio_low", "LoA_ratio_high",
                 "prop_slope", "p_prop", "p_bp")
  for (cc in test_cols) summ[[cc]] <- NA_real_
  summ$reading <- NA_character_
  
  if (n < min_n) {
    message("  [", label, "] only ", n, " trees (< ", min_n,
            "): descriptive metrics only, no tests.")
    if (verbose) print(round(metrics, 4))
    return(list(label = label, n = n, data = d, metrics = metrics, metrics_tab = NULL,
                fit = NULL, summary = summ))
  }
  
  # --- 1. accuracy metrics with bootstrap CI --------------------------------------
  boot_mat <- t(replicate(n_boot, {
    i <- sample(n, replace = TRUE)
    val_metrics(d$obs[i], d$pred[i])
  }))
  ci <- apply(boot_mat, 2, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  
  metrics_tab <- data.frame(metric = names(metrics), value = as.numeric(metrics),
                            ci_low = ci[1, ], ci_high = ci[2, ])
  metrics_tab$ci_low [metrics_tab$metric %in% c("n", "mean_obs")] <- NA
  metrics_tab$ci_high[metrics_tab$metric %in% c("n", "mean_obs")] <- NA
  
  summ$ME_pct_low <- ci[1, "ME_pct"]; summ$ME_pct_high <- ci[2, "ME_pct"]
  summ$CCC_low    <- ci[1, "CCC"];    summ$CCC_high    <- ci[2, "CCC"]
  
  if (verbose) {
    cat("\n== Accuracy metrics (pred - obs; bootstrap 95 % CI) ==\n")
    print(transform(metrics_tab, value = round(value, 4),
                    ci_low = round(ci_low, 4), ci_high = round(ci_high, 4)),
          row.names = FALSE)
    cat("\n== Tests of bias (H0: no systematic difference) ==\n")
  }
  
  # --- 2. tests of bias -----------------------------------------------------------
  # paired t-test on the differences (m3)
  tt <- t.test(d$pred, d$obs, paired = TRUE)
  summ$p_ttest <- tt$p.value
  if (verbose) {
    cat(sprintf("Paired t-test        : mean diff = %+.4f m3 | t = %.2f | df = %d | p = %.4g\n",
                tt$estimate, tt$statistic, tt$parameter, tt$p.value))
    cat(sprintf("                       95%% CI of the mean diff: [%+.4f, %+.4f] m3\n",
                tt$conf.int[1], tt$conf.int[2]))
  }
  
  # normality of the differences (p < 0.05 -> prefer Wilcoxon / log-ratio test)
  if (n >= 3 && n <= 5000) {
    sw <- shapiro.test(d$err)
    summ$p_shapiro <- sw$p.value
    if (verbose)
      cat(sprintf("Shapiro-Wilk (diff)  : W = %.3f | p = %.4g %s\n", sw$statistic, sw$p.value,
                  ifelse(sw$p.value < 0.05, " -> not normal: prefer Wilcoxon / log-ratio test", "")))
  }
  
  # Wilcoxon signed-rank (median difference, no normality assumption)
  wt <- wilcox.test(d$pred, d$obs, paired = TRUE, exact = FALSE)
  summ$p_wilcoxon <- wt$p.value
  if (verbose) cat(sprintf("Wilcoxon signed-rank : V = %.0f | p = %.4g\n", wt$statistic, wt$p.value))
  
  # t-test on the log ratio (H0: geometric mean ratio = 1)
  tl <- t.test(d$logr)
  summ$p_logratio <- tl$p.value
  summ$GMR_low    <- exp(tl$conf.int[1])
  summ$GMR_high   <- exp(tl$conf.int[2])
  if (verbose)
    cat(sprintf("Log-ratio t-test     : GMR = %.3f (%+.1f %%) | 95%% CI [%.3f, %.3f] | p = %.4g\n",
                exp(tl$estimate), 100 * (exp(tl$estimate) - 1),
                exp(tl$conf.int[1]), exp(tl$conf.int[2]), tl$p.value))
  
  # TOST equivalence (H0: bias larger than +-eq_margin)
  m    <- mean(d$logr); se <- sd(d$logr) / sqrt(n)
  lo   <- log(1 - eq_margin); hi <- log(1 + eq_margin)
  p_lo <- pt((m - lo) / se, n - 1, lower.tail = FALSE)   # H0: m <= lo
  p_hi <- pt((m - hi) / se, n - 1, lower.tail = TRUE)    # H0: m >= hi
  summ$p_tost <- max(p_lo, p_hi)
  if (verbose)
    cat(sprintf("TOST equivalence (+-%.0f%%): p = %.4g -> %s\n", 100 * eq_margin, summ$p_tost,
                ifelse(summ$p_tost < 0.05,
                       "bias is significantly within the margin (equivalent)",
                       "cannot conclude equivalence within the margin")))
  
  # verdict: log-ratio test x TOST
  summ$reading <- if (summ$p_logratio >= 0.05 && summ$p_tost <  0.05) "EQUIVALENT (no or negligible bias)"
  else if (summ$p_logratio >= 0.05 && summ$p_tost >= 0.05)           "INCONCLUSIVE (too few trees / too much scatter)"
  else if (summ$p_logratio <  0.05 && summ$p_tost <  0.05)           "small but real bias, within the margin"
  else                                                               "BIASED beyond the margin"
  
  # --- 3. regression on the 1:1 line: obs = a + b * pred ---------------------------
  fit <- lm(obs ~ pred, data = d)
  sm  <- summary(fit)
  cf  <- coef(sm)
  summ$a    <- cf[1, 1]; summ$p_a <- cf[1, 4]
  summ$b    <- cf[2, 1]
  t_b1      <- (cf[2, 1] - 1) / cf[2, 2]
  summ$p_b1 <- 2 * pt(abs(t_b1), df.residual(fit), lower.tail = FALSE)
  
  delta  <- coef(fit) - c(0, 1)
  Fjoint <- tryCatch(as.numeric(t(delta) %*% solve(vcov(fit)) %*% delta) / 2,
                     error = function(e) NA_real_)
  summ$p_joint <- pf(Fjoint, 2, df.residual(fit), lower.tail = FALSE)
  
  if (verbose) {
    cat("\n== Regression  obs = a + b * pred ==\n")
    cat(sprintf("a (intercept) = %+.4f m3 | SE = %.4f | H0 a = 0: p = %.4g\n",
                cf[1, 1], cf[1, 2], cf[1, 4]))
    cat(sprintf("b (slope)     = %.4f     | SE = %.4f | H0 b = 1: p = %.4g\n",
                cf[2, 1], cf[2, 2], summ$p_b1))
    cat(sprintf("R2 = %.4f | adj. R2 = %.4f | residual SE = %.4f m3\n",
                sm$r.squared, sm$adj.r.squared, sm$sigma))
    cat(sprintf("Joint test H0 (a = 0, b = 1): F(2, %d) = %.3f | p = %.4g %s\n",
                df.residual(fit), Fjoint, summ$p_joint,
                ifelse(is.na(summ$p_joint), "",
                       ifelse(summ$p_joint < 0.05, " -> prediction departs from the 1:1 line",
                              " -> no evidence against the 1:1 line"))))
  }
  
  # --- 4. Bland-Altman ---------------------------------------------------------------
  ba_mean <- mean(d$err); ba_sd <- sd(d$err)
  loa     <- ba_mean + c(-1.96, 1.96) * ba_sd
  summ$BA_mean <- ba_mean
  summ$LoA_low <- loa[1]; summ$LoA_high <- loa[2]
  summ$LoA_ratio_low  <- exp(mean(d$logr) - 1.96 * sd(d$logr))
  summ$LoA_ratio_high <- exp(mean(d$logr) + 1.96 * sd(d$logr))
  
  # proportional bias: does the error change with tree size?
  pb <- summary(lm(err ~ avg, data = d))$coefficients
  summ$prop_slope <- pb[2, 1]; summ$p_prop <- pb[2, 4]
  
  # Breusch-Pagan: does the spread of the errors grow with volume?
  e2   <- residuals(fit)^2
  bp   <- summary(lm(e2 ~ d$pred))$r.squared * n
  summ$p_bp <- pchisq(bp, 1, lower.tail = FALSE)
  
  if (verbose) {
    cat("\n== Bland-Altman ==\n")
    cat(sprintf("Mean difference = %+.4f m3 | 95 %% limits of agreement: [%+.4f, %+.4f] m3\n",
                ba_mean, loa[1], loa[2]))
    cat(sprintf("Log scale: ratio pred/obs within [%.2f, %.2f] for 95 %% of trees\n",
                summ$LoA_ratio_low, summ$LoA_ratio_high))
    cat(sprintf("Proportional bias (diff ~ mean): slope = %+.4f | p = %.4g %s\n",
                pb[2, 1], pb[2, 4],
                ifelse(pb[2, 4] < 0.05, " -> error depends on tree volume", "")))
    cat(sprintf("Breusch-Pagan (resid^2 ~ pred): chi2 = %.2f | p = %.4g %s\n",
                bp, summ$p_bp,
                ifelse(summ$p_bp < 0.05, " -> variance grows with volume (expected for volumes)", "")))
  }
  
  list(label = label, n = n, data = d, metrics = metrics, metrics_tab = metrics_tab,
       fit = fit, ba_mean = ba_mean, loa = loa, summary = summ)
}




# ------------------------------------------------------------------------------
# 7.2 Four diagnostic plots for ONE group of trees
# ------------------------------------------------------------------------------

#' Diagnostic plots of one validation group
#'
#' Four panels: (a) observed vs predicted with the 1:1 line and the regression
#' line, (b) Bland-Altman, (c) relative error vs volume (log x), (d) normal Q-Q of
#' log(pred / obs). How to read them: see 04_ModelValidationAgainstDestructive.R.
#'
#' @param res   output of validation_tests() (needs n >= min_n, else nothing is drawn)
#' @param file  png file to write; NULL = draw on the current device
#' @param col   point colour
plot_validation_group <- function(res, file = NULL, col = "#4575b4") {
  if (is.null(res$fit)) return(invisible(NULL))
  d <- res$data
  
  if (!is.null(file)) png(file, width = 1600, height = 1400, res = 150)
  op <- par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
  on.exit({ par(op); if (!is.null(file)) dev.off() })
  pc <- adjustcolor(col, 0.8)
  
  # (a) observed vs predicted
  plot(d$pred, d$obs, pch = 16, col = pc,
       xlab = "Predicted volume (m3)", ylab = "Destructive volume (m3)",
       main = sprintf("%s - 1:1 plot (R2 = %.3f, CCC = %.3f)", res$label,
                      res$metrics[["R2"]], res$metrics[["CCC"]]))
  abline(0, 1, lty = 2, lwd = 2)
  abline(res$fit, col = "red", lwd = 2)
  legend("bottomright", legend = c("1:1", "obs = a + b*pred"), lty = c(2, 1),
         col = c("black", "red"), lwd = 2, bty = "n", cex = 0.8)
  
  # (b) Bland-Altman
  plot(d$avg, d$err, pch = 16, col = pc,
       xlab = "Mean of predicted and observed (m3)", ylab = "Predicted - observed (m3)",
       main = "Bland-Altman")
  abline(h = res$ba_mean, lwd = 2)
  abline(h = res$loa, lty = 2, col = "red", lwd = 2)
  abline(h = 0, col = "grey60")
  
  # (c) relative error vs volume
  plot(d$obs, d$rel_err, log = "x", pch = 16, col = pc,
       xlab = "Destructive volume (m3, log scale)", ylab = "Relative error (%)",
       main = "Relative error vs tree volume")
  abline(h = 0, lty = 2, lwd = 2)
  lw <- lowess(log(d$obs), d$rel_err)
  lines(exp(lw$x), lw$y, col = "red", lwd = 2)
  
  # (d) normality of the log ratio
  qqnorm(d$logr, pch = 16, col = pc, main = "Normal Q-Q of log(pred / obs)")
  qqline(d$logr, col = "red", lwd = 2)
  
  invisible(NULL)
}








# ==============================================================================
# 8. SIZE-DEPENDENT TAPER (does the shape change with DBH and / or height?)
# ==============================================================================
# The species curve d_rel = f(h_rel) assumes that all trees of a species share
# the same relative shape. A tree's allometry changes with age and size (a thick
# short tree and a thin tall tree do not taper alike). Two ways to let the shape
# depend on size:
#
#   M1  DBH classes     one curve per DBH class (quartiles by default); a class
#                       with too few trees falls back to the species curve.
#   M2  varying-coefficient GAM
#           d_rel = s(h_rel) + s(h_rel, by = lnDBH_c) + s(h_rel, by = lnH_c)
#       s(h_rel) is the curve of the "median" tree; the by-terms add a correction
#       that grows linearly (in log scale) with DBH and / or total height, and can
#       vary along the stem. Any of the two covariates can be switched off:
#           use_dbh = TRUE,  use_h = FALSE   DBH only
#           use_dbh = FALSE, use_h = TRUE    height only
#           use_dbh = TRUE,  use_h = TRUE    both
#       Covariates enter linearly in log scale (centred), which extrapolates
#       sensibly in the thin tails of the size distribution (a full tensor-product
#       surface was unstable near the base and for the smallest / largest trees).
#       At prediction time the covariates are clamped to the range seen in
#       training.
#
# The data passed to the fitting functions need the columns
#   TreeID, h, h_rel, d_rel, DBH_cm, Htot_m   (as in diam_norm in 02_Processing.R)

# --- 8.1 Covariates -----------------------------------------------------------------

#' Build the design data.frame of the size model
#'
#' @param h_rel,DBH_cm,Htot_m  relative height, DBH (cm), total height (m)
#' @param rng  list(lnDBH, lnH): ranges seen in training; covariates are clamped to them
#' @param ctr  named vector (lnDBH, lnH): centres subtracted from the log covariates
#' @return     data.frame: h_rel, lnDBH, lnH
size_design <- function(h_rel, DBH_cm, Htot_m, rng = NULL, ctr = NULL) {
  lnD <- log(DBH_cm); lnH <- log(Htot_m)
  if (!is.null(rng)) {
    lnD <- pmin(pmax(lnD, rng$lnDBH[1]), rng$lnDBH[2])
    lnH <- pmin(pmax(lnH, rng$lnH[1]),   rng$lnH[2])
  }
  if (!is.null(ctr)) { lnD <- lnD - ctr[["lnDBH"]]; lnH <- lnH - ctr[["lnH"]] }
  data.frame(h_rel = h_rel, lnDBH = lnD, lnH = lnH)
}


# --- 8.2 M2: varying-coefficient GAM ------------------------------------------------------

#' Fit the species taper with DBH and / or total height as covariates (M2)
#'
#' Same hand-placed knots, smoothing, REML and tip pseudo-observations as
#' fit_species_taper(); each tree's pseudo-observation carries its own DBH / H.
#'
#' Two optional extensions handle the fact that the points of one tree are not
#' independent (they lie along one stem and are autocorrelated):
#'
#'  * random_tree = TRUE adds a random intercept per tree, s(TreeID, bs = "re"):
#'    a tree whose whole profile lies a little above or below the species curve
#'    (e.g. because of its DBH) no longer distorts the curve.
#'  * rho: AR(1) correlation of the residuals ALONG each tree (points ordered by
#'    height; the first point of each tree restarts the correlation). Use
#'      rho = 0        no autocorrelation (default)
#'      rho = 0.8      fixed value in [0, 1)
#'      rho = "scan"   choose rho on rho_grid by minimising the fREML score, then
#'                     refit with the best value (the chosen value, the scores and
#'                     the lag-1 residual autocorrelation of the rho = 0 fit are
#'                     stored in the model).
#'
#' With the default random_tree = FALSE and rho = 0 the model is fitted with
#' mgcv::gam() exactly as before; otherwise mgcv::bam(method = "fREML") is used
#' (required for the AR(1) structure). NOTE: AIC values of gam and bam fits are
#' not comparable; compare the variants by cross-validation.
#'
#' Predictions (predict_taper_size) are at population level: the tree random
#' intercepts are switched off, since a new tree has no random effect.
#'
#' @param sp_data      data.frame (one species) with TreeID, h_rel, d_rel, DBH_cm, Htot_m
#' @param sp_name      species label (messages only)
#' @param use_dbh      include the DBH correction s(h_rel, by = lnDBH)
#' @param use_h        include the height correction s(h_rel, by = lnH)
#'                     (both FALSE = species curve only, useful as a baseline that
#'                     shares the random intercept / AR(1) structure)
#' @param random_tree  add a random intercept per tree
#' @param rho          0, a number in [0, 1), or "scan" (see above)
#' @param rho_grid     values tried when rho = "scan"
#' @param knots_h,gamma,w_anchor,family  as in fit_species_taper()
#' @return  a gam / bam object with extra elements $cov_range, $cov_ctr, $use_dbh,
#'          $use_h, $random_tree, $tree_levels, $rho (value used), $rho_acf,
#'          $rho_scan (data.frame rho, score; only for rho = "scan"), needed by
#'          predict_taper_size(); NULL if the fit is not possible
fit_species_taper_size <- function(sp_data, sp_name,
                                   use_dbh     = TRUE,
                                   use_h       = TRUE,
                                   random_tree = FALSE,
                                   rho         = 0,
                                   rho_grid    = seq(0.5, 0.95, by = 0.05),
                                   knots_h     = KNOTS_H,
                                   gamma       = GAM_GAMMA,
                                   w_anchor    = W_ANCHOR,
                                   family      = GAM_FAMILY) {
  
  scan_rho <- identical(rho, "scan")
  if (!scan_rho && !(is.numeric(rho) && length(rho) == 1 && rho >= 0 && rho < 1))
    stop("rho must be 0, a single number in [0, 1), or \"scan\".")
  
  sp_data <- sp_data[is.finite(sp_data$h_rel) & is.finite(sp_data$d_rel) &
                       sp_data$d_rel > 0 & sp_data$DBH_cm > 0 & sp_data$Htot_m > 0 &
                       sp_data$h_rel >= min(knots_h) & sp_data$h_rel <= max(knots_h), ]
  
  trees <- unique(sp_data[, c("TreeID", "DBH_cm", "Htot_m")])
  if (nrow(sp_data) < 3 * length(knots_h) || nrow(trees) < 20) {
    message("  [", sp_name, "] Too few obs/trees for the size model. Skipping.")
    return(NULL)
  }
  
  # centres and ranges of the (log) covariates, stored in the model
  ctr <- c(lnDBH = median(log(trees$DBH_cm)), lnH = median(log(trees$Htot_m)))
  rng <- list(lnDBH = range(log(trees$DBH_cm)), lnH = range(log(trees$Htot_m)))
  
  # observations (weight 1) + one tip pseudo-observation per tree (weight w_anchor)
  dat <- rbind(
    data.frame(size_design(sp_data$h_rel, sp_data$DBH_cm, sp_data$Htot_m, ctr = ctr),
               d_rel = sp_data$d_rel, w = 1,
               TreeID = as.character(sp_data$TreeID), stringsAsFactors = FALSE),
    data.frame(size_design(rep(1, nrow(trees)), trees$DBH_cm, trees$Htot_m, ctr = ctr),
               d_rel = 0, w = w_anchor,
               TreeID = as.character(trees$TreeID), stringsAsFactors = FALSE)
  )
  
  # TreeID as a factor; rows ordered by tree then height (needed by the AR(1)
  # structure); `first` marks the first point of each tree
  dat$TreeID <- factor(dat$TreeID)
  dat        <- dat[order(dat$TreeID, dat$h_rel), ]
  dat$first  <- !duplicated(dat$TreeID)
  
  # formula: species curve + requested by-terms + optional tree random intercept
  K     <- length(knots_h)
  terms <- sprintf("s(h_rel, bs = 'cr', k = %d)", K)
  if (use_dbh)     terms <- c(terms, sprintf("s(h_rel, by = lnDBH, bs = 'cr', k = %d)", K))
  if (use_h)       terms <- c(terms, sprintf("s(h_rel, by = lnH, bs = 'cr', k = %d)", K))
  if (random_tree) terms <- c(terms, "s(TreeID, bs = 're')")
  fml <- as.formula(paste("d_rel ~", paste(terms, collapse = " + ")))
  
  use_bam <- random_tree || scan_rho || rho != 0
  
  # one fit for a given rho (gam as before, or bam with fREML and AR(1))
  fit_one <- function(r) {
    if (use_bam) {
      bam(fml, data = dat, weights = w, knots = list(h_rel = knots_h),
          method = "fREML", gamma = gamma, family = family,
          rho = r, AR.start = dat$first)
      
      
      
      
    } else {
      gam(fml, data = dat, weights = w, knots = list(h_rel = knots_h),
          method = "REML", gamma = gamma, family = family)
    }
  }
  
  # --- choice of rho: grid scan on the fREML score -----------------------------
  rho_use  <- if (scan_rho) NA_real_ else rho
  rho_scan <- NULL
  rho_acf  <- NA_real_
  
  if (scan_rho) {
    sc <- vapply(rho_grid, function(r)
      tryCatch(fit_one(r)$gcv.ubre, error = function(e) NA_real_), numeric(1))
    if (all(is.na(sc))) {
      message("  [", sp_name, "] rho scan failed for all values of rho_grid."); return(NULL)
    }
    rho_use  <- rho_grid[which.min(sc)]
    rho_scan <- data.frame(rho = rho_grid, score = sc)
    
    # reference: lag-1 autocorrelation of the residuals (within trees) without AR(1)
    f0 <- tryCatch(fit_one(0), error = function(e) NULL)
    if (!is.null(f0)) {
      r0      <- as.numeric(residuals(f0))
      same    <- dat$TreeID[-1] == dat$TreeID[-nrow(dat)]
      rho_acf <- cor(r0[-length(r0)][same], r0[-1][same])
    }
  }
  
  mod <- tryCatch(
    fit_one(rho_use),
    error = function(e) {
      message("  [", sp_name, "] size GAM failed: ", conditionMessage(e)); NULL
    }
  )
  if (!is.null(mod)) {
    mod$cov_range   <- rng;  mod$cov_ctr <- ctr
    mod$use_dbh     <- use_dbh; mod$use_h <- use_h
    mod$random_tree <- random_tree
    mod$tree_levels <- levels(dat$TreeID)
    mod$rho         <- rho_use
    mod$rho_acf     <- rho_acf
    mod$rho_scan    <- rho_scan
  }
  mod
}

#' Predict d_rel from a size model for given h_rel, DBH (cm) and H (m)
#'
#' Population-level prediction: if the model has a tree random intercept it is
#' switched off (exclude = "s(TreeID)"; a valid TreeID level is supplied only
#' because predict() requires the variable).
#'
#' @param mod     gam / bam object from fit_species_taper_size()
#' @param h_rel   relative height(s)
#' @param DBH_cm  DBH of the tree(s), cm
#' @param Htot_m  total height of the tree(s), m
#' @return        numeric vector of relative diameters
predict_taper_size <- function(mod, h_rel, DBH_cm, Htot_m) {
  n  <- max(length(h_rel), length(DBH_cm), length(Htot_m))
  nd <- size_design(rep_len(h_rel, n), rep_len(DBH_cm, n), rep_len(Htot_m, n),
                    rng = mod$cov_range, ctr = mod$cov_ctr)
  if (isTRUE(mod$random_tree)) {
    nd$TreeID <- factor(rep(mod$tree_levels[1], n), levels = mod$tree_levels)
    as.numeric(predict(mod, newdata = nd, exclude = "s(TreeID)"))
  } else {
    as.numeric(predict(mod, newdata = nd))
  }
}




#' Total stem volume of one tree from a size model (volume function 1, size version)
#'
#' Same integration as predict_sp_volume(), but the taper depends on the tree's
#' DBH and height. Use it as a drop-in replacement in the validation scripts.
#'
#' @param DBH_cm,Htot_m  DBH (cm) and total height (m), single values
#' @param mod            gam object from fit_species_taper_size()
#' @param n_steps        number of integration points
#' @return               stem volume (m3)
predict_sp_volume_size <- function(DBH_cm, Htot_m, mod, n_steps = 1000) {
  h_rel <- seq(0, 1, length.out = n_steps)
  pred  <- pmax(predict_taper_size(mod, h_rel, DBH_cm, Htot_m), 0)
  D_m   <- (DBH_cm / 100) * pred
  Area  <- pi / 4 * D_m^2
  sum((Area[-1] + Area[-length(Area)]) / 2 * diff(h_rel * Htot_m))
}


# --- 8.3 M1: DBH classes -------------------------------------------------------------------

#' Fit one species taper per DBH class (M1)
#'
#' @param sp_data   data.frame (one species) with TreeID, h_rel, d_rel, DBH_cm
#' @param sp_name   species label
#' @param n_classes number of classes (equal tree count) if breaks is NULL
#' @param breaks    fixed inner cut-points (cm) or NULL
#' @param min_trees a class with fewer trees uses `fallback`
#' @param fallback  gam object used for sparse classes (usually the species curve)
#' @param ...       passed to fit_species_taper()
#' @return list(breaks, labels, models, fallback, n_trees)
fit_species_taper_classes <- function(sp_data, sp_name,
                                      n_classes = N_CLASSES,
                                      breaks    = DBH_BREAKS,
                                      min_trees = MIN_TREES_CLASS,
                                      fallback  = NULL, ...) {
  
  trees <- unique(sp_data[, c("TreeID", "DBH_cm")])
  
  inner <- if (is.null(breaks)) {
    unname(quantile(trees$DBH_cm,
                    probs = seq(0, 1, length.out = n_classes + 1))[2:n_classes])
  } else breaks
  inner <- unique(inner)
  brk   <- c(-Inf, inner, Inf)
  n_cl  <- length(brk) - 1
  
  # class of each tree, then of each observation
  cls_tree <- findInterval(trees$DBH_cm, brk, all.inside = TRUE)
  names(cls_tree) <- trees$TreeID
  cls_obs  <- cls_tree[as.character(sp_data$TreeID)]
  
  lab <- vapply(seq_len(n_cl), function(i) {
    lo  <- if (is.finite(brk[i]))     sprintf("%.0f", brk[i])     else NULL
    hi  <- if (is.finite(brk[i + 1])) sprintf("%.0f", brk[i + 1]) else NULL
    rng <- if (is.null(lo)) paste0("<", hi) else if (is.null(hi)) paste0(">", lo)
    else paste0(lo, "-", hi)
    sprintf("C%d (%s cm)", i, rng)
  }, character(1))
  
  mods <- lapply(seq_len(n_cl), function(i) {
    d <- sp_data[cls_obs == i, ]
    if (n_distinct(d$TreeID) < min_trees) return(NULL)
    fit_species_taper(d, paste0(sp_name, " ", lab[i]), ...)
  })
  
  list(breaks = brk, labels = lab, models = mods, fallback = fallback,
       n_trees = as.integer(table(factor(cls_tree, levels = seq_len(n_cl)))))
}

#' Predict d_rel from the DBH-class model (M1)
#'
#' @param obj     output of fit_species_taper_classes()
#' @param h_rel   relative height(s)
#' @param DBH_cm  DBH of the tree(s), cm (decides the class)
#' @return        numeric vector (NA if neither the class model nor the fallback exists)
predict_taper_classes <- function(obj, h_rel, DBH_cm) {
  n      <- max(length(h_rel), length(DBH_cm))
  h_rel  <- rep_len(h_rel, n);  DBH_cm <- rep_len(DBH_cm, n)
  cls    <- findInterval(DBH_cm, obj$breaks, all.inside = TRUE)
  out    <- rep(NA_real_, n)
  for (i in seq_along(obj$models)) {
    idx <- which(cls == i)
    if (!length(idx)) next
    m <- if (!is.null(obj$models[[i]])) obj$models[[i]] else obj$fallback
    if (is.null(m)) next
    out[idx] <- as.numeric(predict(m, newdata = data.frame(h_rel = h_rel[idx])))
  }
  out
}


# --- 8.4 Tree-held-out cross-validation of all taper variants -------------------------------
# Whole TREES are held out (not random points, which would leak information
# between neighbouring points of the same tree). In-sample fit is useless here:
# a more flexible model always fits its own data better.

#' Trapezoid volume (m3) of the measured section of a stem
#' @param h     heights (m)
#' @param D_cm  diameters (cm)
sec_vol <- function(h, D_cm) {
  o <- order(h); h <- h[o]; A <- pi * (D_cm[o] / 200)^2
  if (length(h) < 2) return(NA_real_)
  sum(diff(h) * (head(A, -1) + tail(A, -1)) / 2)
}

#' Cross-validate the five taper variants of one species
#'
#' Models compared: M0 species curve | M1 DBH classes | M2a size GAM (DBH) |
#' M2b size GAM (H) | M2c size GAM (DBH + H). A model that cannot be fitted on a
#' training set falls back on the species curve for that fold.
#'
#' @param sp_data  data.frame (one species) with TreeID, h, h_rel, d_rel, DBH_cm, Htot_m
#' @param sp_name  species label
#' @param k_folds  number of folds (trees are assigned to folds at random)
#' @param seed     random seed of the fold assignment
#' @return         long data.frame of held-out predictions: TreeID, h, h_rel, d_rel,
#'                 DBH_cm, model, pred, Species
cv_size_effect <- function(sp_data, sp_name, k_folds = 5, seed = 1, size_args = list()) {
  
  set.seed(seed)
  trees <- unique(sp_data$TreeID)
  fold  <- sample(rep_len(seq_len(k_folds), length(trees)))
  names(fold) <- trees
  sp_data$fold <- fold[as.character(sp_data$TreeID)]
  
  out <- vector("list", k_folds)
  for (f in seq_len(k_folds)) {
    train <- sp_data[sp_data$fold != f, ]
    test  <- sp_data[sp_data$fold == f, ]
    
    m0 <- fit_species_taper(train, sp_name)
    if (is.null(m0)) next
    m1  <- fit_species_taper_classes(train, sp_name, fallback = m0)
    fit_sz <- function(use_dbh, use_h)
      do.call(fit_species_taper_size,
              c(list(sp_data = train, sp_name = sp_name, use_dbh = use_dbh, use_h = use_h),
                size_args))
    m2d  <- fit_sz(TRUE,  FALSE)
    m2h  <- fit_sz(FALSE, TRUE)
    m2c  <- fit_sz(TRUE,  TRUE)
    m2b0 <- if (length(size_args)) fit_sz(FALSE, FALSE) else NULL   # RE/AR1 baseline
    
    p0  <- as.numeric(predict(m0, newdata = data.frame(h_rel = test$h_rel)))
    p1  <- predict_taper_classes(m1, test$h_rel, test$DBH_cm)
    size_pred <- function(m)
      if (is.null(m)) p0 else predict_taper_size(m, test$h_rel, test$DBH_cm, test$Htot_m)
    
    base <- test[, c("TreeID", "h", "h_rel", "d_rel", "DBH_cm")]
    out[[f]] <- rbind(
      cbind(base, model = "M0 global",           pred = p0),
      cbind(base, model = "M1 DBH classes",      pred = p1),
      cbind(base, model = "M2a size GAM (DBH)",  pred = size_pred(m2d)),
      cbind(base, model = "M2b size GAM (H)",    pred = size_pred(m2h)),
      cbind(base, model = "M2c size GAM (DBH+H)", pred = size_pred(m2c))
    )
    if (!is.null(m2b0))
      out[[f]] <- rbind(out[[f]],
                        cbind(base, model = "M0b baseline RE/AR1", pred = size_pred(m2b0)))
  }
  cv <- bind_rows(out)
  cv$Species <- sp_name
  cv
}
#' Summarise the cross-validation of the taper variants
#'
#' @param cv  output of cv_size_effect() (several species can be bound together)
#' @return    one row per species and model:
#'   n_trees         trees held out
#'   RMSE_drel       RMSE of the relative diameter (d_rel units)
#'   Bias_drel       mean(pred - obs) of d_rel
#'   RMSE_base       RMSE for h_rel < 0.2 (butt swell zone)
#'   VolBias_pc, VolRMSE_pc  bias / RMSE (%) of the volume of the measured section
#'   dRMSE_vs_M0_pc  change of RMSE_drel relative to M0 (negative = better than M0)
summarise_cv <- function(cv) {
  
  pt <- cv |>
    group_by(Species, model, TreeID) |>
    summarise(
      V_obs = sec_vol(h, d_rel * DBH_cm),
      V_prd = sec_vol(h, pmax(pred, 0) * DBH_cm),
      .groups = "drop"
    ) |>
    mutate(vol_err_pc = 100 * (V_prd - V_obs) / V_obs)
  
  vol <- pt |>
    group_by(Species, model) |>
    summarise(VolBias_pc = mean(vol_err_pc, na.rm = TRUE),
              VolRMSE_pc = sqrt(mean(vol_err_pc^2, na.rm = TRUE)),
              .groups = "drop")
  
  dia <- cv |>
    filter(!is.na(pred)) |>
    group_by(Species, model) |>
    summarise(
      n_trees   = n_distinct(TreeID),
      RMSE_drel = sqrt(mean((pred - d_rel)^2)),
      Bias_drel = mean(pred - d_rel),
      RMSE_base = sqrt(mean((pred - d_rel)[h_rel < 0.2]^2)),
      .groups   = "drop"
    )
  
  left_join(dia, vol, by = c("Species", "model")) |>
    group_by(Species) |>
    mutate(dRMSE_vs_M0_pc = 100 * (RMSE_drel / RMSE_drel[model == "M0 global"] - 1)) |>
    ungroup() |>
    arrange(Species, model)
}



# --- 8.5 One interface for all taper variants ------------------------------------------------
# Lets a validation script loop over the variants with the same code.
#   M0   species curve                     species_mods[[sp]]
#   M1   DBH classes                       SM$classes[[sp]]
#   M2a  size GAM, DBH only                SM$size[[sp]][["DBH"]]
#   M2b  size GAM, height only             SM$size[[sp]][["H"]]
#   M2c  size GAM, DBH + height            SM$size[[sp]][["DBH_H"]]
# where SM = readRDS("species_taper_size_models.rds") (written by 02_Processing.R).

TAPER_VARIANTS <- c(M0  = "M0 global",
                    M1  = "M1 DBH classes",
                    M2a = "M2a size GAM (DBH)",
                    M2b = "M2b size GAM (H)",
                    M2c = "M2c size GAM (DBH+H)")

#' Relative diameter d_rel predicted by any taper variant
#'
#' @param variant  one of names(TAPER_VARIANTS): "M0", "M1", "M2a", "M2b", "M2c"
#' @param sp       species name
#' @param h_rel    relative height(s)
#' @param DBH_cm   DBH of the tree(s), cm (ignored by M0)
#' @param Htot_m   total height of the tree(s), m (used by M2 only)
#' @param M0       named list of species curves (species_mods)
#' @param SM       list with $size and $classes (species_taper_size_models.rds)
#' @return         numeric vector of d_rel; NA when the model does not exist for
#'                 this species or cannot predict
predict_taper_variant <- function(variant, sp, h_rel, DBH_cm, Htot_m, M0, SM) {
  
  if (!variant %in% names(TAPER_VARIANTS))
    stop("Unknown variant '", variant, "'. Use one of: ",
         paste(names(TAPER_VARIANTS), collapse = ", "))
  
  n  <- max(length(h_rel), length(DBH_cm), length(Htot_m))
  na <- rep(NA_real_, n)
  
  size_pred <- function(key) {
    m <- SM$size[[sp]][[key]]
    if (is.null(m)) na else predict_taper_size(m, h_rel, DBH_cm, Htot_m)
  }
  
  tryCatch(
    switch(variant,
           M0  = { m <- M0[[sp]]
           if (is.null(m)) na
           else as.numeric(predict(m, newdata = data.frame(h_rel = rep_len(h_rel, n)))) },
           M1  = { o <- SM$classes[[sp]]
           if (is.null(o)) na else predict_taper_classes(o, h_rel, DBH_cm) },
           M2a = size_pred("DBH"),
           M2b = size_pred("H"),
           M2c = size_pred("DBH_H")),
    error = function(e) na
  )
}

#' Total stem volume of one tree from any taper variant
#'
#' Same integration as predict_sp_volume() (trapezoidal rule from ground to tip).
#' Negative relative diameters are set to 0 for all variants.
#'
#' @param variant,sp,M0,SM  see predict_taper_variant()
#' @param DBH_cm,Htot_m     DBH (cm) and total height (m), single values
#' @param n_steps           number of integration points
#' @return                  volume (m3), NA if the variant cannot predict
predict_volume_variant <- function(variant, sp, DBH_cm, Htot_m, M0, SM, n_steps = 1000) {
  h_rel <- seq(0, 1, length.out = n_steps)
  d_rel <- predict_taper_variant(variant, sp, h_rel, DBH_cm, Htot_m, M0, SM)
  if (anyNA(d_rel)) return(NA_real_)
  D_m  <- (DBH_cm / 100) * pmax(d_rel, 0)
  Area <- pi / 4 * D_m^2
  sum((Area[-1] + Area[-length(Area)]) / 2 * diff(h_rel * Htot_m))
}


# --- 8.6 Accuracy metrics of predicted diameters -----------------------------------------------

#' Accuracy of predicted diameters for a set of points
#'
#' @param df  data.frame with TreeID, D_obs and D_pred (cm)
#' @return    one-row data.frame: n, n_trees, Bias_cm, RMSE_cm (error = pred - obs),
#'            Bias_pct and RMSE_pct (in % of the mean observed diameter), R2
diam_metrics <- function(df) {
  e <- df$D_pred - df$D_obs
  data.frame(
    n        = nrow(df),
    n_trees  = n_distinct(df$TreeID),
    Bias_cm  = mean(e),
    RMSE_cm  = sqrt(mean(e^2)),
    Bias_pct = 100 * mean(e) / mean(df$D_obs),
    RMSE_pct = 100 * sqrt(mean(e^2)) / mean(df$D_obs),
    R2       = if (nrow(df) > 2) cor(df$D_obs, df$D_pred)^2 else NA_real_
  )
}

# --- 8.7 Volume between diameters (assortments) for ANY taper variant --------------------------
# predict_sp_assortments() (section 6.3) relies on tables computed ONCE PER SPECIES,
# which is only valid when all trees of a species share the same relative curve
# (M0). With the DBH classes (M1) or the size GAMs (M2) the curve depends on the
# tree's DBH and / or height, so the table must be computed PER TREE. The functions
# below do that (one table per tree, then every class is read from it) and give
# the same result as predict_sp_assortments() for M0.
#
# The classes are the same as before, read from the base upwards:
#   limits = c(50, 20, 7)  ->  Vol_over50 | Vol_50_20 | Vol_20_7 | Vol_under7 | Vol_total
# Diameters are those of the point-cloud taper (over bark).

#' Table of the taper curve of ONE tree
#'
#' @param variant,sp,M0,SM  see predict_taper_variant()
#' @param DBH_cm,Htot_m     DBH (cm) and total height (m) of the tree
#' @param n_grid            number of grid points on relative height [0, 1]
#' @return  list(x, d, d_env, cum) as in build_taper_tables(): curve d_rel(x), its
#'          non-increasing envelope and the cumulative integral of d_rel^2;
#'          NULL if the variant has no model for this species
build_tree_taper_table <- function(variant, sp, DBH_cm, Htot_m, M0, SM, n_grid = 2001) {
  x <- seq(0, 1, length.out = n_grid)
  d <- predict_taper_variant(variant, sp, x, DBH_cm, Htot_m, M0, SM)
  if (anyNA(d)) return(NULL)
  d   <- pmax(d, 0)
  a   <- d^2
  cum <- c(0, cumsum(diff(x) * (head(a, -1) + tail(a, -1)) / 2))
  list(x = x, d = d, d_env = cummin(d), cum = cum)
}

#' Volumes of all the classes of ONE tree from its taper table
#'
#' @param tb       output of build_tree_taper_table()
#' @param DBH_cm,Htot_m  DBH (cm) and total height (m) of the tree
#' @param limits   diameter limits (cm), in DECREASING order
#' @param h_stump  minimum starting height (m)
#' @return numeric vector of length(limits) + 1 volumes (m3): over limits[1],
#'         between consecutive limits, under the last limit (they add up to the
#'         whole stem above the stump)
section_volumes_tree <- function(tb, DBH_cm, Htot_m, limits, h_stump = 0) {
  k   <- length(limits)
  bnd <- numeric(k + 2)                       # boundaries in relative height
  bnd[1] <- min(h_stump / Htot_m, 1)          # stump
  for (j in seq_len(k))                       # height where the stem narrows to limits[j]
    bnd[j + 1] <- max(bnd[j], x_at_relative_diam(tb, limits[j] / DBH_cm))
  bnd[k + 2] <- 1                             # tip
  Icum <- approx(tb$x, tb$cum, xout = bnd)$y  # cumulative integral of d_rel^2
  pi / 40000 * DBH_cm^2 * Htot_m * diff(Icum)
}

#' Volumes of the diameter classes for any taper variant
#'
#' Drop-in replacement of predict_sp_assortments() that works with the species
#' curve (M0), the DBH classes (M1) and the size GAMs (M2a, M2b, M2c).
#'
#' @param variant   one of names(TAPER_VARIANTS): "M0", "M1", "M2a", "M2b", "M2c"
#' @param DBH_cm,Htot_m  DBH (cm) and total height (m); vectors
#' @param Species   species name(s); one value or a vector
#' @param M0        named list of species curves (species_mods)
#' @param SM        list with $size and $classes (species_taper_size_models.rds);
#'                  can be NULL for M0
#' @param limits    diameter limits (cm); sorted in decreasing order internally.
#'                  Unlike predict_sp_assortments() there is no tree-dependent
#'                  default: it works for several trees.
#' @param h_stump   minimum starting height (m)
#' @param n_grid    grid size of the taper tables
#' @return data.frame: Species, DBH_cm, Htot_m, one Vol_* column per class,
#'         Vol_total (NA where the variant has no model for the species)
predict_sp_assortments_variant <- function(variant, DBH_cm, Htot_m, Species, M0, SM,
                                           limits  = c(50, 20, 7),
                                           h_stump = 0,
                                           n_grid  = 2001) {
  
  limits  <- sort(limits, decreasing = TRUE)
  k       <- length(limits)
  n       <- max(length(DBH_cm), length(Htot_m), length(Species))
  DBH_cm  <- rep_len(DBH_cm, n)
  Htot_m  <- rep_len(Htot_m, n)
  Species <- rep_len(as.character(Species), n)
  
  # column names of the classes (same as predict_sp_assortments)
  labs <- c(sprintf("Vol_over%g", limits[1]),
            if (k > 1) sprintf("Vol_%g_%g", limits[-k], limits[-1]),
            sprintf("Vol_under%g", limits[k]))
  
  # M0: the curve does not depend on the tree, so one table per species is enough
  cache <- new.env()
  get_table <- function(i) {
    if (variant == "M0") {
      key <- Species[i]
      if (!exists(key, envir = cache, inherits = FALSE))
        assign(key, build_tree_taper_table("M0", key, 1, 1, M0, SM, n_grid), envir = cache)
      get(key, envir = cache)
    } else {
      build_tree_taper_table(variant, Species[i], DBH_cm[i], Htot_m[i], M0, SM, n_grid)
    }
  }
  
  vols    <- matrix(NA_real_, n, k + 1)
  no_mod  <- character(0)
  for (i in seq_len(n)) {
    if (!is.finite(DBH_cm[i]) || !is.finite(Htot_m[i]) || DBH_cm[i] <= 0 || Htot_m[i] <= 0) next
    tb <- get_table(i)
    if (is.null(tb)) { no_mod <- union(no_mod, Species[i]); next }
    vols[i, ] <- section_volumes_tree(tb, DBH_cm[i], Htot_m[i], limits, h_stump)
  }
  if (length(no_mod))
    warning("No '", variant, "' model for: ", paste(no_mod, collapse = ", "),
            " -> NA volumes.", call. = FALSE)
  
  res <- data.frame(Species = Species, DBH_cm = DBH_cm, Htot_m = Htot_m,
                    stringsAsFactors = FALSE)
  for (j in seq_len(k + 1)) res[[labs[j]]] <- vols[, j]
  res$Vol_total <- rowSums(vols)
  res
}

################################################################################
# END OF 01_Functions.R
################################################################################
