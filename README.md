# Stem Taper and Volume Equations from MLS Point-Cloud Data

This repository contains the R code used to build **species-level stem taper equations** from Mobile Laser Scanning (MLS) point clouds, to derive **stem volumes** and **volumes by diameter class** from them, and to **validate** the results against destructive measurements.

---

## Overview

For every scanned tree, the MLS point cloud has been processed beforehand (segmentation, noise filtering, stem extraction) so that the stem diameter is measured at systematic heights, from the ground to the tip. These profiles are then used to:

1. normalise every profile to **relative coordinates** (relative diameter `d_rel = D / DBH`, relative height `h_rel = h / H_tot`);
2. clean the profiles (outlying points, unusable trees);
3. fit **one taper curve per species** with a Generalised Additive Model (GAM), and test whether letting the shape depend on tree size (DBH and/or height) improves it;
4. compute **total stem volume** and **volume between two diameter limits** from the taper curves;
5. **validate** diameters, total volumes and assortments against the felled trees for every model.

The taper model in one line:

```text
d_rel = f(h_rel)      with   d_rel = D(h) / DBH      (≈ 1 at breast height)
                             h_rel = h / H_tot       (0 = ground, 1 = tip)

D(h) = DBH × d_rel(h / H_tot)
```

Species fitted: *Bouleau* (birch), *Hêtre* (beech), *Chênes* (native oaks and red oak included), *Epicéa commun* (Norway spruce), *Sapin de Douglas* (Douglas fir).
In the current results the three broadleaved species give reliable curves; for the two conifers the curve is unreliable in the crown (noise and branches in the point cloud) and should be used with caution.

---

## Analysis workflow

The scripts are numbered in the order in which they must be run.

```text
Per-tree diameter profiles (CSVDiam/<TreeID>PCDiam.csv) + tree metadata (VolumeEquation.csv)
        │
        ▼
01_Functions.R              function library (sourced by 02, 03 and 04, never run alone)
        │
        ▼
02_Processing.R
        ├── DBH and normalised profiles
        ├── profile cleaning
        ├── species taper GAM (M0) with removal of off-curve trees
        ├── size-dependent tapers (M1, M2a, M2b, M2c) + cross-validation
        ├── volume functions: total volume, volume by diameter class
        └── species_taper_models.rds, species_taper_size_models.rds, tables, plots
              │
              ▼
03_DiameterValidation.R
        ├── predicted vs measured diameters on felled trees (M0)
        ├── error by species, relative height and tree
        └── accuracy of volumes by diameter class
              │
              ▼
04_SizeModelValidation.R
        ├── total volume vs destructive volume, for M0, M1, M2a, M2b, M2c
        ├── diameters vs destructive profiles, for all variants
        └── validation tables and plots
```

---

## Input data

| File | Content | Used by |
|---|---|---|
| `VolumeEquation.csv` | Tree-level metadata, one row per tree (see columns below) | 02 |
| `CSVDiam/<TreeID>PCDiam.csv` | Point-cloud diameter profile of each tree (`Step` = height in m, `Diam` = diameter in cm) | 02 |
| `VolumeEquationPlyn2DegBoul.csv` | Destructive sample: one row per felled tree (`IdArb`, `Sp`, `CBH`, `HPC`, `VolumeDestruct`, ...) | 02 (exclusion), 03, 04 |
| `CSVDiam/<TreeID>DestDiam.csv` | Diameters measured on each felled tree (`Step`, `Diam`) | 03, 04 |

Columns of the tree-level metadata used by the scripts:

| Column | Meaning |
|---|---|
| `TreeID` | Tree identifier (matches the profile file name) |
| `Sp` | Species |
| `CBH` | Inventory circumference at 1.30 m (cm); `DBH_inv = CBH / π` |
| `HPC` | Total tree height from the point cloud (m) |
| `VolDagn` | Reference volume from the Dagnelie tariff (two entry tariff, m³) |
| `VolIntegrPC` | Volume integrated from the point cloud |

Notes:

- Files are read with `read.csv2` (`;` separator, `,` decimal). Save the scripts with **UTF-8 encoding** (species names contain accents).
- **The felled trees are never used to fit the models**: `02_Processing.R` removes every tree of the destructive sample from the fit, so that the validation is independent.
- Units: diameters in cm, heights in m, volumes in m³.

---

## Scripts

### `01_Functions.R` – function library

Only **load and define** (packages, default parameters, functions); no data is read and no model is fitted. It is sourced at the top of the other scripts:

```r
source("01_Functions.R")
```

Contents:

| Section | Content |
|---|---|
| 0 | Packages (`tidyverse`, `mgcv`) |
| 1 | Default parameters: `CLEAN` (profile cleaning), `TRIM` (tree trimming), `KNOTS_H`, `GAM_GAMMA`, `W_ANCHOR`, `GAM_FAMILY`, size-model settings. They can be overridden after sourcing in the other scripts, e.g. `CLEAN$k_up <- 3`. |
| 2 | Reading the diameter profiles (`extract_id`, `safe_read_diam`) |
| 3 | Cleaning one profile: robust loess + iterative outlier removal (`clean_profile`) |
| 4 | Species taper GAM (`fit_species_taper`) and its robust version that removes off-curve trees (`fit_species_taper_robust`) |
| 5 | Tree-grouped cross-validation of the GAM (`cv_taper_gam`) |
| 6 | Predictions: diameter at a height (`predict_sp_diam`), **total volume** (`predict_sp_volume`), **volume between two diameters** (`predict_sp_volume_diam`, `predict_sp_assortments`) |
| 7 | Validation metrics and tests (`val_metrics`, `validation_tests`, `plot_validation_group`) |
| 8 | Size-dependent tapers: DBH classes (M1), varying-coefficient GAM (M2), optional random tree effect and AR(1) correlation, cross-validation, one interface for all variants (`predict_taper_variant`, `predict_volume_variant`), assortments for any variant (`predict_sp_assortments_variant`), diameter metrics |

---

### `02_Processing.R` – from raw profiles to taper models and volumes

All user settings are grouped in section 0 (paths, species, screening thresholds, volume settings).

| Section | Step |
|---|---|
| 1 | **Loading and preparation.** Reads the metadata, removes the destructive-sample trees, loads all profiles. The DBH is interpolated at 1.30 m from each tree's own profile. Profiles are normalised to `h_rel` and `d_rel`. |
| 2 | **Profile cleaning.** (a) Outlying points inside each profile are flagged. A tree is dropped if it has too few points, or too many points flagged (> 40 %). A QC table is written (`profile_cleaning_QC.csv`) to report the removed trees. |
| 3 | **Sample size and exploratory plots** per species (all profiles, median profile is displayed). |
| 4 | **Species taper fit (M0).** One GAM per species, `d_rel ~ s(h_rel)`, cubic regression spline with 14 hand-placed knots (denser at the base to capture the root flare). A weighted pseudo-observation (`h_rel = 1`, `d_rel = 0`) is added for each tree to close the curve at the tip. Trees whose whole profile lies too far above or below the curve (typically a wrong DBH) are removed iteratively (`TRIM`) and the curve is refitted. |
| 5 | **Diagnostic plots**: fitted curve over the individual profiles, trees left out, residuals vs fitted and vs height, all species on one panel. |
| 6 | **Taper tables and volume functions** with examples of use. |
| 7 | **Volumes of all trees** from the species taper, compared with the Dagnelie volume and the point-cloud volume (bias, RMSE, relative RMSE). |
| 8 | Optional checks: knot layout cross-validation. |
| 9 | **Export** of models, tables and plots. |
| 10 | **Size-dependent tapers** (does the shape change with tree size?). Compares five variants, selected by tree-held-out cross-validation: **M0** species curve, **M1** one curve per DBH class (4 classes), **M2a** GAM with DBH correction, **M2b** with height correction, **M2c** with both. The M2 models are varying-coefficient GAMs `d_rel = s(h_rel) + s(h_rel)·ln(DBH)_c + s(h_rel)·ln(H)_c`, with a random intercept per tree. |
| 11 | **Compiled comparison of all taper models** (AIC, BIC, in-sample fit, cross-validation results). |

The end of the script contains supplementary material (recomputation of the Dagnelie volumes for birch with the `dagnelie` package, export of cleaned birch data).

**Main outputs**

```text
species_taper_models.rds         species curves (M0), list of GAMs
species_taper_size_models.rds    size-dependent models (M1, M2a, M2b, M2c)
species_taper_tables.rds         curve tables used by the assortment functions
species_taper_parameters.csv     fit statistics per species
species_taper_removed_trees.csv  trees left out of the species curves
profile_cleaning_QC.csv          cleaning summary per tree
species_taper_volumes.csv        volume of every tree
species_taper_assortments*.csv   volumes by diameter class
taper_size_effect_cv.csv         cross-validation of the taper variants
taper_models_comparison.csv      AIC and other descriptors of all models
taper_*.png                      diagnostic plots
```

---

### `03_DiameterValidation.R` – validation of the predicted diameters

Compares the diameters predicted by the species taper (M0) with the diameters measured on the felled trees.

- **Part A – diameters.** For each felled tree, the taper is evaluated at the heights of the destructive measurements, using `DBH = CBH / π` and `H_tot = HPC`. Accuracy (bias, RMSE in cm and %, R²) is reported per species, per relative-height (where along the stem does the taper go wrong?) and per tree (is a whole tree shifted up or down?).
- **Part B – volumes by diameter class.** The volume above, between and below diameter limits (default 20 cm and 7 cm) predicted by the taper is compared with the destructive volume computed from the measured profile (Smalian formula, with the threshold diameters interpolated along the stem).

**Outputs**

```text
diam_validation_by_species.csv    diam_validation_by_height.csv
diam_validation_by_tree.csv       diam_validation_points.csv
diam_*.png                        (profiles, 1:1 plot, error along the stem, tree-level bias)
```

`diam_validation_points.csv` is re-used by `04_SizeModelValidation.R`.

---

### `04_SizeModelValidation.R` – validation of all taper variants 

Tests all variants (M0, M1, M2a, M2b, M2c) on the **same** felled trees.

1. **Total volume.** For each species and variant: bias %, relative RMSE, R², slope of observed on predicted, log-ratio test, and a paired comparison with M0 (change in RMSE with paired-bootstrap CI, % of trees better predicted than with M0).
2. **Diameters.** Accuracy per species and variant, and error along the stem.

**Outputs**

```text
size_validation_volume_summary.csv   size_validation_volume_trees.csv
size_validation_diam_summary.csv     size_validation_diam_by_height.csv
size_validation_conditions.csv       size_*.png (plots)
```

---

## Using the volume functions

After running `02_Processing.R` (or loading the saved `.rds` objects):

```r
source("01_Functions.R")
species_mods <- readRDS("species_taper_models.rds")
taper_tables <- readRDS("species_taper_tables.rds")

# Diameter along the stem (cm)
predict_sp_diam(h_m = seq(0, 28, by = 2), DBH_cm = 35, Htot_m = 28,
                sp_mod = species_mods[["Hêtre"]])

# Total stem volume (m3)
predict_sp_volume(DBH_cm = 35, Htot_m = 28, sp_mod = species_mods[["Hêtre"]])

# Volume between two diameters (m3), read from the base upwards
predict_sp_volume_diam(35, 28, "Hêtre", d_start_cm = 20, d_end_cm = 7)

# Volume by diameter class: > 20 cm | 20-7 cm | < 7 cm | total
predict_sp_assortments(DBH_cm = 35, Htot_m = 28, Species = "Hêtre",
                       limits = c(20, 7))

# Same, with any taper variant (M0, M1, M2a, M2b, M2c)
SM <- readRDS("species_taper_size_models.rds")
predict_sp_assortments_variant("M2c", DBH_cm = 35, Htot_m = 28, Species = "Hêtre",
                               M0 = species_mods, SM = SM, limits = c(20, 7))
```

Things to know:

- `predict_sp_assortments()` is valid for M0 only (tables built per species); use `predict_sp_assortments_variant()` for the size-dependent variants.

---

## Required software

R, with the packages:

```r
tidyverse    # dplyr, tidyr, ggplot2, purrr, tibble
mgcv         # GAM / BAM
dagnelie     # Dagnelie tariff volumes (02_Processing.R, supplementary section)
```

Missing packages are installed automatically by `01_Functions.R`, except `dagnelie`, which is loaded in `02_Processing.R`.

---

## Reproducibility

- Local paths (`E:/Justin/...`) are defined in the **settings block at the top** of each script (`WD`, `DEST_FILE`, `DEST_DIAM_DIR`, ...). Adapt them before running.
- Recommended execution order: `02_Processing.R` → `03_DiameterValidation.R` → `04_SizeModelValidation.R` (`01_Functions.R` is sourced automatically).
- Random seeds are set where bootstrap or cross-validation is used.

---

## Licence

This code is made available under the **Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)** licence.

You are free to:

- **Share** — copy and redistribute the material in any medium or format;
- **Adapt** — remix, transform, and build upon the material;

provided that:

- appropriate credit is given;
- a link to the licence is provided;
- changes are indicated;
- the material is not used for commercial purposes.

**Commercial use is not permitted without prior permission from the copyright holder.**

For the complete licence terms, see: <https://creativecommons.org/licenses/by-nc/4.0/>

---

## Disclaimer

The code is provided for research purposes, without warranty. It was developed for a specific dataset (MLS scans of Belgian and Luxembourg forest plots) and may require adaptation for other scanners, species or forest types.

## Contact

*HolvoetJustin@gmail.com*
