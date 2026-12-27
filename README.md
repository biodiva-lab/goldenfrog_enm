# Disease-mediated thermal limits in frogs

R scripts and computational workflows supporting the manuscript:

**Disease-mediated thermal suitability for an endangered amphibian in a warming tropical landscape**

**Authors:** Diele-Viegas et al.

## Overview

This repository integrates mechanistic ecophysiological modeling, microclimate simulations, and ecological niche modeling (ENM) to investigate how infection by *Batrachochytrium dendrobatidis* (Bd) and climate change influence predicted environmental suitability for the Panamanian golden frog (*Atelopus zeteki*).

The workflow compares correlative and hybrid ENMs incorporating experimentally derived physiological parameters for infected and non-infected individuals under two thermal acclimation scenarios (17°C and 25°C), representing cooler wet-season and warmer dry-season conditions, respectively.

Models are projected under historical climatic conditions and two future climate scenarios (SSP2-4.5 and SSP5-8.5).

## Workflow Pipeline

The computational pipeline consists of 11 sequential R scripts, from physiological simulations and environmental data preparation to spatial analyses, visualization, and statistical comparisons.

| Script | Description |
|---|---|
| `00_mechanistic_approach.R` | Microclimate and biophysical simulations, physiological parameterization, and spatial prediction of physiological variables. |
| `01_cropraster.R` | Preparation, cropping, and processing of environmental rasters. |
| `02_data cleaning.R` | Cleaning and preparation of species occurrence records. |
| `03_algorithms.R` | Calibration and projection of correlative and hybrid ecological niche models. |
| `04_evaluation_validation.R` | Model performance evaluation and validation. |
| `05_ensemble.R` | Generation of weighted ensemble suitability projections. |
| `06_binarization.R` | Conversion of continuous suitability predictions into binary maps using maximum TSS thresholds. |
| `07_difference_maps.R` | Spatial analyses of temporal suitability changes, correlative–hybrid model agreement, and seasonal overlap. |
| `08_Infection_Suitability_Sensitivity.R` | Continuous suitability comparisons between infected and non-infected models, binary classification validation, and threshold sensitivity analyses. |
| `09_Visualization.R` | Visualization of spatial predictions, temporal changes, infection-associated suitability differences, seasonal overlap, and correlative–hybrid agreement. |
| `10_Statistical_Analyses.R` | Variable importance, linear mixed-effects models, Dunnett contrasts, spatial block bootstrap, protected-area analyses, and statistical summaries. |

## Modeling Framework

The workflow compares three model formulations:

- **Correlative baseline:** models based exclusively on bioclimatic predictors.
- **Hybrid non-infected:** models incorporating bioclimatic predictors and physiological variables derived from non-infected individuals.
- **Hybrid infected:** models incorporating bioclimatic predictors and physiological variables derived from Bd-infected individuals.

Each model formulation is evaluated under two thermal acclimation treatments and three climatic scenarios.

### Ensemble Modeling

Individual model replicates are evaluated using the area under the receiver operating characteristic curve (AUC). Replicates with AUC ≥ 0.75 are eligible for inclusion in weighted ensembles.

The primary ensemble projections exclude MaxEnt from both correlative and hybrid models. MaxEnt predictions may be retained separately for sensitivity comparisons.

Continuous suitability predictions are subsequently converted into binary maps using model-specific maximum true skill statistic (TSS) thresholds.

### Suitability and Sensitivity Analyses

The workflow includes:

- Historical-to-future changes in predicted suitable habitat.
- Continuous suitability differences between infected and non-infected models.
- Sensitivity of binary classifications to alternative suitability thresholds.
- Spatial agreement between correlative and hybrid models.
- Seasonal overlap of predicted suitable habitat.
- Changes in predicted suitability within protected areas.

### Statistical Analyses

Differences between correlative and hybrid suitability predictions are evaluated using linear mixed-effects models and Dunnett contrasts.

To assess the robustness of suitability differences to spatial dependence, paired spatial block bootstrap analyses are conducted using four block sizes (5, 10, 20, and 30 km), with 5,000 bootstrap replicates per block size and contrast.

These comparisons quantify differences among model predictions rather than independently validating physiological mechanisms or population persistence.

## Prerequisites and Dependencies

The workflow requires R and the following packages.

### Mechanistic and Physiological Modeling

- `NicheMapR`
- `Mapinguari`
- `randomForest`
- `ranger`
- `mgcv`

### Spatial and Raster Data Processing

- `terra`
- `raster`
- `sf`
- `rnaturalearth`
- `landscapetools`

### Ecological Niche Modeling and Occurrence Processing

- `dismo`
- `maxnet`
- `kernlab`
- `biomod2`
- `CoordinateCleaner`
- `spocc`
- `spThin`
- `ENMeval`
- `wallace`

### Statistical Analysis and Data Processing

- `tidyverse`
- `dplyr`
- `magrittr`
- `nlme`
- `multcomp`
- `vegan`
- `psych`
- `pbapply`
- `parallel`

### Visualization

- `ggplot2`
- `ggspatial`
- `patchwork`
- `tidytext`
- `wesanderson`
- `grid`

Some earlier scripts may also require the legacy spatial packages `rgdal` and `rgeos`. Package availability and compatibility should be checked against the R environment used to reproduce the analyses.

## Execution Guidelines

1. **Prepare the input data:** Obtain the occurrence records, physiological parameters, climatic rasters, and geographic datasets required by the scripts.

2. **Configure the working directory:** Update the base path and input file locations at the beginning of each script to match your local directory structure.

3. **Run the scripts sequentially:** Execute scripts `00` to `10` in numerical order, as subsequent analyses depend on outputs generated during previous steps.

4. **Maintain consistent raster geometry:** All spatial comparisons require rasters with compatible extents, coordinate reference systems, resolutions, and grid alignment.

5. **Separate alternative ensemble configurations:** Keep the primary ensemble projections and optional MaxEnt-inclusive projections in separate directories to avoid duplicated or ambiguous file selection.

6. **Check intermediate outputs:** Verify physiological layers, evaluation metrics, ensemble predictions, and binary classifications before proceeding to spatial and statistical analyses.

## Expected Directory Structure

The working directory should follow the organizational structure below. The suffix `_30` refers to the spatial resolution of 30 arc-seconds.

```text
amphibian_data/
├── 00_var_30_nichemapr/          # Physiologically derived raster inputs
├── 02_occ/                     # Occurrence records
├── 03_var_30/                  # Environmental and physiological predictors
├── 04_algorithms_30/           # Individual predictions and evaluations
├── 05_ensemble_30/             # Continuous ensemble projections
├── 06_binary_30/               # Maximum-TSS binary maps
├── 07_maps_30/                 # Geographic reference layers
├── 07_spatial_analysis_30/
│   ├── Figure3_Temporal/
│   ├── Figures3_Deviation/
│   └── Figure5_Seasonaloverlap/
├── 08_sensitivity_30/
│   ├── Continuous_Differences/
│   └── Threshold_Sensitivity/
├── 10_stats_30/
│   └── Spatial_Bootstrap/
├── Panama PAs/                  # Protected-area geographic data
└── selected UCs Panama.gpkg     # Selected protected areas
```

## Main Outputs

| Output | Description |
|---|---|
| Figure 2 | Contrasts between correlative and hybrid suitability predictions. |
| Figure 3 | Temporal changes in predicted suitable habitat. |
| Figure 4 | Continuous suitability differences between non-infected and infected models. |
| Figure 5 | Seasonal overlap of predicted suitable habitat. |
| Figure 6 | Predicted suitability within selected protected areas. |
| Figure S1A | Continuous suitability projections excluding MaxEnt. |
| Figure S2 | Predictor importance across model formulations and acclimation treatments. |
| Figure S3 | Spatial agreement between correlative and hybrid models. |
| Figure S4 | Sensitivity of binary suitability classifications to alternative thresholds. |
| Figure S5 | Robustness of suitability contrasts across spatial block sizes. |

Additional outputs include GeoTIFF rasters, model evaluation tables, continuous suitability summaries, protected-area summaries, bootstrap confidence intervals, and diagnostic tables.

## Reproducibility

The scripts provided here correspond to the analytical workflow developed for the revised manuscript. Input data and intermediate outputs are required to reproduce the complete analysis.

The availability of supporting datasets is described in the manuscript's Data Availability Statement.

## Citation

Diele-Viegas et al. Disease-mediated thermal suitability for an endangered amphibian in a warming tropical landscape.
