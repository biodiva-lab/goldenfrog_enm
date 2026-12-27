# Disease-mediated thermal limits in frogs
# Diele-Viegas et al.
# Script 08. Infection suitability and threshold sensitivity

rm(list = ls())

library(terra)
library(tidyverse)

# --- 1. PATHS ---

path <- "."  # Run from the project root

path_ens <- file.path(path, "05_ensemble_30")
path_bin <- file.path(path, "06_binary_30")
path_out <- file.path(path, "08_sensitivity_30")

dir.create(path_out, recursive = TRUE, showWarnings = FALSE)

path_diff <- file.path(path_out, "Continuous_Differences")
path_overlap <- file.path(path_out, "Threshold_Sensitivity")

dir.create(path_diff, showWarnings = FALSE)
dir.create(path_overlap, showWarnings = FALSE)

# --- 2. CONFIGURATION ---

accs <- c("acc17", "acc25")
scenarios <- c("present", "245", "585")

thresholds <- data.frame(
  acc = c("acc17", "acc25"),
  baseline = c(0.603, 0.493),
  noninfected = c(0.578, 0.475),
  infected = c(0.595, 0.532)
)

ens_files <- list.files(
  path_ens,
  pattern = "\\.tif$",
  full.names = TRUE
)

bin_files <- list.files(
  path_bin,
  pattern = "MAX_TSS\\.tif$",
  full.names = TRUE
)
# --- 3. AUXILIARY FUNCTIONS ---

# Select exactly one raster per treatment and scenario

get_file <- function(files, acc, status, scenario) {
  
  pattern <- paste0(
    "(^|_)", acc, "_", status, "_",
    scenario, "(_|\\.)"
  )
  
  selected <- files[
    grepl(pattern, basename(files), ignore.case = TRUE)
  ]
  
  if (length(selected) != 1) {
    stop(
      "Expected exactly one file for: ",
      acc, " / ", status, " / ", scenario,
      "\nFiles found: ", length(selected),
      "\n", paste(selected, collapse = "\n")
    )
  }
  
  return(selected)
}

# Percentage of cells satisfying a condition

pct <- function(x) {
  100 * sum(x, na.rm = TRUE) / sum(!is.na(x))
}

# Summary of continuous differences

summarise_diff <- function(x) {
  
  if (length(x) == 0) {
    return(tibble(
      N = 0,
      Mean = NA_real_,
      Median = NA_real_,
      SD = NA_real_,
      Q025 = NA_real_,
      Q975 = NA_real_,
      Min = NA_real_,
      Max = NA_real_
    ))
  }
  
  tibble(
    N = length(x),
    Mean = mean(x),
    Median = median(x),
    SD = sd(x),
    Q025 = unname(quantile(x, 0.025)),
    Q975 = unname(quantile(x, 0.975)),
    Min = min(x),
    Max = max(x)
  )
}

# Summary of binary overlap
# 0  = Neither
# 1  = Infected only
# 10 = Non-infected only
# 11 = Both

summarise_overlap <- function(ni, inf, area) {
  
  overlap <- ni * 10 + inf
  
  tibble(
    Class = c(
      "Neither",
      "Infected only",
      "Non-infected only",
      "Both"
    ),
    Code = c(0, 1, 10, 11),
    N_cells = sapply(
      c(0, 1, 10, 11),
      function(z) sum(overlap == z)
    ),
    Area_km2 = sapply(
      c(0, 1, 10, 11),
      function(z) sum(area[overlap == z])
    )
  ) %>%
    mutate(
      Percent_cells = 100 * N_cells / sum(N_cells),
      Percent_area = 100 * Area_km2 / sum(Area_km2),
      Percent_suitable_area = if_else(
        Code == 0 | sum(Area_km2[Code != 0]) == 0,
        NA_real_,
        100 * Area_km2 / sum(Area_km2[Code != 0])
      )
    )
}

# --- 4. OBJECTS TO STORE RESULTS ---

continuous_results <- list()
exclusive_results <- list()
threshold_results <- list()
validation_results <- list()

# --- 5. MAIN ANALYSIS ---

for (ac in accs) {
  
  th <- thresholds %>% filter(acc == ac)
  
  for (sce in scenarios) {
    
    message("\n>>> Processing: ", ac, " / ", sce)
    
    key <- paste(ac, sce, sep = "_")
    
    # --------------------------------------------------------
    # 5.1. LOAD CONTINUOUS AND BINARY RASTERS
    # --------------------------------------------------------
    
    f_ni <- get_file(ens_files, ac, "noninfected", sce)
    f_i  <- get_file(ens_files, ac, "infected", sce)
    
    f_bin_ni <- get_file(bin_files, ac, "noninfected", sce)
    f_bin_i  <- get_file(bin_files, ac, "infected", sce)
    
    message("NI: ", basename(f_ni))
    message("I:  ", basename(f_i))
    message("Binary NI: ", basename(f_bin_ni))
    message("Binary I:  ", basename(f_bin_i))
    
    r_ni <- rast(f_ni)
    r_i  <- rast(f_i)
    
    b_ni <- rast(f_bin_ni)
    b_i  <- rast(f_bin_i)
    
    # Check raster geometry
    
    compareGeom(r_ni, r_i, stopOnError = TRUE)
    compareGeom(r_ni, b_ni, stopOnError = TRUE)
    compareGeom(r_ni, b_i, stopOnError = TRUE)
    
    # Cell area in km2
    
    r_area <- cellSize(r_ni, unit = "km")
    
    # Common valid cells across all rasters
    
    s <- c(r_ni, r_i, b_ni, b_i, r_area)
    
    names(s) <- c(
      "NI", "I", "BIN_NI", "BIN_I", "Area_km2"
    )
    
    v <- as.data.frame(
      s,
      cells = TRUE,
      na.rm = TRUE
    )
    
    if (nrow(v) == 0) {
      stop("No common valid cells: ", key)
    }
    
    if (!all(v$BIN_NI %in% c(0, 1)) ||
        !all(v$BIN_I %in% c(0, 1))) {
      stop("Binary rasters contain unexpected values: ", key)
    }
    
    if (any(v$NI < -1e-6 | v$NI > 1 + 1e-6 |
            v$I < -1e-6 | v$I > 1 + 1e-6)) {
      stop("Continuous suitability outside [0,1]: ", key)
    }
    
    # --------------------------------------------------------
    # 5.2. CONTINUOUS SUITABILITY DIFFERENCES
    # --------------------------------------------------------
    
    v$Diff <- v$NI - v$I
    
    # Small tolerance to avoid floating-point artifacts
    
    tol <- 1e-8
    
    continuous_results[[key]] <- tibble(
      Acc = ac,
      Scenario = sce,
      N_cells = nrow(v),
      Total_area_km2 = sum(v$Area_km2),
      
      Mean_NI = mean(v$NI),
      Mean_I = mean(v$I),
      
      Mean_diff = mean(v$Diff),
      Median_diff = median(v$Diff),
      SD_diff = sd(v$Diff),
      
      Area_weighted_mean_diff = weighted.mean(
        v$Diff, v$Area_km2
      ),
      
      Q025_diff = unname(quantile(v$Diff, 0.025)),
      Q975_diff = unname(quantile(v$Diff, 0.975)),
      
      Min_diff = min(v$Diff),
      Max_diff = max(v$Diff),
      
      Pct_cells_NI_higher = pct(v$Diff > tol),
      Pct_cells_I_higher = pct(v$Diff < -tol),
      Pct_cells_equal = pct(abs(v$Diff) <= tol),
      
      Pct_area_NI_higher =
        100 * sum(v$Area_km2[v$Diff > tol]) /
        sum(v$Area_km2),
      
      Pct_area_I_higher =
        100 * sum(v$Area_km2[v$Diff < -tol]) /
        sum(v$Area_km2),
      
      Pct_area_equal =
        100 * sum(v$Area_km2[abs(v$Diff) <= tol]) /
        sum(v$Area_km2),
      
      Pct_cells_negligible = pct(abs(v$Diff) < 0.01),
      
      Pct_cells_slight = pct(
        abs(v$Diff) >= 0.01 & abs(v$Diff) < 0.02
      ),
      
      Pct_cells_moderate = pct(
        abs(v$Diff) >= 0.02 & abs(v$Diff) <= 0.04
      ),
      
      Pct_cells_strong = pct(abs(v$Diff) > 0.04)
    )
    
    # Export difference raster using common valid cells
    
    r_diff <- r_ni - r_i
    
    r_diff <- mask(r_diff, b_ni)
    r_diff <- mask(r_diff, b_i)
    
    writeRaster(
      r_diff,
      file.path(
        path_diff,
        paste0("DIFF_NI_minus_I_", key, ".tif")
      ),
      overwrite = TRUE
    )
    
    # --------------------------------------------------------
    # 5.3. CHECK ORIGINAL BINARY CLASSIFICATION
    # --------------------------------------------------------
    
    v$Overlap <- v$BIN_NI * 10 + v$BIN_I
    
    reconstructed_ni <- as.integer(
      v$NI >= th$noninfected
    )
    
    reconstructed_i <- as.integer(
      v$I >= th$infected
    )
    
    validation_results[[key]] <- tibble(
      Acc = ac,
      Scenario = sce,
      Threshold_NI = th$noninfected,
      Threshold_I = th$infected,
      
      Pct_agreement_NI = pct(
        reconstructed_ni == v$BIN_NI
      ),
      
      Pct_agreement_I = pct(
        reconstructed_i == v$BIN_I
      ),
      
      N_infected_only = sum(v$Overlap == 1),
      
      N_infected_only_I_higher = sum(
        v$Overlap == 1 & v$Diff < -tol
      ),
      
      N_infected_only_NI_higher = sum(
        v$Overlap == 1 & v$Diff > tol
      ),
      
      N_infected_only_equal = sum(
        v$Overlap == 1 & abs(v$Diff) <= tol
      )
    )
    
    # --------------------------------------------------------
    # 5.4. CONTINUOUS DIFFERENCES WITHIN OVERLAP CLASSES
    # --------------------------------------------------------
    
    classes <- c(
      "Neither",
      "Infected only",
      "Non-infected only",
      "Both"
    )
    
    codes <- c(0, 1, 10, 11)
    
    for (j in seq_along(codes)) {
      
      sub <- v[v$Overlap == codes[j], ]
      
      exclusive_results[[paste(key, codes[j])]] <-
        summarise_diff(sub$Diff) %>%
        mutate(
          Acc = ac,
          Scenario = sce,
          Class = classes[j],
          
          Area_km2 = sum(sub$Area_km2),
          
          Mean_NI = if (nrow(sub) > 0) {
            mean(sub$NI)
          } else {
            NA_real_
          },
          
          Mean_I = if (nrow(sub) > 0) {
            mean(sub$I)
          } else {
            NA_real_
          },
          
          Pct_NI_higher = if (nrow(sub) > 0) {
            pct(sub$Diff > tol)
          } else {
            NA_real_
          },
          
          Pct_I_higher = if (nrow(sub) > 0) {
            pct(sub$Diff < -tol)
          } else {
            NA_real_
          }
        ) %>%
        select(Acc, Scenario, Class, everything())
    }
    
    # --------------------------------------------------------
    # 5.5. ORIGINAL MODEL-SPECIFIC THRESHOLDS
    # --------------------------------------------------------
    
    threshold_results[[paste(key, "Original")]] <-
      summarise_overlap(
        v$BIN_NI,
        v$BIN_I,
        v$Area_km2
      ) %>%
      mutate(
        Acc = ac,
        Scenario = sce,
        Method = "Original model-specific",
        Threshold_NI = th$noninfected,
        Threshold_I = th$infected
      )
    
    # --------------------------------------------------------
    # 5.6. COMMON THRESHOLD SENSITIVITY
    # --------------------------------------------------------
    
    common_thresholds <- c(
      "Common NI threshold" = th$noninfected,
      "Common I threshold" = th$infected,
      "Common mean threshold" = mean(
        c(th$noninfected, th$infected)
      ),
      "Common 0.5 threshold" = 0.5,
      "Common baseline threshold" = th$baseline
    )
    
    for (method in names(common_thresholds)) {
      
      cutoff <- common_thresholds[[method]]
      
      ni_new <- as.integer(v$NI >= cutoff)
      i_new  <- as.integer(v$I >= cutoff)
      
      threshold_results[[paste(key, method)]] <-
        summarise_overlap(
          ni_new,
          i_new,
          v$Area_km2
        ) %>%
        mutate(
          Acc = ac,
          Scenario = sce,
          Method = method,
          Threshold_NI = cutoff,
          Threshold_I = cutoff
        )
      
      # Export overlap raster for each common threshold
      
      overlap_r <- (r_ni >= cutoff) * 10 +
        (r_i >= cutoff)
      
      overlap_r <- mask(overlap_r, b_ni)
      overlap_r <- mask(overlap_r, b_i)
      
      method_name <- gsub(" ", "_", method)
      
      writeRaster(
        overlap_r,
        file.path(
          path_overlap,
          paste0(
            "Overlap_", key, "_", method_name, ".tif"
          )
        ),
        overwrite = TRUE,
        datatype = "INT1U"
      )
    }
  }
}

# --- 6. EXPORT TABLES ---

df_continuous <- bind_rows(continuous_results)

df_exclusive <- bind_rows(exclusive_results)

df_threshold <- bind_rows(threshold_results) %>%
  select(
    Acc, Scenario, Method,
    Threshold_NI, Threshold_I,
    everything()
  )

df_validation <- bind_rows(validation_results)

write_csv(
  df_continuous,
  file.path(path_out, "Table_Continuous_Differences.csv")
)

write_csv(
  df_exclusive,
  file.path(path_out, "Table_Exclusive_Areas_Continuous.csv")
)

write_csv(
  df_threshold,
  file.path(path_out, "Table_Threshold_Sensitivity.csv")
)

write_csv(
  df_validation,
  file.path(path_out, "Table_Binary_Validation.csv")
)

# --- 7. FIGURE: THRESHOLD SENSITIVITY ---

df_plot <- df_threshold %>%
  filter(Class != "Neither") %>%
  mutate(
    Season = factor(
      Acc,
      levels = c("acc17", "acc25"),
      labels = c("Wet season (17°C)", "Dry season (25°C)")
    ),
    
    Climate = factor(
      Scenario,
      levels = c("present", "245", "585"),
      labels = c("Historical", "SSP2-4.5", "SSP5-8.5")
    ),
    
    Method = factor(
      Method,
      levels = c(
        "Original model-specific",
        "Common NI threshold",
        "Common I threshold",
        "Common mean threshold",
        "Common 0.5 threshold",
        "Common baseline threshold"
      )
    ),
    
    Class = factor(
      Class,
      levels = c(
        "Non-infected only",
        "Infected only",
        "Both"
      )
    )
  )

fig_threshold <- ggplot(
  df_plot,
  aes(
    x = Method,
    y = Percent_area,
    fill = Class
  )
) +
  geom_col() +
  facet_grid(Season ~ Climate) +
  scale_fill_manual(
    values = c(
      "Non-infected only" = "#1f78b4",
      "Infected only" = "#d95f02",
      "Both" = "#999999"
    )
  ) +
  theme_bw(base_size = 14) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 10
    ),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "bottom"
  ) +
  labs(
    x = NULL,
    y = "Percentage of study area",
    fill = "Suitability overlap"
  )

ggsave(
  file.path(path_out, "Figure_Threshold_Sensitivity.png"),
  fig_threshold,
  width = 17,
  height = 10,
  dpi = 600
)

# --- 8. PRINT MAIN RESULTS ---

message("\n>>> CONTINUOUS DIFFERENCES")

print(
  df_continuous %>%
    select(
      Acc,
      Scenario,
      Mean_NI,
      Mean_I,
      Mean_diff,
      Median_diff,
      Pct_area_NI_higher,
      Pct_area_I_higher
    ),
  width = Inf
)

message("\n>>> INFECTED-ONLY AREAS")

print(
  df_exclusive %>%
    filter(Class == "Infected only") %>%
    select(
      Acc,
      Scenario,
      N,
      Area_km2,
      Mean_NI,
      Mean_I,
      Mean,
      Median,
      Pct_I_higher
    ),
  width = Inf
)

message("\n>>> BINARY VALIDATION")

print(df_validation, width = Inf)

message("\n>>> THRESHOLD SENSITIVITY")

print(
  df_threshold %>%
    filter(Class == "Infected only") %>%
    select(
      Acc,
      Scenario,
      Method,
      Threshold_NI,
      Threshold_I,
      Area_km2,
      Percent_area,
      Percent_suitable_area
    ),
  n = Inf,
  width = Inf
)

print(fig_threshold)

message("\n>>> ANALYSIS COMPLETED")
message("Results saved in: ", path_out)