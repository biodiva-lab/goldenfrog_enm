# =========================================================
# SCRIPT 10 - STATISTICAL ANALYSES AND SPATIAL BLOCK BOOTSTRAP
# =========================================================
rm(list = ls())
library(terra); library(sf); library(tidyverse); library(nlme); library(multcomp); library(tidytext)

path <- "." # Run from the project root
path_alg <- file.path(path, "04_algorithms_30")
path_ens <- file.path(path, "05_ensemble_30")
path_stats <- file.path(path, "10_stats_30")
path_bin <- file.path(path, "06_binary_30")
dir.create(path_stats, showWarnings = FALSE, recursive = TRUE)
path_boot <- file.path(path_stats, "Spatial_Bootstrap")
dir.create(path_boot, recursive = TRUE, showWarnings = FALSE)

# --- 1. FILTRO AUC ---
eval_files <- list.files(path_alg, pattern = "^evaluation_.*\\.csv$", full.names = TRUE, recursive = TRUE)
df_eval <- eval_files %>%
  map_df(~read_csv(.x, show_col_types = FALSE) %>% 
           mutate(scenario = str_extract(.x, "(correlative_acc\\d+|acc\\d+_(infected|noninfected))")))
valid_reps <- df_eval %>% filter(auc > 0.75) %>% dplyr::select(scenario, species, algorithm, replica)

# --- 2. IMPORTÂNCIA (ORDEM: 17 EM CIMA, 25 EMBAIXO | CORR -> NI -> I) ---
message(">>> Gerando Variable Importance...")
imp_files <- list.files(path_alg, pattern = "importance", full.names = TRUE, recursive = TRUE)
df_imp <- imp_files %>%
  map_df(function(f) {
    d <- read_csv(f, show_col_types = FALSE)
    scen <- str_extract(f, "(correlative_acc\\d+|acc\\d+_(infected|noninfected))")
    d$scenario <- scen
    d$model_group <- case_when(
      str_detect(scen, "correlative") ~ "Baseline",
      str_detect(scen, "noninfected") ~ "Non-infected",
      TRUE ~ "Infected"
    )
    return(d)
  }) %>%
  inner_join(valid_reps, by = c("scenario", "species", "algorithm", "replica"))

# DEFININDO A ORDEM DOS 6 QUADROS (17 EM CIMA, 25 EMBAIXO)
ordem_paineis <- c(
  "correlative_acc17", "acc17_noninfected", "acc17_infected", # Fila superior
  "correlative_acc25", "acc25_noninfected", "acc25_infected"  # Fila inferior
)

df_imp$scenario <- factor(df_imp$scenario, levels = ordem_paineis)
df_imp$model_group <- factor(df_imp$model_group, levels = c("Baseline", "Non-infected", "Infected"))
# Função para limpar nomes de variáveis
limpar_nomes <- function(x) {
  x <- gsub("raster_br_res30_wc2.0_bio_30s_", "Bio", x) # Bio01, Bio02...
  x <- gsub("wt_ACC17_Non.infected", "WT", x)
  x <- gsub("tsm_ACC17_Non.infected", "TSM", x)
  x <- gsub("wt_ACC17_Infected", "WT", x)
  x <- gsub("tsm_ACC17_Infected", "TSM", x)
  x <- gsub("wt_ACC25_Non.infected", "WT", x)
  x <- gsub("tsm_ACC25_Non.infected", "TSM", x)
  x <- gsub("wt_ACC25_Infected", "WT", x)
  x <- gsub("tsm_ACC25_Infected", "TSM", x)
  x <- gsub("ENB_ACC17_Non.infected", "ENB", x)
  x <- gsub("ENB_ACC17_Infected", "ENB", x)
  x <- gsub("ENB_ACC25_Non.infected", "ENB", x)
  x <- gsub("ENB_ACC25_Infected", "ENB", x)
  x <- gsub("ENB_Present", "ENB", x)
  
  return(x)
}

# Aplicar a limpeza
imp_summary <- df_imp %>%
  mutate(variable = limpar_nomes(as.character(variable))) %>%
  group_by(scenario, model_group, variable) %>%
  summarise(mean_imp = mean(importance, na.rm = TRUE), .groups = "drop") %>%
  mutate(variable = tidytext::reorder_within(variable, mean_imp, scenario))

fig_imp <- ggplot(imp_summary, aes(x = variable, y = mean_imp, fill = model_group)) +
  geom_bar(stat = "identity") +
  tidytext::scale_x_reordered() + 
  coord_flip() +
  facet_wrap(~scenario, scales = "free", ncol = 3) +
  scale_fill_manual(values = c("Baseline" = "#999999", "Non-infected" = "#1f78b4", "Infected" = "#d95f02")) +
  theme_bw(base_size = 14) + # Aumenta a fonte base para 14
  theme(
    axis.text = element_text(size = 12),       # Aumenta o texto dos eixos
    axis.title = element_text(size = 14, face = "bold"), # Aumenta o título dos eixos
    strip.text = element_text(size = 12, face = "bold"), # Aumenta o título dos facets (cenários)
    legend.text = element_text(size = 12),     # Aumenta o texto da legenda
    legend.title = element_text(size = 13)     # Aumenta o título da legenda
  ) +
  labs(x = "Predictors", y = "Importance (Mean AUC loss)", fill = "Model Type")

ggsave(file.path(path_stats, "Variable_Importance.png"), fig_imp, width = 16, height = 12)

# --- 3. FOREST PLOT  ---
message(">>> Gerando Forest Plot...")
ens_files <- list.files(path_ens, pattern = "\\.tif$", full.names = TRUE)

get_file <- function(files, acc, status, scenario) {
  
  if (status == "correlative") {
    
    pattern <- paste0(
      "(^|_)correlative_",
      acc, "_", scenario, "(_|\\.)"
    )
    
  } else {
    
    pattern <- paste0(
      "(^|_)", acc, "_", status, "_",
      scenario, "(_|\\.)"
    )
  }
  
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
  
  selected
}

set.seed(123)
all_res <- list()

for(ac in c("acc17", "acc25")){
  for(sce in c("present", "245", "585")){
    p_files <- c(get_file(ens_files, ac, "correlative", sce),
                 get_file(ens_files, ac, "noninfected", sce),
                 get_file(ens_files, ac, "infected", sce))
    s <- terra::rast(p_files)
    names(s) <- c("Baseline", "Mec_NonInf", "Mec_Inf")

    v <- terra::spatSample(s, 10000, na.rm = T) %>% mutate(p_id = row_number()) %>%
      pivot_longer(-p_id, names_to = "type", values_to = "val")
    v$type <- factor(v$type, levels = c("Baseline", "Mec_NonInf", "Mec_Inf"))
    
    mod <- lme(val ~ type, random = ~1|p_id, data = v, control = lmeControl(opt = "optim"))
    d_res <- summary(glht(mod, linfct = mcp(type = "Dunnett")))
    ci <- confint(d_res)$confint
    
    # INVERSÃO DO SINAL: Se Mec < Base, o resultado deve ser negativo
    all_res[[paste(ac, sce)]] <- data.frame(
      Comp = names(d_res$test$coefficients),
      Est = as.numeric(d_res$test$coefficients),
      L = as.numeric(ci[, "lwr"]),
      U = as.numeric(ci[, "upr"]),
      Acc = ac,
      Sce = sce,
      P_value = as.numeric(d_res$test$pvalues)
    )
  }
}

write_csv(bind_rows(all_res), file.path(path_stats, "LMM_Dunnett_Raw_Results.csv"))

df_forest <- bind_rows(all_res) %>%
  mutate(Status = factor(ifelse(str_detect(Comp, "Non"), "Non-Infected", "Infected"), levels = c("Non-Infected", "Infected")),
         Season = factor(ifelse(Acc == "acc17", "Wet Season (17°C)", "Dry Season (25°C)"), levels = c("Wet Season (17°C)", "Dry Season (25°C)")),
         Sce = factor(case_when(Sce=="present"~"Present", Sce=="245"~"SSP245", T~"SSP585"), levels = c("Present", "SSP245", "SSP585")))

fig_forest <- ggplot(df_forest, aes(x = Est, y = Sce, color = Status)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = L, xmax = U), height = 0.3, linewidth = 1, position = position_dodge(0.6)) +
  geom_point(size = 4, position = position_dodge(0.6)) + facet_grid(Season ~ .) +
  scale_color_manual(values = c("Non-Infected" = "#1f78b4", "Infected" = "#d95f02")) + 
  theme_bw() + labs(x = "Effect Size (Mechanistic - Baseline)")

ggsave(file.path(path_stats, "ForestPlot.png"), fig_forest, width = 11, height = 7)


# =========================================================
# 4. SPATIAL BLOCK BOOTSTRAP
# =========================================================
local({
set.seed(123)
# --- 2. CONFIGURATION ---

accs <- c("acc17", "acc25")
scenarios <- c("present", "245", "585")

block_sizes <- c(5, 10, 20, 30)
n_boot <- 5000

# Effect size classification
# Same descriptive categories used in Table 3

effect_class <- function(x) {
  
  case_when(
    abs(x) < 0.01 ~ "Negligible",
    abs(x) < 0.02 ~ "Slight",
    abs(x) <= 0.04 ~ "Moderate",
    TRUE ~ "Strong"
  )
}

# --- 4. OBJECTS TO STORE RESULTS ---

all_results <- list()
all_boot <- list()
all_blocks <- list()

# --- 5. MAIN ANALYSIS ---

for (ac in accs) {
  
  for (sce in scenarios) {
    
    message("\n>>> Processing: ", ac, " / ", sce)
    
    key <- paste(ac, sce, sep = "_")
    
    # --------------------------------------------------------
    # 5.1. LOAD FINAL ENSEMBLES
    # --------------------------------------------------------
    
    f_corr <- get_file(
      ens_files, ac, "correlative", sce
    )
    
    f_ni <- get_file(
      ens_files, ac, "noninfected", sce
    )
    
    f_i <- get_file(
      ens_files, ac, "infected", sce
    )
    
    message("Baseline: ", basename(f_corr))
    message("NI: ", basename(f_ni))
    message("I: ", basename(f_i))
    
    r_corr <- rast(f_corr)
    r_ni <- rast(f_ni)
    r_i <- rast(f_i)
    
    compareGeom(r_corr, r_ni, stopOnError = TRUE)
    compareGeom(r_corr, r_i, stopOnError = TRUE)
    
    if (!nzchar(crs(r_corr))) {
      stop("Raster CRS is missing: ", key)
    }
    
    s <- c(r_corr, r_ni, r_i)
    
    names(s) <- c(
      "Baseline",
      "Noninfected",
      "Infected"
    )
    
    v <- as.data.frame(
      s,
      xy = TRUE,
      cells = TRUE,
      na.rm = TRUE
    )
    
    if (nrow(v) == 0) {
      stop("No common valid cells: ", key)
    }
    
    message("Valid cells: ", nrow(v))
    
    # --------------------------------------------------------
    # 5.2. CALCULATE PAIRED CONTRASTS
    # --------------------------------------------------------
    
    v <- v %>%
      mutate(
        NI_Baseline = Noninfected - Baseline,
        I_Baseline = Infected - Baseline,
        NI_I = Noninfected - Infected
      )
    
    contrasts <- c(
      "NI_Baseline",
      "I_Baseline",
      "NI_I"
    )
    
    observed <- colMeans(
      v[, contrasts, drop = FALSE]
    )
    
    # --------------------------------------------------------
    # 5.3. PROJECT CELL COORDINATES TO METERS
    # --------------------------------------------------------
    
    # Equal-area projection centered on Panama.
    # Only coordinates are projected.
    # Suitability values are not resampled.
    
    pts <- vect(
      v[, c("x", "y")],
      geom = c("x", "y"),
      crs = crs(r_corr)
    )
    
    pts_m <- project(
      pts,
      paste(
        "+proj=laea",
        "+lat_0=8.5",
        "+lon_0=-80",
        "+datum=WGS84",
        "+units=m",
        "+no_defs"
      )
    )
    
    xy_m <- crds(pts_m)
    
    v$x_m <- xy_m[, 1]
    v$y_m <- xy_m[, 2]
    
    # --------------------------------------------------------
    # 5.4. SPATIAL BLOCK BOOTSTRAP
    # --------------------------------------------------------
    
    for (block_km in block_sizes) {
      
      message("  Block size: ", block_km, " km")
      
      block_m <- block_km * 1000
      
      # Fixed spatial grid origin
      
      v_blocks <- v %>%
        mutate(
          block_x = floor(x_m / block_m),
          block_y = floor(y_m / block_m),
          
          block_id = paste(
            block_x, block_y, sep = "_"
          )
        )
      
      # Summarise contrasts within each spatial block
      
      block_summary <- v_blocks %>%
        group_by(block_id) %>%
        summarise(
          N_cells = n(),
          
          NI_Baseline = sum(NI_Baseline),
          I_Baseline = sum(I_Baseline),
          NI_I = sum(NI_I),
          
          .groups = "drop"
        )
      
      n_blocks <- nrow(block_summary)
      
      message("  Number of blocks: ", n_blocks)
      
      if (n_blocks < 2) {
        warning("Insufficient blocks: ", key)
        next
      }
      
      if (n_blocks < 20) {
        warning(
          "Fewer than 20 blocks: ",
          key, " / ", block_km, " km"
        )
      }
      
      block_key <- paste(
        key, block_km, sep = "_"
      )
      
      all_blocks[[block_key]] <- tibble(
        Acc = ac,
        Scenario = sce,
        Block_km = block_km,
        N_blocks = n_blocks,
        N_cells = sum(block_summary$N_cells),
        Min_cells_per_block = min(block_summary$N_cells),
        Median_cells_per_block = median(block_summary$N_cells),
        Max_cells_per_block = max(block_summary$N_cells)
      )
      
      block_values <- as.matrix(
        block_summary[, contrasts, drop = FALSE]
      )
      
      block_counts <- block_summary$N_cells
      
      # ------------------------------------------------------
      # Resample entire blocks with replacement
      # ------------------------------------------------------
      
      boot_matrix <- replicate(n_boot, {
        
        sampled_blocks <- sample.int(
          n_blocks,
          size = n_blocks,
          replace = TRUE
        )
        
        colSums(
          block_values[
            sampled_blocks,
            ,
            drop = FALSE
          ]
        ) / sum(block_counts[sampled_blocks])
        
      })
      
      boot_matrix <- t(boot_matrix)
      
      colnames(boot_matrix) <- contrasts
      
      # ------------------------------------------------------
      # Bootstrap confidence intervals
      # ------------------------------------------------------
      
      for (contrast in contrasts) {
        
        boot_values <- boot_matrix[, contrast]
        
        ci <- quantile(
          boot_values,
          probs = c(0.025, 0.975),
          names = FALSE
        )
        
        estimate <- unname(observed[contrast])
        
        result_key <- paste(
          block_key, contrast, sep = "_"
        )
        
        all_results[[result_key]] <- tibble(
          Acc = ac,
          Scenario = sce,
          Contrast = contrast,
          
          Block_km = block_km,
          N_blocks = n_blocks,
          N_cells = nrow(v),
          N_boot = n_boot,
          
          Estimate = estimate,
          Bootstrap_mean = mean(boot_values),
          Bootstrap_SE = sd(boot_values),
          Bootstrap_bias = mean(boot_values) - estimate,
          
          Lower_CI = ci[1],
          Upper_CI = ci[2],
          
          CI_excludes_zero =
            ci[1] > 0 | ci[2] < 0,
          
          Direction = case_when(
            estimate > 0 ~ "Positive",
            estimate < 0 ~ "Negative",
            TRUE ~ "Zero"
          ),
          
          Effect_size = effect_class(estimate)
        )
        
        all_boot[[result_key]] <- tibble(
          Acc = ac,
          Scenario = sce,
          Contrast = contrast,
          Block_km = block_km,
          Replicate = seq_len(n_boot),
          Bootstrap_estimate = boot_values
        )
      }
    }
  }
}

# --- 6. EXPORT RESULTS ---

df_results <- bind_rows(all_results)

df_boot <- bind_rows(all_boot)

df_blocks <- bind_rows(all_blocks)

write_csv(
  df_results,
  file.path(path_boot, "Spatial_Bootstrap_Results.csv")
)

write_csv(
  df_boot,
  file.path(path_boot, "Spatial_Bootstrap_Replicates.csv")
)

write_csv(
  df_blocks,
  file.path(path_boot, "Spatial_Block_Diagnostics.csv")
)

# --- 7. ROBUSTNESS ACROSS BLOCK SIZES ---

df_robustness <- df_results %>%
  group_by(Acc, Scenario, Contrast) %>%
  summarise(
    Estimate = first(Estimate),
    
    N_block_sizes = n(),
    
    Min_blocks = min(N_blocks),
    
    Lowest_CI = min(Lower_CI),
    Highest_CI = max(Upper_CI),
    
    All_CI_exclude_zero = all(CI_excludes_zero),
    
    All_CI_positive = all(Lower_CI > 0),
    
    All_CI_negative = all(Upper_CI < 0),
    
    Effect_size = first(Effect_size),
    
    .groups = "drop"
  )

write_csv(
  df_robustness,
  file.path(path_boot, "Spatial_Bootstrap_Robustness.csv")
)

# --- 8. FIGURE: SPATIAL BOOTSTRAP CONTRASTS ---

df_plot <- df_results %>%
  mutate(
    Season = factor(
      Acc,
      levels = c("acc17", "acc25"),
      labels = c(
        "Wet season (17°C)",
        "Dry season (25°C)"
      )
    ),
    
    Climate = factor(
      Scenario,
      levels = c("present", "245", "585"),
      labels = c(
        "Historical",
        "SSP2-4.5",
        "SSP5-8.5"
      )
    ),
    
    Contrast = factor(
      Contrast,
      levels = c(
        "NI_Baseline",
        "I_Baseline",
        "NI_I"
      ),
      labels = c(
        "Non-infected - Baseline",
        "Infected - Baseline",
        "Non-infected - Infected"
      )
    ),
    
    Block_size = factor(
      Block_km,
      levels = block_sizes,
      labels = paste(block_sizes, "km")
    )
  )

pd <- position_dodge(width = 0.6)

fig_boot <- ggplot(
  df_plot,
  aes(
    x = Estimate,
    y = Contrast,
    color = Block_size
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +
  geom_errorbar(
    aes(
      xmin = Lower_CI,
      xmax = Upper_CI
    ),
    orientation = "y",
    width = 0.15,
    position = pd,
    linewidth = 0.7
  ) +
  geom_point(
    position = pd,
    size = 2.5
  ) +
  facet_grid(Season ~ Climate) +
  scale_color_manual(
    values = c(
      "5 km" = "#a6cee3",
      "10 km" = "#1f78b4",
      "20 km" = "#33a02c",
      "30 km" = "#6a3d9a"
    )
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(
      size = 12,
      face = "bold"
    ),
    legend.position = "bottom",
    axis.text.y = element_text(size = 11)
  ) +
  labs(
    x = "Mean difference in predicted suitability",
    y = NULL,
    color = "Spatial block size"
  )

ggsave(
  file.path(path_boot, "Figure_Spatial_Bootstrap.png"),
  fig_boot,
  width = 16,
  height = 8,
  dpi = 600
)

# --- 9. PRINT RESULTS ---

message("\n>>> SPATIAL BLOCK DIAGNOSTICS")

print(
  df_blocks,
  n = Inf,
  width = Inf
)

message("\n>>> ROBUSTNESS ACROSS BLOCK SIZES")

print(
  df_robustness,
  n = Inf,
  width = Inf
)

message("\n>>> SPATIAL BOOTSTRAP RESULTS")

print(
  df_results %>%
    dplyr::select(
      Acc,
      Scenario,
      Contrast,
      Block_km,
      Estimate,
      Lower_CI,
      Upper_CI,
      CI_excludes_zero
    ),
  n = Inf,
  width = Inf
)

print(fig_boot)

message("\n>>> ANALYSIS COMPLETED")
message("Results saved in: ", path_boot)
})

# =========================================================
# --- 5. ANÁLISE DE PROTEÇÃO (PAs - FIGURA 3) ---
# =========================================================
message(">>> Gerando Análise de PAs...")

# 1. Carregar UCs e Rasters Binários
ucs_sf <- st_read(file.path(path, "07_maps_30/pa_allpoints.gpkg"))
bin_files <- list.files(path_bin, pattern = "MAX_TSS\\.tif$", full.names = TRUE)

bin_files <- unlist(lapply(c("acc17", "acc25"), function(ac) {
  unlist(lapply(c("present", "245", "585"), function(sce) {
    vapply(c("correlative", "noninfected", "infected"),
           function(status) get_file(bin_files, ac, status, sce), character(1))
  }))
}), use.names = FALSE)

# 2. Extrair total de pixels válidos por UC (Denominador)
r_ref <- terra::rast(bin_files[1])
ucs_vect <- terra::project(terra::vect(ucs_sf), terra::crs(r_ref))
total_px <- terra::extract(r_ref, ucs_vect, fun = function(x) sum(!is.na(x)))

# 3. Extrair adequabilidade (Pixels = 1) para cada cenário
results_pa_list <- list()
for(f in bin_files) {
  r <- terra::rast(f)
  terra::compareGeom(r_ref, r, stopOnError = TRUE)
  valid <- terra::extract(r, ucs_vect, fun = function(x) sum(!is.na(x)))
  if (!all(valid[, 2] == total_px[, 2])) stop("Different valid-cell counts in PA raster: ", f)
  vals <- terra::extract(r, ucs_vect, fun = sum, na.rm = TRUE)
  results_pa_list[[basename(f)]] <- vals[, 2]
}

# 4. Organizar Dataframe e Calcular Porcentagem
df_pa_wide <- as.data.frame(results_pa_list)
df_pa_wide <- bind_cols(ucs_sf %>% st_drop_geometry() %>% dplyr::select(NOMBRE), df_pa_wide)

df_slope <- df_pa_wide %>%
  mutate(ID = row_number(), total_pixels_uc = total_px[, 2]) %>%
  pivot_longer(cols = starts_with("BIN_"), names_to = "layer", values_to = "suit_pixels") %>%
  mutate(
    perc = if_else(total_pixels_uc > 0, (suit_pixels / total_pixels_uc) * 100, NA_real_),
    # LINHAS (Rows): Wet season (17°C) em cima, Dry season (25°C) embaixo
    acclimation = factor(case_when(
      str_detect(layer, "acc17") ~ "Wet season (17°C)",
      str_detect(layer, "acc25") ~ "Dry season (25°C)"
    ), levels = c("Wet season (17°C)", "Dry season (25°C)")),
    # COLUNAS (Cols): Baseline -> Non-infected -> Infected
    model = factor(case_when(
      str_detect(layer, "correlative") ~ "Baseline", 
      str_detect(layer, "noninfected") ~ "Non-infected", 
      TRUE ~ "Infected"
    ), levels = c("Baseline", "Non-infected", "Infected")),
    # EIXO X: Present -> SSP245 -> SSP585
    scenario = factor(case_when(
      str_detect(layer, "present") ~ "Present", 
      str_detect(layer, "245") ~ "SSP245", 
      TRUE ~ "SSP585"
    ), levels = c("Present", "SSP245", "SSP585"))
  )

# 5. Salvar Dados Brutos
write_csv(df_slope, file.path(path_stats, "SlopePlot_data.csv"))

# 6. Gerar e Salvar Gráfico
fig_slope <- ggplot(filter(df_slope, total_pixels_uc > 0), aes(x = scenario, y = perc, group = NOMBRE, color = NOMBRE)) +
  geom_line(linewidth = 1, alpha = 0.7) + 
  geom_point(size = 2) + 
  facet_grid(acclimation ~ model) + # 17 em cima | Baseline na esquerda
  scale_color_viridis_d() + 
  theme_bw() + 
  labs(title = "Protected Areas Suitability Trends",
       x = "Climate Scenario", 
       y = "Suitable Habitat Area (%)",
       color = "Protected Area") +
  theme(legend.position = "bottom",
        strip.text = element_text(face = "bold", size = 10),
        axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(path_stats, "SlopePlot.png"), fig_slope, width = 12, height = 8, dpi = 300)
# =========================================================
# 6. GERAÇÃO DAS TABELAS DE RESUMO (CSV)
# =========================================================
message(">>> Salvando Tabelas de Resumo...")

# 1. TABELA DE IMPORTÂNCIA DAS VARIÁVEIS (Média por cenário)
# Esta tabela mostra qual variável "manda" em cada modelo
tab_importancia <- df_imp %>%
  group_by(scenario, model_group, variable) %>%
  summarise(
    Mean_Importance = mean(importance, na.rm = TRUE),
    SD_Importance = sd(importance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(scenario, desc(Mean_Importance))

write_csv(tab_importancia, file.path(path_stats, "Table_Variable_Importance_Full.csv"))

# 2. TABELA DO FOREST PLOT (LMM Results)
# Aqui estão os números para o seu texto: "Houve queda de X% na adequabilidade..."
tab_forest <- df_forest %>%
  dplyr::select(Season, Sce, Status, Effect_Size = Est, Lower_CI = L, Upper_CI = U) %>%
  mutate(across(where(is.numeric), ~round(., 4)))

write_csv(tab_forest, file.path(path_stats, "Table_LMM_ForestPlot_Results.csv"))

# 3. TABELA DE RESUMO DAS PAs (Média por categoria de proteção)
# Útil para dizer: "Parques Nacionais (Cat II) mantêm X% de área..."
tab_pa_summary <- df_slope %>%
  filter(total_pixels_uc > 0) %>%
  group_by(acclimation, model, scenario) %>%
  summarise(
    Mean_Suitability_Perc = mean(perc, na.rm = TRUE),
    Min_Suitability = min(perc, na.rm = TRUE),
    Max_Suitability = max(perc, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(tab_pa_summary, file.path(path_stats, "Table_ProtectedAreas_Summary.csv"))

message("✅ TABELAS SALVAS! Verifique a pasta 10_stats_30:")
message("- Table_Variable_Importance_Full.csv")
message("- Table_LMM_ForestPlot_Results.csv")
message("- Table_ProtectedAreas_Summary.csv")
