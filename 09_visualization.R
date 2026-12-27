# Disease-mediated thermal limits in frogs
# Diele-Viegas et al.
# Script 09. Visualization of Figures 3, 4, 5 and S3

rm(list = ls())

library(terra)
library(tidyverse)
library(sf)
library(ggspatial)
library(patchwork)
library(grid)

# =========================================================
# 1. PATH CONFIGURATIONS
# =========================================================

path <- "."  # Run from the project root

path_fig2 <- file.path(
  path,
  "07_spatial_analysis_30/Figure3_Temporal"
)

path_figY <- file.path(
  path,
  "07_spatial_analysis_30/Figure5_Seasonaloverlap"
)

path_figX <- file.path(path, "07_spatial_analysis_30/Figures3_Deviation")

path_fig4 <- file.path(path, "08_sensitivity_30")
path_diff <- file.path(path_fig4, "Continuous_Differences")

accs <- c("acc17", "acc25")
futures <- c("245", "585")
modelos <- c("correlative", "noninfected", "infected")
scenarios_all <- c("present", futures)

# =========================================================
# 2. GEOGRAPHIC DATA
# =========================================================

panama <- st_read(
  file.path(path, "07_maps_30/panama shape.gpkg"),
  quiet = TRUE
)

pa_all <- st_read(
  file.path(path, "Panama PAs/Protected_Areas_2022.shp"),
  quiet = TRUE
)

pa_selected <- st_read(
  file.path(path, "selected UCs Panama.gpkg"),
  quiet = TRUE
)

occ <- readr::read_csv(
  file.path(path, "02_occ/coord_atelopus_clean.csv"),
  show_col_types = FALSE
)

panama <- st_transform(st_make_valid(panama), 4326)
pa_all <- st_transform(st_make_valid(pa_all), 4326)
pa_selected <- st_transform(st_make_valid(pa_selected), 4326)

names(occ) <- tolower(names(occ))

lon_col <- intersect(
  c("longitude", "lon", "long", "decimallongitude", "x"),
  names(occ)
)

lat_col <- intersect(
  c("latitude", "lat", "decimallatitude", "y"),
  names(occ)
)

if(length(lon_col) == 0 || length(lat_col) == 0) {
  stop("Check occurrence coordinate column names.")
}

occ_sf <- st_as_sf(
  occ,
  coords = c(lon_col[1], lat_col[1]),
  crs = 4326,
  remove = FALSE
)

# =========================================================
# 3. SHARED VISUAL IDENTITY
# =========================================================

x_limits <- c(-81.9, -79.2)
y_limits <- c(7.7, 9.7)

map_extent <- st_bbox(
  c(
    xmin = x_limits[1],
    ymin = y_limits[1],
    xmax = x_limits[2],
    ymax = y_limits[2]
  ),
  crs = st_crs(4326)
)

extent_sf <- st_as_sfc(map_extent)

col_land <- "#E8E5DF"
col_ocean <- "#F0F5F7"
col_border <- "#9C9C96"
col_text <- "#263238"
col_overlap <- "#175D83"

change_colors <- c(
  "Loss" = "#C45A32",
  "Gain" = "#2878A8",
  "Stable" = "#417B68"
)

model_labels <- c(
  "Corr" = "Correlative",
  "NI" = "Non-infected",
  "I" = "Infected",
  "correlative" = "Correlative",
  "noninfected" = "Non-infected",
  "infected" = "Infected"
)

scenario_labels <- c(
  "present" = "Historical",
  "245" = "SSP2-4.5",
  "585" = "SSP5-8.5"
)

season_labels <- c(
  "acc17" = "Wet season (ACC17)",
  "acc25" = "Dry season (ACC25)"
)

map_theme <- theme_void(
  base_size = 11,
  base_family = "sans"
) +
  theme(
    panel.background = element_rect(
      fill = col_ocean,
      color = NA
    ),
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    plot.title = element_text(
      size = 11,
      face = "bold",
      color = col_text,
      hjust = 0,
      margin = margin(b = 3)
    ),
    plot.subtitle = element_text(
      size = 9,
      color = "#607078",
      margin = margin(b = 5)
    ),
    plot.margin = margin(4, 4, 4, 4),
    legend.position = "none"
  )

map_coord <- coord_sf(
  crs = st_crs(4326),
  default_crs = st_crs(4326),
  xlim = x_limits,
  ylim = y_limits,
  expand = FALSE,
  datum = NA
)

# =========================================================
# 4. SHARED FUNCTIONS
# =========================================================

read_map_raster <- function(filename, valid_values) {
  
  if(!file.exists(filename)) {
    stop("File not found: ", filename)
  }
  
  r <- terra::rast(filename)
  
  if(terra::nlyr(r) != 1) {
    stop("Expected a single-layer raster: ", filename)
  }
  
  vals <- terra::values(r, mat = FALSE)
  
  if(any(!is.na(vals) & !vals %in% valid_values)) {
    stop("Unexpected raster values: ", filename)
  }
  
  return(r)
}

# Prepare raster for visualization only

raster_to_df <- function(r) {
  
  if(!terra::same.crs(r, "EPSG:4326")) {
    r <- terra::project(
      r,
      "EPSG:4326",
      method = "near"
    )
  }
  
  names(r) <- "value"
  
  d <- as.data.frame(
    r,
    xy = TRUE,
    na.rm = TRUE
  )
  
  # Preserve original cell dimensions for plotting
  d$cell_width <- terra::res(r)[1]
  d$cell_height <- terra::res(r)[2]
  
  return(d)
}

# Calculate actual cell area in km2
# Calculations use the original raster

calculate_area <- function(r, classes) {
  
  area_raster <- terra::cellSize(
    r,
    unit = "km",
    mask = TRUE
  )
  
  names(r) <- "value"
  names(area_raster) <- "area_km2"
  
  d <- as.data.frame(
    c(r, area_raster),
    na.rm = TRUE
  )
  
  out <- d %>%
    group_by(value) %>%
    summarise(
      area_km2 = sum(area_km2),
      .groups = "drop"
    )
  
  tibble(value = classes) %>%
    left_join(out, by = "value") %>%
    mutate(
      area_km2 = replace_na(area_km2, 0)
    )
}

# Format area values

format_area <- function(x) {
  
  if(x > 0 && x < 1) {
    return("<1")
  }
  
  formatC(
    x,
    format = "f",
    digits = 0,
    big.mark = ","
  )
}

# Base geographic map

base_map <- function() {
  
  ggplot() +
    geom_sf(
      data = panama,
      fill = col_land,
      color = col_border,
      linewidth = 0.15
    )
}

# Section heading

section_heading <- function(label) {
  
  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0.55,
      label = label,
      hjust = 0,
      fontface = "bold",
      size = 4.5,
      color = col_text
    ) +
    annotate(
      "segment",
      x = 0,
      xend = 1,
      y = 0.05,
      yend = 0.05,
      linewidth = 0.4,
      color = "#BFC9CC"
    ) +
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, 1),
      expand = FALSE
    ) +
    theme_void() +
    theme(
      plot.margin = margin(2, 5, 2, 5)
    )
}

# =========================================================
# 5. LOCATION MAP
# =========================================================

fig_location <- ggplot() +
  
  geom_sf(
    data = panama,
    fill = col_land,
    color = col_border,
    linewidth = 0.2
  ) +
  
  geom_sf(
    data = extent_sf,
    fill = NA,
    color = col_text,
    linewidth = 0.6
  ) +
  
  annotation_north_arrow(
    location = "tr",
    which_north = "true",
    height = unit(0.55, "cm"),
    width = unit(0.55, "cm"),
    style = north_arrow_minimal
  ) +
  
  annotation_scale(
    location = "bl",
    width_hint = 0.25,
    text_cex = 0.55,
    line_width = 0.3
  ) +
  
  coord_sf(
    crs = st_crs(4326),
    datum = NA
  ) +
  
  labs(title = "Study region") +
  
  theme_void(base_size = 9) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 9,
      color = col_text
    ),
    plot.margin = margin(3, 5, 3, 5)
  )

# =========================================================
# 6. FIGURE 3: TEMPORAL DYNAMICS
# =========================================================

message("\n>>> Generating Figure 3...")

temporal_summary <- list()

plot_temporal <- function(ac, sce, mod, panel_letter) {
  
  filename <- file.path(
    path_fig2,
    paste0(
      "FIG2_Temporal_",
      mod, "_", ac, "_", sce, ".tif"
    )
  )
  
  r <- read_map_raster(
    filename,
    valid_values = c(0, 1, 10, 11)
  )
  
  # Calculate area for each transition class
  
  areas <- calculate_area(
    r,
    classes = c(1, 10, 11)
  ) %>%
    mutate(
      change = factor(
        case_when(
          value == 1 ~ "Loss",
          value == 10 ~ "Gain",
          value == 11 ~ "Stable"
        ),
        levels = c("Loss", "Stable", "Gain")
      ),
      total_area = sum(area_km2),
      proportion = if_else(
        total_area > 0,
        area_km2 / total_area,
        0
      ),
      acclimation = ac,
      scenario = sce,
      model = mod
    )
  
  temporal_summary[[
    paste(ac, sce, mod, sep = "_")
  ]] <<- areas
  
  # Raster data for plotting
  
  d <- raster_to_df(r) %>%
    filter(value != 0) %>%
    mutate(
      change = factor(
        case_when(
          value == 1 ~ "Loss",
          value == 10 ~ "Gain",
          value == 11 ~ "Stable"
        ),
        levels = c("Loss", "Stable", "Gain")
      )
    )
  
  # Main map
  
  p_map <- base_map() +
    
    geom_tile(
      data = d,
      aes(
        x = x,
        y = y,
        fill = change,
        width = cell_width,
        height = cell_height
      )
    ) +
    
    scale_fill_manual(
      values = change_colors,
      drop = FALSE
    ) +
    
    map_coord +
    
    labs(
      title = paste0(
        "(", panel_letter, ") ",
        unname(model_labels[mod])
      ),
      subtitle = unname(scenario_labels[sce])
    ) +
    
    map_theme
  
  # Proportional area bar
  # Denominator: suitable in at least one period
  
  bar_data <- areas %>%
    arrange(change) %>%
    mutate(
      xmax = cumsum(proportion),
      xmin = xmax - proportion,
      midpoint = (xmin + xmax) / 2,
      label = if_else(
        proportion >= 0.12,
        paste0(round(proportion * 100), "%"),
        ""
      )
    )
  
  p_bar <- ggplot(bar_data) +
    
    geom_rect(
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = 0,
        ymax = 1,
        fill = change
      )
    ) +
    
    geom_text(
      aes(
        x = midpoint,
        y = 0.5,
        label = label
      ),
      color = "white",
      size = 2.6,
      fontface = "bold"
    ) +
    
    scale_fill_manual(
      values = change_colors
    ) +
    
    coord_cartesian(
      xlim = c(0, 1),
      ylim = c(0, 1),
      expand = FALSE
    ) +
    
    theme_void() +
    
    theme(
      legend.position = "none",
      plot.margin = margin(0, 4, 2, 4)
    )
  
  # Combine map and proportional bar
  
  (p_map / p_bar) +
    plot_layout(
      heights = c(1, 0.09)
    )
}

# =========================================================
# 7. ASSEMBLE FIGURE 3
# =========================================================

models_fig3 <- c("Corr", "NI", "I")

combinations_fig3 <- expand_grid(
  acclimation = accs,
  scenario = futures,
  model = models_fig3
)

panels_fig3 <- map(
  seq_len(nrow(combinations_fig3)),
  function(i) {
    
    plot_temporal(
      ac = combinations_fig3$acclimation[i],
      sce = combinations_fig3$scenario[i],
      mod = combinations_fig3$model[i],
      panel_letter = letters[i]
    )
  }
)

wet_grid <- wrap_plots(
  panels_fig3[1:6],
  ncol = 3,
  byrow = TRUE
)

dry_grid <- wrap_plots(
  panels_fig3[7:12],
  ncol = 3,
  byrow = TRUE
)

# Custom legend

legend_temporal_data <- tibble(
  x = c(0, 1, 2),
  change = c("Loss", "Stable", "Gain")
)

legend_temporal <- ggplot(
  legend_temporal_data
) +
  
  geom_tile(
    aes(x = x, y = 0.65, fill = change),
    width = 0.25,
    height = 0.25
  ) +
  
  geom_text(
    aes(
      x = x + 0.2,
      y = 0.65,
      label = change
    ),
    hjust = 0,
    size = 3.4,
    color = col_text
  ) +
  
  annotate(
    "text",
    x = -0.12,
    y = 0.15,
    label = paste(
      "Bars show each transition class as a percentage of the",
      "area suitable in at least one period."
    ),
    hjust = 0,
    size = 2.7,
    color = "#607078"
  ) +
  
  scale_fill_manual(
    values = change_colors
  ) +
  
  coord_cartesian(
    xlim = c(-0.2, 3),
    ylim = c(0, 1),
    expand = FALSE
  ) +
  
  theme_void() +
  
  theme(
    legend.position = "none"
  )

footer_fig3 <- (
  legend_temporal | fig_location
) +
  plot_layout(
    widths = c(2, 1)
  )

fig3 <- (
  section_heading("Wet season (ACC17)") /
    wet_grid /
    section_heading("Dry season (ACC25)") /
    dry_grid /
    footer_fig3
) +
  plot_layout(
    heights = c(
      0.25,
      3,
      0.25,
      3,
      0.85
    )
  ) &
  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )

print(fig3)

write_csv(
  bind_rows(temporal_summary),
  file.path(
    path_fig2,
    "Figure_3_Area_Summary.csv"
  )
)

# =========================================================
# 8. FIGURE 4: CONTINUOUS SUITABILITY DIFFERENCES (NI - I)
# =========================================================

message("\n>>> Generating Figure 4...")

combinations_fig4 <- expand_grid(
  acclimation = accs,
  scenario = scenarios_all
)

# Read the continuous difference rasters exported by Script 08.
# Zero is a valid difference; only NA cells are excluded.
rasters_fig4 <- map(seq_len(nrow(combinations_fig4)), function(i) {
  ac <- combinations_fig4$acclimation[i]
  sce <- combinations_fig4$scenario[i]
  filename <- file.path(
    path_diff, paste0("DIFF_NI_minus_I_", ac, "_", sce, ".tif")
  )
  if (!file.exists(filename)) stop("Run Script 08 first. Missing: ", filename)
  r <- terra::rast(filename)
  if (terra::nlyr(r) != 1) stop("Expected a single-layer raster: ", filename)
  vals <- terra::values(r, mat = FALSE)
  if (!any(is.finite(vals)) ||
      any(!is.na(vals) & (!is.finite(vals) | abs(vals) > 1 + 1e-6))) {
    stop("Invalid continuous differences: ", filename)
  }
  r
})

# Use the full original raster range, not the displayed map extent.
max_abs <- max(map_dbl(rasters_fig4, function(r) {
  max(abs(terra::values(r, mat = FALSE)), na.rm = TRUE)
}))
if (max_abs == 0) max_abs <- 1e-8

scale_difference <- scale_fill_gradient2(
  low = "#A83208",
  mid = "#FFFFFF",
  high = "#084A80",
  midpoint = 0,
  limits = c(-max_abs, max_abs),
  name = "Suitability difference (NI - I)",
  guide = guide_colorbar(
    direction = "horizontal",
    barwidth = unit(7, "cm"),
    barheight = unit(0.35, "cm"),
    title.position = "top",
    title.hjust = 0.5
  )
)

panels_fig4 <- map(seq_along(rasters_fig4), function(i) {
  d <- raster_to_df(rasters_fig4[[i]])
  base_map() +
    geom_tile(
      data = d,
      aes(x = x, y = y, fill = value,
          width = cell_width, height = cell_height)
    ) +
    scale_difference +
    map_coord +
    labs(title = paste0("(", letters[i], ") ",
                        unname(scenario_labels[combinations_fig4$scenario[i]]))) +
    map_theme
})

# Extract one common legend from a panel with the shared scale.
legend_source_fig4 <- panels_fig4[[1]] +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9))
legend_gtable_fig4 <- ggplotGrob(legend_source_fig4)
legend_idx_fig4 <- which(legend_gtable_fig4$layout$name %in%
                           c("guide-box-bottom", "guide-box"))
if (length(legend_idx_fig4) != 1) stop("Could not extract Figure 4 legend.")
legend_fig4 <- wrap_elements(full = legend_gtable_fig4$grobs[[legend_idx_fig4]])

legend_note_fig4 <- ggplot() +
  annotate("text", x = 0.5, y = 0.5,
           label = "Orange: higher suitability for infected individuals\nBlue: higher suitability for non-infected individuals",
           size = 3, color = col_text, lineheight = 1.1) +
  xlim(0, 1) + ylim(0, 1) + theme_void()

footer_fig4 <- ((legend_fig4 / legend_note_fig4) | fig_location) +
  plot_layout(widths = c(2, 1))

fig4 <- (
  section_heading(unname(season_labels["acc17"])) /
    wrap_plots(panels_fig4[1:3], ncol = 3) /
    section_heading(unname(season_labels["acc25"])) /
    wrap_plots(panels_fig4[4:6], ncol = 3) /
    footer_fig4
) +
  plot_layout(heights = c(0.22, 2.1, 0.22, 2.1, 0.85)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

print(fig4)

# =========================================================
# 9. FIGURE 5: SEASONAL OVERLAP
# =========================================================

message("\n>>> Generating Figure 5...")

overlap_summary <- list()

plot_overlap <- function(mod, sce, panel_letter) {
  
  filename <- file.path(
    path_figY,
    paste0(
      "Seasonal_Overlap_",
      mod, "_", sce, ".tif"
    )
  )
  
  r <- read_map_raster(
    filename,
    valid_values = c(0, 1)
  )
  
  # Area suitable in both seasons
  
  areas <- calculate_area(
    r,
    classes = c(0, 1)
  )
  
  overlap_km2 <- areas$area_km2[
    areas$value == 1
  ]
  
  total_km2 <- sum(areas$area_km2)
  
  overlap_pct <- if(total_km2 > 0) {
    overlap_km2 / total_km2 * 100
  } else {
    NA_real_
  }
  
  overlap_summary[[
    paste(mod, sce, sep = "_")
  ]] <<- tibble(
    model = mod,
    scenario = sce,
    overlap_km2 = overlap_km2,
    total_km2 = total_km2,
    overlap_pct = overlap_pct
  )
  
  d <- raster_to_df(r) %>%
    filter(value == 1)
  
  # Map
  
  p <- base_map() +
    
    geom_tile(
      data = d,
      aes(
        x = x,
        y = y,
        width = cell_width,
        height = cell_height
      ),
      fill = col_overlap
    ) +
    
    geom_sf(
      data = pa_all,
      fill = NA,
      color = "white",
      linewidth = 0.15
    ) +
    
    geom_sf(
      data = pa_selected,
      fill = NA,
      color = "#747D80",
      linewidth = 0.25
    ) +
    
    geom_sf(
      data = occ_sf,
      shape = 21,
      fill = "white",
      color = col_text,
      size = 0.7,
      stroke = 0.2
    ) +
    
    map_coord +
    
    labs(
      title = paste0(
        "(", panel_letter, ") ",
        unname(scenario_labels[sce])
      ),
      subtitle = paste0(
        format_area(overlap_km2),
        " km² suitable in both seasons"
      )
    ) +
    
    map_theme
  
  return(p)
}

# =========================================================
# 10. ASSEMBLE FIGURE 5
# =========================================================

combinations_fig5 <- expand_grid(
  model = modelos,
  scenario = scenarios_all
)

panels_fig5 <- map(
  seq_len(nrow(combinations_fig5)),
  function(i) {
    
    plot_overlap(
      mod = combinations_fig5$model[i],
      sce = combinations_fig5$scenario[i],
      panel_letter = letters[i]
    )
  }
)

# Each model occupies one horizontal section

row_corr <- wrap_plots(
  panels_fig5[1:3],
  ncol = 3
)

row_ni <- wrap_plots(
  panels_fig5[4:6],
  ncol = 3
)

row_i <- wrap_plots(
  panels_fig5[7:9],
  ncol = 3
)

# Custom legend

legend_overlap <- ggplot() +
  
  annotate(
    "rect",
    xmin = 0,
    xmax = 0.15,
    ymin = 0.77,
    ymax = 0.93,
    fill = col_overlap
  ) +
  
  annotate(
    "text",
    x = 0.22,
    y = 0.85,
    label = "Suitable in both seasons",
    hjust = 0,
    size = 3.4,
    color = col_text
  ) +
  
  annotate(
    "point",
    x = 0.075,
    y = 0.60,
    shape = 21,
    fill = "white",
    color = col_text,
    size = 2
  ) +
  
  annotate(
    "text",
    x = 0.22,
    y = 0.60,
    label = "Occurrence records",
    hjust = 0,
    size = 3,
    color = col_text
  ) +
  
  annotate(
    "rect",
    xmin = 0,
    xmax = 0.15,
    ymin = 0.27,
    ymax = 0.43,
    fill = col_land,
    color = "white",
    linewidth = 0.4
  ) +
  
  annotate(
    "text",
    x = 0.22,
    y = 0.35,
    label = "Protected areas",
    hjust = 0,
    size = 3,
    color = col_text
  ) +
  
  annotate(
    "rect",
    xmin = 0,
    xmax = 0.15,
    ymin = 0.02,
    ymax = 0.18,
    fill = NA,
    color = "#747D80",
    linewidth = 0.4
  ) +
  
  annotate(
    "text",
    x = 0.22,
    y = 0.10,
    label = "Selected protected areas",
    hjust = 0,
    size = 3,
    color = col_text
  ) +
  
  coord_cartesian(
    xlim = c(-0.05, 2),
    ylim = c(0, 1),
    expand = FALSE
  ) +
  
  theme_void()

footer_fig5 <- (
  legend_overlap | fig_location
) +
  plot_layout(
    widths = c(2, 1)
  )

fig5 <- (
  section_heading("Correlative") /
    row_corr /
    section_heading("Non-infected") /
    row_ni /
    section_heading("Infected") /
    row_i /
    footer_fig5
) +
  plot_layout(
    heights = c(
      0.22, 1.6,
      0.22, 1.6,
      0.22, 1.6,
      0.85
    )
  ) &
  theme(
    plot.background = element_rect(
      fill = "white",
      color = NA
    )
  )

print(fig5)

write_csv(
  bind_rows(overlap_summary),
  file.path(
    path_figY,
    "Figure_5_Area_Summary.csv"
  )
)

# =========================================================
# 11. FIGURE S3: BASELINE AND HYBRID AGREEMENT
# =========================================================

message("\n>>> Generating Figure S3...")

agreement_colors <- c(
  "Baseline only" = "#79529B",
  "Both models" = "#417B68",
  "Hybrid only" = "#D76B99"
)

plot_agreement <- function(ac, sce, mod, panel_letter) {
  filename <- file.path(path_figX, paste0(
    "FIGX_corr-phys_", mod, "_", ac, "_", sce, ".tif"
  ))
  r <- read_map_raster(filename, valid_values = c(0, 1, 10, 11))
  d <- raster_to_df(r) %>%
    filter(value != 0) %>%
    mutate(agreement = factor(case_when(
      value == 10 ~ "Baseline only",
      value == 11 ~ "Both models",
      value == 1 ~ "Hybrid only"
    ), levels = names(agreement_colors)))

  base_map() +
    geom_tile(data = d, aes(x = x, y = y, fill = agreement,
                           width = cell_width, height = cell_height)) +
    scale_fill_manual(values = agreement_colors, drop = FALSE) +
    map_coord +
    labs(title = paste0("(", panel_letter, ") ", unname(scenario_labels[sce])),
         subtitle = paste("Baseline vs.", unname(model_labels[mod]))) +
    map_theme
}

combinations_s3 <- expand_grid(
  acclimation = accs, model = c("NI", "I"), scenario = scenarios_all
)
panels_s3 <- pmap(
  list(combinations_s3$acclimation, combinations_s3$scenario,
       combinations_s3$model, letters[seq_len(nrow(combinations_s3))]),
  plot_agreement
)
wet_s3 <- wrap_plots(panels_s3[1:6], ncol = 3)
dry_s3 <- wrap_plots(panels_s3[7:12], ncol = 3)

legend_s3 <- ggplot(tibble(
  x = c(0, 1.2, 2.4), agreement = names(agreement_colors)
)) +
  geom_tile(aes(x = x, y = 0.5, fill = agreement), width = 0.23, height = 0.25) +
  geom_text(aes(x = x + 0.18, y = 0.5, label = agreement),
            hjust = 0, size = 3.4, color = col_text) +
  scale_fill_manual(values = agreement_colors) +
  coord_cartesian(xlim = c(-0.2, 3.6), ylim = c(0, 1), expand = FALSE) +
  theme_void() + theme(legend.position = "none")

footer_s3 <- (legend_s3 | fig_location) + plot_layout(widths = c(2, 1))
fig_s3 <- (section_heading(unname(season_labels["acc17"])) /
             wet_s3 /
             section_heading(unname(season_labels["acc25"])) /
             dry_s3 /
             footer_s3) +
  plot_layout(heights = c(0.25, 3, 0.25, 3, 0.85)) &
  theme(plot.background = element_rect(fill = "white", color = NA))

print(fig_s3)

# =========================================================
# 12. EXPORT FIGURES
# =========================================================

save_figure <- function(
    fig,
    folder,
    filename,
    width,
    height
) {
  
  ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".pdf")
    ),
    plot = fig,
    width = width,
    height = height,
    units = "in",
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".tiff")
    ),
    plot = fig,
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".png")
    ),
    plot = fig,
    width = width,
    height = height,
    units = "in",
    dpi = 300,
    bg = "white"
  )
}

save_figure(
  fig = fig3,
  folder = path_fig2,
  filename = "Figure_3",
  width = 12,
  height = 17
)

save_figure(
  fig = fig4,
  folder = path_fig4,
  filename = "Figure_4",
  width = 12,
  height = 10
)

save_figure(
  fig = fig5,
  folder = path_figY,
  filename = "Figure_5",
  width = 12,
  height = 9
)

save_figure(
  fig = fig_s3,
  folder = path_figX,
  filename = "Figure_S3",
  width = 12,
  height = 16
)

# ============================================================
# FIGURE S1a - CONTINUOUS SUITABILITY
# ============================================================

path_ens <- file.path(path, "05_ensemble_30")

path_s1 <- file.path(
  path,
  "07_spatial_analysis_30",
  "FigureS1_Continuous"
)

dir.create(
  path_s1,
  recursive = TRUE,
  showWarnings = FALSE
)

ens_files <- list.files(
  path_ens,
  pattern = "\\.tif$",
  full.names = TRUE
)

# --- Select continuous suitability raster ---

get_s1_raster <- function(files, ac, sce, mod) {
  
  if (mod == "Corr") {
    
    pattern <- paste0(
      "correlative_", ac, "_", sce, "(_|\\.)"
    )
    
  } else {
    
    status <- if (mod == "NI") {
      "noninfected"
    } else {
      "infected"
    }
    
    pattern <- paste0(
      "(^|_)", ac, "_", status, "_",
      sce, "(_|\\.)"
    )
  }
  
  selected <- files[
    grepl(
      pattern,
      basename(files),
      ignore.case = TRUE
    )
  ]
  
  if (length(selected) != 1) {
    
    stop(
      "Expected exactly one ensemble: ",
      ac, " / ", sce, " / ", mod,
      "\nFiles found: ", length(selected),
      "\n", paste(selected, collapse = "\n")
    )
  }
  
  message("Reading: ", basename(selected))
  
  r <- terra::rast(selected)
  
  if (terra::nlyr(r) != 1) {
    stop("Expected a single-layer raster: ", selected)
  }
  
  r_min <- terra::global(
    r, "min", na.rm = TRUE
  )[1, 1]
  
  r_max <- terra::global(
    r, "max", na.rm = TRUE
  )[1, 1]
  
  if (!is.finite(r_min) || !is.finite(r_max)) {
    stop("No valid suitability values: ", selected)
  }
  
  if (r_min < -1e-6 || r_max > 1 + 1e-6) {
    stop("Suitability outside [0,1]: ", selected)
  }
  
  r
}

# --- Shared suitability colour scale ---

suitability_colors <- c(
  "#B21800",
  "#E34A00",
  "#FF9900",
  "#FFE600",
  "#B8FF60",
  "#60EBA0",
  "#20D5DF",
  "#1688E5",
  "#2545A5",
  "#302060"
)

suitability_scale <- function() {
  
  scale_fill_gradientn(
    colours = suitability_colors,
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    oob = scales::squish,
    na.value = "transparent",
    name = "Predicted suitability"
  )
}

# --- Individual map ---

plot_s1 <- function(files, ac, sce, mod,
                    panel_letter) {
  
  r <- get_s1_raster(
    files = files,
    ac = ac,
    sce = sce,
    mod = mod
  )
  
  d <- raster_to_df(r)
  
  base_map() +
    
    geom_tile(
      data = d,
      aes(
        x = x,
        y = y,
        width = cell_width,
        height = cell_height,
        fill = value
      )
    ) +
    
    suitability_scale() +
    
    map_coord +
    
    labs(
      title = paste0(
        "(", panel_letter, ") ",
        unname(model_labels[mod])
      ),
      subtitle = unname(scenario_labels[sce])
    ) +
    
    map_theme
}

# --- Shared continuous legend ---

legend_s1_data <- tibble(
  Suitability = seq(0, 1, length.out = 500),
  y = 1
)

legend_s1 <- ggplot(
  legend_s1_data,
  aes(
    x = Suitability,
    y = y,
    fill = Suitability
  )
) +
  
  geom_tile() +
  
  suitability_scale() +
  
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "0.25", "0.50", "0.75", "1"),
    expand = c(0, 0)
  ) +
  
  coord_cartesian(
    ylim = c(0.75, 1.25)
  ) +
  
  labs(
    title = "Predicted suitability",
    x = NULL,
    y = NULL
  ) +
  
  theme_void(base_size = 11) +
  
  theme(
    axis.text.x = element_text(
      size = 10,
      color = col_text
    ),
    plot.title = element_text(
      size = 11,
      hjust = 0.5,
      color = col_text
    ),
    legend.position = "none",
    plot.margin = margin(10, 30, 10, 30)
  )

footer_s1 <- (
  legend_s1 | fig_location
) +
  
  plot_layout(widths = c(2, 1))

# --- Panel combinations ---

combinations_s1 <- expand_grid(
  acclimation = c("acc17", "acc25"),
  scenario = c("present", "245", "585"),
  model = c("Corr", "NI", "I")
)

# --- Generate individual panels ---

message(">>> Generating Figure S1a...")

panels_s1 <- lapply(
  seq_len(nrow(combinations_s1)),
  function(i) {
    
    plot_s1(
      files = ens_files,
      ac = combinations_s1$acclimation[i],
      sce = combinations_s1$scenario[i],
      mod = combinations_s1$model[i],
      panel_letter = letters[i]
    )
  }
)

# --- Assemble seasonal grids ---

wet_grid_s1 <- wrap_plots(
  panels_s1[1:9],
  ncol = 3
)

dry_grid_s1 <- wrap_plots(
  panels_s1[10:18],
  ncol = 3
)

# --- Assemble complete figure ---

fig_s1a <- (
  
  section_heading("Wet season (ACC17)") /
    
    wet_grid_s1 /
    
    section_heading("Dry season (ACC25)") /
    
    dry_grid_s1 /
    
    footer_s1
  
) +
  
  plot_layout(
    heights = c(
      0.25,
      5.5,
      0.25,
      5.5,
      1
    )
  )

# --- Export figure ---

print(fig_s1a)

save_figure(
  fig_s1a,
  path_s1,
  "Figure_S1a",
  width = 12,
  height = 21
)

message("Results saved in: ", path_s1)
