################################################################################
# Temperature of Individuals measured for the project
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date
#
# Description
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("readr", "tidyverse", "spectrolab", 
          "ggplot2", "ggridges", "flextable", "patchwork")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

source("theme_trc_br.R")
trc_br <- trc_br_setup("paper_panels")

## Load data -------------------------------------------------------------------
ind_table <- read_rds("data/processed/total_traits_w.rds") |> 
  mutate(species_short = fct_reorder(species_short, species_mean_temp))

## Load functions --------------------------------------------------------------
plot_species_ridge <- function(data, var, x_lab) {
  data |> 
    ggplot(aes(x = {{ var }}, y = species_short, fill = species_short)) +
    geom_density_ridges(scale = 0.9, rel_min_height = 0.01,
                        colour = "white", linewidth = 0.3,
                        quantile_lines = TRUE, quantiles = 2) +
    scale_fill_viridis_d(option = "plasma", end = 0.9, guide = "none") +
    scale_y_discrete(limits = rev) +
    labs(x = x_lab, y = NULL) +
    theme_ridges_trc_br(trc_br) +
    theme(axis.text.y = element_text(face = "italic"))
}

# PROCESSING ###################################################################
spp_table_1 <- ind_table |> 
  dplyr::select(id, ind, species, species_short, height, dbh, mat, tmax_daily, tmax_peak, river_distance) |> 
  summarise(across(height:river_distance,
                   list(mean = \(x) mean(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE),
                        min  = \(x) min(x, na.rm = TRUE),
                        max  = \(x) max(x, na.rm = TRUE))),
            n_ind = n(),
            n_na  = sum(is.na(mat)),
            .by = c(species, species_short)) |> 
  mutate(species = fct_reorder(species, mat_mean)) |> 
  arrange(species) |> 
  mutate(species_full = fct_reorder(species_short, mat_mean))

spp_table_1 |> 
  dplyr::select(height = height_mean, dbh = dbh_mean, mat = mat_mean, tmax = tmax_daily_mean, tmaxpeak = tmax_peak_mean, rdistance = river_distance_mean) |> 
  summarise_all(list(min = min, mean = mean, max = max)) |> 
  pivot_longer(cols = everything(), 
               names_to = c("variable", ".value"),
               names_sep = "_")

# ANALYSIS #####################################################################
table_species <- ind_table |> 
  summarise(
    n         = n(),
    height_mean = mean(height, na.rm = TRUE),
    height_sd = sd(height, na.rm = TRUE),
    dbh_mean  = mean(dbh, na.rm = TRUE),
    dbh_sd    = sd(dbh, na.rm = TRUE),
    mat_mean  = mean(mat, na.rm = TRUE),
    mat_sd    = sd(mat, na.rm = TRUE),
    tsep_mean = mean(tmax_peak, na.rm = TRUE),
    tsep_sd   = sd(tmax_peak, na.rm = TRUE),
    driv_mean = mean(river_distance, na.rm = TRUE),
    driv_sd   = sd(river_distance, na.rm = TRUE),
    .by = species_short) |> 
  arrange(mat_mean) |> 
  mutate(`Heigth (m)` = sprintf("%.2f ± %.2f", height_mean, height_sd),
         `DBH (cm)`   = sprintf("%.2f ± %.2f", dbh_mean, dbh_sd),
         `MAT (°C)`   = sprintf("%.2f ± %.2f", mat_mean, mat_sd),
         `Warmest-month Tmax (°C)` = sprintf("%.2f ± %.2f", tsep_mean, tsep_sd),
         `Distance to the Boiling River (m)` = sprintf("%.2f ± %.2f", driv_mean, driv_sd)) |> 
  dplyr::select(species = species_short, n, `Heigth (m)`, `DBH (cm)`, `MAT (°C)`, `Warmest-month Tmax (°C)`,
                `Distance to the Boiling River (m)`) |> 
  flextable()

# VISUALIZE ####################################################################
ridge_sp_height <- plot_species_ridge(ind_table, height, "Height (m)")
ridge_sp_mat  <- plot_species_ridge(ind_table, mat,       "MAT (°C)")
ridge_sp_tmax <- plot_species_ridge(ind_table, tmax_peak, "Warmest-month Tmax (°C)")
ridge_sp_driver <- plot_species_ridge(ind_table, river_distance, "Distance to the Boiling River (m)")

ridge_species_p <- ridge_sp_mat + ridge_sp_tmax +
  plot_layout(axes = "collect_y") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(face = "bold", size = trc_br$tag))

# EXPORT #######################################################################
## Tables ----
save_as_docx(table_species, path = "results/tables/table_1_species.docx")

## Figures
save_fig(ridge_species_p, "ridge_species_p", trc_br, height_mm = 90)
