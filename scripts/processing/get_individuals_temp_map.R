################################################################################
# Boiling River map including species MAT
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
pkgs <- c("tidyverse", "janitor", "ggplot2", "cowplot", "ggspatial",
          "rnaturalearth", "sf", "terra", "tidyterra", "mapview",
          "ggmap", "giscoR", "elevatr", "ggnewscale", "sp")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

source("theme_trc_br.R")
trc_br <- trc_br_setup("paper_panels")

## Load data -------------------------------------------------------------------
### Species location -----
spp_location_O <- st_read("data/raw/species-boiling-river-topt.geojson")


### Rasters ------
mat_map_masked <- rast("data/raw/maps/mat_map_2021-2026.tif")
tmax_daily_map_masked <- rast("data/raw/maps/tmax_daily_map_2021-2026.tif")
tmax_peak_map_masked <- rast("data/raw/maps/tmax_peak_map_2021-2026.tif")
tmax_dry_map_masked <- rast("data/raw/maps/tmax_dry_map_2021-2026.tif")
tmean_dry_map_masked <- rast("data/raw/maps/tmean_dry_map_2021-2026.tif")
tmean_wet_map_masked <- rast("data/raw/maps/tmean_wet_map_2021-2026.tif")
mat_map_excl_masked <- rast("data/raw/maps/mat_map_excl2025_2021-2026.tif")
tmean_day_map_masked <- rast("data/raw/maps/tmean_day_map_2021-2026.tif")

### Countries in South America
sa_countries <- ne_countries(continent = "South America", scale = "medium", returnclass = "sf")

### Rios Peru ----
waterways <- st_read("data/raw/hotosm_per_waterways_lines_shp/hotosm_per_waterways_lines_shp.shp") 

### Photo Boiling River ----------
river_photo <- ggdraw() +
  draw_image("data/raw/IMG_3840.jpg") +
  draw_grob(grid::rectGrob(gp = grid::gpar(fill = NA, col = "black",
                                           lwd = trc_br$line * .pt * 0.5))) +
  theme(plot.margin = margin(0, 0, 0, 0))

## Look-ups --------------------------------------------------------------------
species_lookup <- c(
  "CEILUP" = "Ceiba lupuna",
  "CHRARG" = "Chrysophyllum argenteum", 
  "CORNOD" = "Cordia nodosa",
  "GUAGRA" = "Guarea grandifolia",
  "HIMART" = "Himatanthus articulatus",
  "RANARM" = "Randia armata",
  "TABUND" = "Tabernaemontana undulata",
  "TETMAC" = "Tetrathylacium macrophyllum",
  "TOURET" = "Toulicia reticulata")

# PROCESSING ###################################################################
## Create point for 082
create_082 <- tibble(
  title = "082_CHRARG",             
  latitude = -8.81347,
  longitude = -74.72334,       
  geometry = st_sfc(st_point(c(-74.72334, -8.81347)),  crs = st_crs(spp_location_O)),  
  ind = 82,
  species = "CHRARG") |> 
  st_as_sf()

## Create ind and species columns
spp_location <- spp_location_O |> 
  separate_wider_delim(title, delim = "_", 
                       names = c("ind", "species"),
                       cols_remove = FALSE) |>
  mutate(ind = as.numeric(ind),
         species = if_else(species == "GUAGRAN","GUAGRA",species)) |> 
  st_as_sf() |> 
  bind_rows(create_082)


## Filter out LONESP
filtered_spp <- spp_location |> 
  dplyr::filter(!species == "LONESP") |> 
  dplyr::filter(!ind %in% c(21, 6,  3, 69, 59, 67, 48, 52, 98, 81, 95, 53, 97, 96, 49, 24)) 

## Extract Boiling river
boiling_river <- waterways |> 
  filter(grepl("shanay|timpishka|boiling", name, ignore.case = TRUE))


## Align the coordinate reference systems (CRS)
temp_maps <- c(mat_map_masked, tmax_daily_map_masked, tmax_peak_map_masked,
               tmax_dry_map_masked, tmean_dry_map_masked,
               tmean_wet_map_masked, mat_map_excl_masked,
               tmean_day_map_masked)

names(temp_maps)

spp_utm <- filtered_spp |> 
  st_transform(crs(temp_maps))



## Crop the river to match the temps_maps extension
boiling_river_crop <- boiling_river |> 
  st_transform(crs(temp_maps)) |> 
  vect() |> 
  crop(temp_maps) |> 
  st_as_sf()

boiling_river_crop_clean <- boiling_river_crop[1,]

sf_river <- st_transform(boiling_river_crop_clean, crs = 4326)
st_coordinates(st_centroid(sf_river))
dd2dms(st_coordinates(st_centroid(sf_river))[1, "X"])
dd2dms(st_coordinates(st_centroid(sf_river))[1, "Y"])

## Project the countries
sa_countries_utm <- sa_countries |> 
  st_transform(crs(temp_maps))


# ANALYSIS #####################################################################
## Extract temperatures for each ind -----------------
spp_temp <- spp_utm |> 
  cbind(extract(temp_maps, vect(spp_utm), ID = FALSE))

## Distance to the river
ind_distance <- st_distance(spp_temp, boiling_river_crop_clean) |> 
  as_tibble() |> 
  setNames("river_distance") |> 
  mutate(id = spp_temp$title,
         river_distance = as.numeric(river_distance))

## Individuals table
individuals_temp_df <- spp_temp |> 
  st_drop_geometry() |> 
  select(ind, species, id = title, longitude, latitude, all_of(names(temp_maps))) |> 
  mutate(species_mean_temp = mean(mat, na.rm = TRUE), .by = species) |> 
  mutate(species_mean_day_temp = mean(tmean_day, na.rm = TRUE), .by = species) |> 
  mutate(species = fct_reorder(species, species_mean_temp)) |> 
  mutate(species_full = fct_reorder(species_lookup[as.character(species)], species_mean_temp)) |> 
  left_join(ind_distance, by = join_by(id)) |> 
  relocate(species_full, .after = species)

individuals_temp_plot <- spp_temp |> 
  mutate(species_mean_temp = mean(mat, na.rm = TRUE), .by = species) |> 
  mutate(species_mean_day_temp = mean(tmean_day, na.rm = TRUE), .by = species) |> 
  mutate(species_full = species_lookup[as.character(species)],
         species      = fct_reorder(species, species_mean_temp),
         species_full = fct_reorder(species_full, species_mean_temp)) |> 
  left_join(ind_distance, by = join_by(title == id)) |> 
  relocate(species_full, .after = species)


## Compare MAT from 2021 - 2026 including all sensor with MAT excluding sesnsors deployed in 2025
sens <- individuals_temp_df |> 
  summarise(mat_full = mean(mat, na.rm = TRUE),
            mat_excl = mean(mat_excl2025, na.rm = TRUE),
            .by = species) |> 
  mutate(diff = mat_excl - mat_full,
         rank_full = rank(mat_full),
         rank_excl = rank(mat_excl)) |> 
  arrange(mat_full); sens
range(sens$diff)

## Species table
species_temp_df <- individuals_temp_df |> 
  summarise(across(all_of(names(temp_maps)),
                   list(mean = \(x) mean(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE),
                        min  = \(x) min(x, na.rm = TRUE),
                        max  = \(x) max(x, na.rm = TRUE))),
            n_ind = n(),
            n_na  = sum(is.na(mat)),
            .by = species) |> 
  mutate(species = fct_reorder(species, mat_mean)) |> 
  arrange(species) |> 
  mutate(species_full = fct_reorder(species_lookup[as.character(species)], mat_mean))

## Overview map ----------------
# mean location of your points
mean_point <- spp_utm |> 
  st_union() |> 
  st_centroid()

# VISUALIZE ####################################################################
## Overview map ----------
mp_ll <- st_coordinates(st_transform(mean_point, 4326))
overview_map <- ggplot() +
  geom_sf(data = sa_countries_utm,
          aes(fill = admin == "Peru"),
          color = "black", linewidth = trc_br$line * 0.6) +
  scale_fill_manual(values = c(`TRUE` = "grey75", `FALSE` = "grey90"), guide = "none") +
  geom_sf(data = mean_point, shape = 18, size = trc_br$point * 1.8, color = "red", stroke = trc_br$line * 0.8) +
  coord_sf(crs = sf::st_crs(4326),
           xlim = c(-85.66, -64.34), ylim = c(-24, 4),
           datum = NA, expand = FALSE, clip = "on") +
  annotate("text",
           x = mp_ll[,1],
           y = mp_ll[,2] - 1.5,
           label = "Peru", fontface = "bold", size = trc_br$geom_text, color = "black") +
  theme_void() +
  theme(panel.background = element_rect(fill = "lightblue", color = NA),
        panel.border = element_rect(fill = NA, color = "black", linewidth = trc_br$line),
        plot.margin = margin(0, 0, 0, 0, "pt"))

overview_map

## Main map -------------
mat_map_br_p <- ggplot() +
  geom_spatraster(data = mat_map_masked) +
  scale_fill_viridis_c(name = "MAT (°C)",
                       option = "H", alpha = 0.6,
                       na.value = "transparent",
                       guide = guide_colorbar(
                         title.position = "top",
                         direction = "vertical",
                         order = 1,
                         barwidth = unit(0.4, "cm"),
                         barheight = unit(7, "cm")))  +
  scale_x_continuous(breaks = scales::pretty_breaks(n = 3), 
                     labels = function(x) paste0(round(abs(x), 3), "°W")) +
  scale_y_continuous(breaks = scales::pretty_breaks(n = 4),
                     labels = function(y) paste0(round(abs(y), 2), "°S")) +
  geom_sf(data = boiling_river_crop_clean, aes(color = "Boiling River"), linewidth = trc_br$line * 1.8) +
  scale_color_manual(
    name = NULL,
    values = c("Boiling River" = "darkblue"),
    guide = guide_legend(order = 3, title.position = "top",
                         keywidth = unit(1, "cm"),
                         label.theme = element_text(size = 14, color = "black", face = "bold") )) +
  new_scale_fill() +
  geom_sf(data = individuals_temp_plot, aes(fill = species_full), size = trc_br$point * 1.6, shape = 21, colour = "black") +
  scale_fill_viridis_d(
    name = "Species", option = "plasma", end = 0.9, alpha = 1,
    guide = guide_legend(
      title.position = "top",
      ncol = 1,
      byrow = TRUE,
      order = 2,
      label.theme = element_text(size = 14, color = "black", face = "italic") )) +
  coord_sf(expand = FALSE) +
  annotation_scale(location = "br",
                   pad_x = unit(0.2, "cm"), pad_y = unit(0.3, "cm"),
                   height = unit(0.3, "cm"),
                   text_cex = 0.8,
                   line_width = 0.8) +
  annotation_north_arrow(location = "br",
                         pad_x = unit(1.4, "cm"), pad_y = unit(0.6, "cm"),
                         height = unit(1, "cm"), width = unit(1, "cm"),
                         which_north = "true",
                         style = north_arrow_fancy_orienteering(
                           text_size = trc_br$text))+
  theme(panel.border = element_rect(fill = NA, color = "black", linewidth = trc_br$line))

mat_map_br_p
# Mean_a_temp without legend
mat_map_br_p_nolegend <- mat_map_br_p + theme(legend.position = "none")

## Legend ---------------------
# --- shared theming so keys/labels match the main figure ---
legend_theme <- theme(
  legend.position   = "bottom",
  legend.title      = element_text(size = trc_br$title, color = "black", face = "bold"),
  legend.text       = element_text(size = trc_br$text, color = "black"),
  legend.background = element_blank(),
  legend.key        = element_blank()
)

# --- Species legend ---
leg_species <- get_legend(
  ggplot() +
    geom_sf(data = individuals_temp_plot, aes(color = species_full),
            size = trc_br$point * 1.6) +
    scale_color_viridis_d(name = "Species", option = "plasma", end = 0.9) +
    guides(color = guide_legend(
      title.position = "top", ncol = 1,
      override.aes = list(size = trc_br$point * 0.9))) +
    theme_void() +
    legend_theme +
    theme(legend.position = "right",
          legend.justification = c(0, 1),
          legend.title = element_text(size = trc_br$text, face = "bold", hjust = 0),
          legend.text = element_text(size = trc_br$text, face = "italic"),
          legend.key.height = unit(0.38, "cm"),
          legend.key.width = unit(0.38, "cm"),
          legend.key.spacing.y = unit(0.02, "cm"),
          legend.margin = margin(0, 0, 0, 0))
)

# --- Boiling River legend ---
leg_river <- get_legend(
  ggplot() +
    geom_sf(data = boiling_river_crop_clean, aes(color = "Boiling River"),
            linewidth = trc_br$line * 1.8) +
    scale_color_manual(
      name = "  ",
      values = c("Boiling River" = "darkblue"),
      guide = guide_legend(
        keywidth = unit(1, "cm"),
        label.theme = element_text(size = trc_br$text, color = "black"))) +
    theme_void() +
    theme(legend.justification = "left") +
    legend_theme
)

# --- MAT legend ---
leg_mat <- get_legend(
  ggplot() +
    geom_spatraster(data = mat_map_masked) +
    scale_fill_viridis_c(
      name = "MAT (°C)", option = "H", alpha = 0.6,
      guide = guide_colorbar(
        title.position = "top",
        direction = "horizontal",
        barwidth  = unit(4.5, "cm"),
        barheight = unit(0.35, "cm"))) +
    theme_void() +
    legend_theme
)

## Full plot --------------
legend_block <- ggdraw() +
  draw_plot(leg_mat,     x = 0.00, y = 0.78, width = 0.55, height = 0.22) +
  draw_plot(leg_river,   x = 0.55, y = 0.78, width = 0.45, height = 0.22) +
  draw_plot(leg_species, x = 0.00, y = 0.00, width = 0.90, height = 0.72)

cell_b <- ggdraw() + draw_plot(overview_map, x = 0.01, y = 0.01, width = 0.98, height = 0.98)
cell_c <- ggdraw() + draw_plot(river_photo,  x = 0.01, y = 0.01, width = 0.98, height = 0.98)

final <- ggdraw() +
  draw_plot(mat_map_br_p_nolegend, x = 0.00,  y = 0.34, width = 0.99,  height = 0.66) +
  draw_plot(cell_b, x = 0.00,  y = 0.01, width = 0.247, height = 0.33) +
  draw_plot(cell_c, x = 0.258, y = 0.01, width = 0.247, height = 0.33) +
  draw_plot(legend_block,          x = 0.52,  y = 0.01, width = 0.47,  height = 0.33) +
  draw_plot_label(
    label = c("(a)", "(b)", "(c)"),
    x     = c(-0.006, -0.006, 0.252),
    y     = c(1.00, 0.34, 0.34),
    size  = trc_br$tag, fontface = "bold") +
  theme(plot.margin = margin(1, 1, 1, 1))


# EXPORT #######################################################################
# Tables
write_csv(individuals_temp_df, "data/processed/individuals_temp_df.csv")
write_csv(species_temp_df, "data/processed/species_temp_df.csv")

# Figures
save_fig(final, "map_full", trc_br, height_mm = 180)

