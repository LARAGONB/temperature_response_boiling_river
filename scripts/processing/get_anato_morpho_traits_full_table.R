################################################################################
# ANATOMICAL AND MORPHOLOGICAL TRAITS
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# May 14, 2026
#
# Description
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("readr", "dplyr", "tidyverse", "janitor")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
leaf_traits <- read_csv("data/raw/raw_morpho_leaf_traits_temprc.csv")
dry_w <- read_csv("data/raw/peso_seco_temprc_roy_soria.csv") |> 
  clean_names()
stomata <- read_csv("data/raw/stomata_count.csv") |> 
  clean_names()
stomata_size <- read_csv("data/raw/stomata_size.csv") |> 
  clean_names()

# PROCESSING ###################################################################
## Morphological traits ----
### Per leaf -----
leaf_traits_leaf <- leaf_traits |> 
  left_join(dry_w, join_by(ind, species, leaf_no == leaf)) |> 
  rename(dry_weight = "peso_seco",
         fresh_weight = "fresh_water") |> 
  mutate(area_for_lma = case_when(area_code == 1 ~ pi*(2.5^2),
                                  area_code == 2 ~ 3.5 * 1.90,
                                  area_code == 3 ~ 3.5 * 1.30,
                                  area_code == 4 ~ 1.7 * 1.30,
                                  area_code == 5 ~ 1.7 * 0.6,
                                  area_code == 6 ~ 18.182), .after = area_code,
         fresh_weight = case_when(fresh_weight == -0.285 ~ 0.285,
                                  TRUE ~ fresh_weight)) |> # Convert area codes into are values
  mutate(lma = dry_weight/(area_for_lma* 0.0001),
         ldmc = (dry_weight * 1000)/fresh_weight,
         leaf_thickness = rowMeans(pick(tic_1, tic_2, tic_3), na.rm = TRUE),
         leaf_toughness = rowMeans(pick(str_1, str_2, str_3), na.rm = TRUE),
         leaf_toughness = abs(rowMeans(pick(str_1, str_2, str_3), na.rm = TRUE)) / (pi * 6.35)) |> #Calculate the lma, ldmc, average thickness and average strength per leaf
  filter_out(ind == 23 & species == "TABUND" & leaf_no == 6) |> #Drop a bad entered area value 
  rename(larea = "leaf_area",
         lthickness = "leaf_thickness",
         ltoughness = "leaf_toughness")

ratios <- leaf_traits_leaf |> 
  filter(!is.na(dry_weight), !is.na(fresh_weight)) |> 
  mutate(ratio = dry_weight / fresh_weight) |> 
  group_by(species) |> 
  summarise(mean_ratio = mean(ratio),
            sd_ratio   = sd(ratio),
            n          = n())

leaf_traits_leaf <- leaf_traits_leaf |> 
  left_join(ratios, by = join_by(species == species)) |> 
  mutate(dry_weight = if_else(is.na(dry_weight), fresh_weight * mean_ratio, dry_weight),
         lma         = if_else(is.na(lma), dry_weight/(area_for_lma* 0.0001), lma)) |> 
  dplyr::select(-mean_ratio, -sd_ratio, -n)

### Per indiviudal -----
leaf_traits_individual <- leaf_traits_leaf |> #This is the summary table with the averages per individual
  summarise(across(c(larea, lma, ldmc, lthickness, ltoughness, chl), 
                   \(x) mean(x, na.rm = TRUE)), .by = c(ind, species)) |> 
  
  mutate(id = str_c(ind, species, sep = "_")) |> 
  relocate(id, .before = ind)


leaf_traits_individual |> 
  filter(!is.na(lma))

## Anatomical traits -----
### Per leaf ----
stomata_leaf <- stomata |> 
  rename(
    species = especie,
    ind = n_hoja,
    leaf_no = n_muestra,
    stomata_number = n_estomas) |> 
  filter_out(id %in% c("40X_CHRARG_090_2_2025_ABAXIAL", "40X_CORNOD_007_2_2025_ABAXIAL")) |> 
  mutate(id = case_when(id == "40X_CEILUP_011_2_2025_ABAXIAL" ~ "40X_CEILUP_071_2_2025_ABAXIAL",
                        id == "40X_TABUND_019_02_2025_ABAXIAL" ~ "40X_TABUND_014_02_2025_ABAXIAL",
                        id == "40X_HIMART_049_3_2025_ABAXIAL" ~ "40X_HIMART_044_3_2025_ABAXIAL",
                        id == "40X_TETMAC_065_02_2025_ABAXIAL" ~ "40X_TETMAC_055_02_2025_ABAXIAL",
                        id == "40X_RANARM_063_1_2025_ABAXIAL" ~ "40X_RANARM_068_1_2025_ABAXIAL",
                        id == "40X_RANARM_063_3_2025_ABAXIAL" ~ "40X_RANARM_068_3_2025_ABAXIAL",
                        id == "40X_HIMART_090_3_2025_ABAXIAL" ~ "40X_HIMART_040_3_2025_ABAXIAL",
                        id == "40X_TOURET_091_01_2025_ABAXIAL" ~ "40X_TOURET_041_01_2025_ABAXIAL",
                        id == "40X_TOURET_091_02_2025_ABAXIAL" ~ "40X_TOURET_041_02_2025_ABAXIAL",
                        id == "40X_TOURET_091_03_2025_ABAXIAL" ~ "40X_TOURET_041_03_2025_ABAXIAL",
                        id == "40X_HIMART_094_2_2025_ABAXIAL" ~ "40X_HIMART_044_2_2025_ABAXIAL",
                        id == "40X_CEILUP_096_1_2025_ABAXIAL" ~ "40X_CEILUP_046_1_2025_ABAXIAL",
                        id == "40X_CEILUP_096_2_2025_ABAXIAL" ~ "40X_CEILUP_046_2_2025_ABAXIAL",
                        id == "40X_RANARM_112_1_2025_ABAXIAL" ~ "40X_RANARM_122_1_2025_ABAXIAL",
                        id == "40X_RANARM_112_2_2025_ABAXIAL" ~ "40X_RANARM_122_2_2025_ABAXIAL",
                        id == "40X_RANARM_112_3_2025_ABAXIAL" ~ "40X_RANARM_122_3_2025_ABAXIAL",
                        TRUE ~ id),
         ind = case_when(id == "40X_TABUND_014_02_2025_ABAXIAL" ~ 14,
                         id == "40X_HIMART_040_3_2025_ABAXIAL" ~ 40,
                         id == "40X_TOURET_041_01_2025_ABAXIAL" ~ 41,
                         id == "40X_TOURET_041_02_2025_ABAXIAL" ~ 41,
                         id == "40X_TOURET_041_03_2025_ABAXIAL" ~ 41,
                         id == "40X_HIMART_044_2_2025_ABAXIAL" ~ 44,
                         id == "40X_HIMART_044_3_2025_ABAXIAL" ~ 44,
                         id == "40X_CEILUP_046_1_2025_ABAXIAL" ~ 46,
                         id == "40X_CEILUP_046_2_2025_ABAXIAL" ~ 46,
                         id == "40X_TETMAC_055_02_2025_ABAXIAL" ~ 55,
                         id == "40X_RANARM_068_1_2025_ABAXIAL" ~ 68,
                         id == "40X_RANARM_068_3_2025_ABAXIAL" ~ 68,
                         id == "40X_CEILUP_071_2_2025_ABAXIAL" ~ 71,
                         id == "40X_HIMART_095_1_2025_ABAXIAL" ~ 95,
                         id == "40X_RANARM_122_1_2025_ABAXIAL" ~ 122,
                         id == "40X_RANARM_122_2_2025_ABAXIAL" ~ 122,
                         id == "40X_RANARM_122_3_2025_ABAXIAL" ~ 122,
                         TRUE ~ ind)) |> 
  relocate(ind, .after = id) |> 
  filter_out(id == "40X_TOURET_008_01_2025_ABAXIAL" | 
               id == "40X_CHRARG_023_1_2025_ABAXIAL" |
               id == "40X_CHRARG_023_2_2025_ABAXIAL" |
               id == "40X_CHRARG_023_3_2025_ABAXIAL" |
               id == "40X_HIMART_023_3_2025_ABAXIAL" |
               id == "40X_HIMART_025_1_2025_ABAXIAL" |
               id == "40X_TOURET_026_02_2025_ABAXIAL" |
               id == "40X_GUAGRA_066_2_2025_ABAXIAL" |
               id == "40X_TETMAC_071_01_2025_ABAXIAL" |
               id == "40X_TOURET_093_01_2025_ABAXIAL" |
               id == "40X_TOURET_095_03_2025_ABAXIAL" |
               id == "40X_HIMART_095_2_2025_ABAXIAL" |
               id == "40X_HIMART_095_3_2025_ABAXIAL" |
               id == "40X_HIMART_097_3_2025_ABAXIAL") |> 
  mutate(stomata_number = as.numeric(stomata_number),
         sd = stomata_number/0.2408) |> 
  summarise(sd = mean(sd, na.rm = TRUE), .by = c(ind, species, leaf_no))

stomata_leaf |> 
  count(ind, species)

stomata_size_leaf <- stomata_size |> 
  mutate(image = stringr::str_remove(image, "^_*")) |> 
  separate_wider_delim(image, 
                       delim = "_", 
                       names = c("species", "ind", "leaf"),
                       too_many = "drop",
                       too_few = "align_start") |> 
  mutate(ind = as.numeric(ind),
         ind = case_when(ind == 11 & species == "CEILUP" ~ 71,
                         ind == 63 & species == "RANARM" ~ 68,
                         ind == 91 & species == "TOURET" ~ 41,
                         ind == 94 & species == "HIMART" ~ 44,
                         ind == 112 & species == "RANARM" ~ 122,
                         TRUE ~ ind)) |> 
  group_by(species, ind, leaf) |> 
  mutate(replicate = row_number(), .after = leaf) |> 
  ungroup() |> 
  unite(col = "id", c(ind, species), sep = "_", remove = FALSE) |> 
  relocate(id, .before = species) |> 
  summarise(pore_length = mean(pore_length, na.rm = TRUE),
         guard_cell_length = mean(guard_cell_length, na.rm = TRUE),
         guard_cell_width = mean(guard_cell_width, na.rm = TRUE), .by = c(id, ind, species, leaf)) |> 
  summarise(pore_length = mean(pore_length, na.rm = TRUE),
            guard_cell_length = mean(guard_cell_length, na.rm = TRUE),
            guard_cell_width = mean(guard_cell_width, na.rm = TRUE), .by = c(id, ind, species))


### Per indiviudal -----
d_water <- 2.42e-5  # Diffusivity of water vapor in air (m^2/s)
v_air   <- 2.44e-2  # Molar volume of air (m^3/mol)

stomata_individual <- stomata_leaf |> 
  summarise(sd = mean(sd, na.rm = TRUE), .by = c(ind, species)) |> 
  mutate(id = str_c(ind, species, sep = "_")) |> 
  relocate(id, .before = ind) |> 
  left_join(stomata_size_leaf, by = join_by(id, ind, species)) |> 
  mutate(ss = guard_cell_length * (guard_cell_width * 2),
         saf = sd * ss,
         spi = (sd * 1e6) * (guard_cell_length / 1e3)^2,
         # --- Advanced Gas Exchange Geometry (gmax) ---
         # Max open pore width modeled as 1/3 of pore length (in mm)
         pore_width_max = pore_length / 3,
         
         # Max pore area (a_max) converted from mm^2 to meters squared (/ 1e6)
         a_max_m2 = (pi * (pore_length / 2) * (pore_width_max / 2)) / 1e6,
         
         # Pore depth (l) equals single guard cell width converted to meters (/ 1e3)
         l_m = guard_cell_width / 1e3,
         
         # SD converted from per mm^2 to per meter squared (* 1e6)
         sd_m2 = sd * 1e6,
         
         # 2. Anatomical Maximum Conductance (gmax) in mol/m^2/s
         gmax = (d_water * sd_m2 * a_max_m2) / 
           (1.6 * v_air * (l_m + (pi / 2) * sqrt(a_max_m2 / pi)))) |> 
  dplyr::select(-a_max_m2, -l_m, -sd_m2, -pore_width_max) |> 
  mutate(ss                = ss * 1e6,                 
         pore_length       = pore_length * 1000,      
         guard_cell_length = guard_cell_length * 1000, 
         guard_cell_width  = guard_cell_width * 1000)



## Combine leaf traits summary total wide -----
leaf_traits_individual_total_w <- leaf_traits_individual |>
  left_join(stomata_individual, by = join_by(id == id, ind == ind, species == species)) |> 
  filter(species != "LONESP")

na_inds <- leaf_traits_individual |> 
  filter(if_any(everything(), is.na))

## Combine leaf traits summary total long -----
leaf_traits_individual_total_l <- leaf_traits_individual_total_w |> 
  pivot_longer(cols = c(larea:gmax), values_to = "value", names_to = "trait")

# ANALYSIS #####################################################################
## Not needed

# VISUALIZE ###################################################################
## Not needed

# EXPORT ###################################################################
## Tables ------
write_csv(leaf_traits_individual_total_w, "data/processed/anato_morpho_traits_total_w.csv")
write_csv(leaf_traits_individual_total_l, "data/processed/anato_morpho_traits_total_l.csv")





