################################################################################
# COMBINE ALL TABLES WITH INDIVIDUALS VALUES
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: October 227. 2026
#
# Description: This code combines the values from all the other tables processing
# functional traits in order to obtained a full combined table avaiable to use
# and share
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
spp_dbh <- read_csv("data/raw/dbh_height.csv")

anato_morpho_w <- read_csv("data/processed/anato_morpho_traits_total_w.csv")

trc_vcmax_table <- read_csv("data/processed/trc_vcmax_table.csv")

individuals_temp_df <- read_csv("data/processed/individuals_temp_df.csv")

## Load lookups ----------------------------------------------------------------
### Species lookup ------
species_lookup <- c(
  "CEILUP" = "C. lupuna",
  "CHRARG" = "C. argenteum", 
  "CORNOD" = "C. nodosa",
  "GUAGRA" = "G. grandifolia",
  "HIMART" = "H. articulatus",
  "RANARM" = "R. armata",
  "TABUND" = "T. undulata",
  "TETMAC" = "T. macrophyllum",
  "TOURET" = "T. reticulata")


# PROCESSING ###################################################################
## Calculate mean dbh
dbh_table <- spp_dbh |> 
  rowwise() |> 
  mutate(dbh = mean(c(dbh_1, dbh_2, dbh_3), na.rm = TRUE)) |> 
  ungroup() |> 
  dplyr::select(-dbh_1, -dbh_2, -dbh_3)


## Combine leaf traits summary total wide -----
total_traits_w <-  dbh_table |> 
  filter(species %in% names(species_lookup)) |> 
  left_join(anato_morpho_w |>  dplyr::select(-ltoughness), by = join_by(ind, species)) |> 
  left_join(individuals_temp_df |> dplyr::select(-id), by = join_by(ind, species)) |> 
  left_join(trc_vcmax_table |>
              dplyr::select(ind, species, id,
                            topt, aopt, e, eh, breadth_50, breadth_80,
                            tmax_80, tmax_cr, tsm_cr, vcmax), by = join_by(ind, species, id)) |> 
  mutate(species_short = species_lookup[species], .after = species) |> 
  relocate(id, .before = ind) |> 
  relocate(c(species_full, species_short), .after = species) |> 
  relocate(c(latitude, longitude), .after = species_short)
  
total_traits_l <- total_traits_w |> 
  pivot_longer(height:vcmax, names_to = "trait", values_to = "values")

# ANALYSIS #####################################################################


# VISUALIZE ####################################################################
total_traits_l |> 
  ggplot(aes(x = values, colour = species)) +
  geom_density() +
  facet_wrap(~ trait, scales = "free")

total_traits_l |> 
  ggplot(aes(x = values)) +
  geom_histogram() +
  facet_wrap(~ trait, scales = "free")

# EXPORT #######################################################################
write_rds(total_traits_w, "data/processed/total_traits_w.rds")
write_rds(total_traits_l, "data/processed/total_traits_l.rds")
