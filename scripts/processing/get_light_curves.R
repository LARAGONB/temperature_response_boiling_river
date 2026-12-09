################################################################################
# Extraction of parameters of photosynthetic light response curves 
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: October 19, 2026
#
# Description
# This code extracts the data from the measured light-response curves with the 
# Li-6800
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("tidyverse", "nls.multstart", "hms",
          "zoo", "multcomp", "multcompView", "modelsummary",
          "car", "scales", "emmeans", "performance",
          "MuMIn", "ggeffects", "ggrepel",
          "ggtext","janitor", "cowplot", "photosynthesisLRC", "rstatix",
          "flextable")

# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
all_lc_files <- list.files(path = "data/raw/light_curves_raw", 
                            pattern = "^[^.]+$", 
                            recursive = TRUE, 
                            full.names = TRUE)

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

## Load functions -------------------------------------------------------------------
### Read 6800 data---
read_6800 <- function(filename) {
  raw_input <- readLines(filename)
  
  # Find the first [Data] section
  data_line <- grep("\\[Data\\]", raw_input)
  if (length(data_line) == 0) {
    warning(paste("[Data] section not found in", filename, "- skipping!"))
    return(NULL)
  }
  
  # Grab data
  data_start <- data_line + 2
  block <- raw_input[data_start:length(raw_input)] 
  
  # Remove instrument messages if desired
  block <- block[!grepl("Stability Definition", block)]
  
  # Remove units line (second line); block[1] is the header
  if (length(block) > 1) block <- block[-2]
  
  # Read as tab-separated data frame
  data <- read_tsv(I(paste(block, collapse = "\n")), 
                   col_types = cols(.default = "c"), 
                   show_col_types = FALSE)
  data$filename <- filename
  return(data)
}

# PROCESSING ###################################################################
## COMBINED RAW TABLE ##########
### Read all the light response curves -----
licor_lc_raw <- lapply(all_lc_files, read_6800)

### Combine all the lc in one dataset ----
licor_lc_combine <- bind_rows(licor_lc_raw) |> 
  clean_names() |> 
  type_convert(guess_integer = FALSE,  
               na = c("", "NA", "nan", "NaN", "None", "-", "--:--:--")) |> 
  mutate(ind = as.numeric(ind))

### Create id_1 and id_2 to find mistmatches between the filename and the ind and species entered ----
licor_lc_combine_1 <- licor_lc_combine |>
  mutate(
    ind_2   = as.numeric(str_match(filename, "_(\\d+)")[, 2]),
    species = str_match(filename, "\\d+_([A-Za-z]+)")[, 2],
    id_1    = str_c(ind_2, species, sep = "_"),
    ind     = if_else(id_1 == "61_TETMAC", 61, ind),
    id_2    = str_c(ind, species, sep = "_"),
    .after  = species)

### Remove columns used to find mistmatches ----
mismatch <- licor_lc_combine_1 |> filter(ind != ind_2 | id_1 != id_2) |> distinct(filename, ind, ind_2)
if (nrow(mismatch) > 0) { print(mismatch); stop("ID mismatches between filename and logged ind") }
mismatch

### Fix individual error, create replicate column, create A and PARi to use in the nls results function of photosynthesisLRC
licor_lc_combine_f <-  licor_lc_combine_1 |> 
  select(-ind_2, -id_2) |> 
  rename(id = id_1) |> 
  group_by(species) |> 
  mutate(
    replicate = match(ind, unique(ind)),
    .after = id) |> 
  ungroup() |> 
  mutate(
    A = a,
    PARi = qin)

### Organize the long version table ------
range(licor_lc_combine_f$PARi)
unique(licor_lc_combine_f$PARi)
setpoints <- c(0, 10, 50, 100, 200, 250, 400, 500, 600, 800, 900, 1000, 1200, 1400,  1500, 1800)

lc_long <- licor_lc_combine_f |>
  mutate(
    PARi = setpoints[map_int(PARi, \(x) which.min(abs(setpoints - x)))],
    species_short = species_lookup[species]) |>
  dplyr::select(ind, species, species_short, id, replicate, A, PARi, qin) |> 
  group_by(ind, species, species_short, id, replicate, PARi) |> 
  summarize(A = mean(A, na.rm = TRUE), .groups = "drop")


# ANALYSIS #####################################################################
## Not needed here

# VISUALIZE #####################################################################
## Check plots before fitting
licor_lc_combine_f |>
  group_by(ind) |>
  mutate(step = row_number()) |>
  ungroup() |>
  ggplot(aes(PARi, A, label = step)) +
  geom_point() +
  geom_text(nudge_y = 0.3, size = 2.5) +
  facet_wrap(~ species + ind, scales = "free_y")

# Export ########################################################################
## Data -----
write_csv(licor_lc_combine_f, "data/processed/lrc_complete_table.csv")
write_csv(lc_long, "data/processed/lrc_long_analysis.csv")


