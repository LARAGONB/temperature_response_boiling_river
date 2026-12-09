################################################################################
# SMALL ANALYSIS OF ALL TRAITS
################################################################################
# 
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date: October 27. 2026
#
# Description: This code does a small analysis of all the traits in order to get
# mean values across species, density plots and tables for the papers
#
################################################################################

# SET UP #######################################################################
## Load packages ----------------------------------------------------------------
pkgs <- c("multcomp", "ggridges", "flextable", "scales", "ggtext", "rstatix", 
          "performance", "fixest", "emmeans", "multcompView", "car",
          "cowplot", "patchwork", "tidyverse", "glmmTMB")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

source("theme_trc_br.R")
trc_br <- trc_br_setup("paper_panels")

## Load data --------------------------------------------------------------------
ind_table <- read_rds("data/processed/total_traits_w.rds") |> 
  mutate(
    species = fct_reorder(species, species_mean_temp, .fun = mean, na.rm = TRUE),
    species_short = fct_reorder(species_short, species_mean_temp, .fun = mean, na.rm = TRUE))

species_temp <- ind_table |> 
  select(species, species_mean_temp) |>  distinct()

ind_table_l <- ind_table |> 
  pivot_longer(height:vcmax, names_to = "trait", values_to = "values")

fitted_pawar <- read_csv("data/processed/predicted_pawar_trc.csv") |> 
  left_join(ind_table |> select(species_short, species_mean_temp) |> distinct(), by = join_by(species_short)) |> 
  mutate(
    species_short = fct_reorder(species_short, species_mean_temp, .fun = mean))

## Load functions ---------------------------------------------------------------
plot_species_ridge <- function(data, var, x_lab, traits, breaks_n, nrow_f = 1) {
  data |> 
    ggplot(aes(x = {{ var }}, y = species_short, fill = species_short)) +
    geom_density_ridges(scale = 0.9, rel_min_height = 0.01,
                        colour = "white", linewidth = 0.3,
                        quantile_lines = TRUE, quantiles = 2) +
    scale_fill_viridis_d(option = "plasma", end = 0.9, guide = "none") +
    scale_y_discrete(limits = rev) +
    scale_x_continuous(breaks = breaks_pretty(n = breaks_n)) +
    facet_wrap(~ trait, scale = "free_x", nrow = nrow_f,
               labeller = as_labeller(figure_label_lookup[traits])) +
    labs(x = NULL, y = NULL) +
    theme_ridges_trc_br(trc_br) +
    theme(
      panel.border = element_rect(color = "black"),
      strip.text  = element_markdown(face = "bold", size = trc_br$text * 0.85),
      axis.text.y = element_text(face = "italic"),
      panel.spacing.x = unit(3, "mm"))
}

plot_trait <- function(traits_table, plot_letters, trait_name) {
  ggplot() +
    geom_boxplot(data = traits_table,
                 aes(x = species, y = .data[[trait_name]],
                     color = species_mean_temp, fill = species_mean_temp),
                 alpha = 0.5, linewidth = trc_br$line * 0.6,
                 outlier.shape = NA) +
    geom_jitter(data = traits_table,
                aes(x = species, y = .data[[trait_name]], color = species_mean_temp),
                width = 0.15, alpha = 0.6, size = trc_br$point * 0.5) +
    geom_text(data = plot_letters |> filter(trait == trait_name, !is.na(letter)),
              aes(x = species, y = y_pos, label = letter), 
              vjust = -0.1,                                    
              size = trc_br$geom_text, 
              inherit.aes = FALSE) +
    scale_color_viridis_c(name = "Mean annual temperature (°C)", 
                          option = "plasma", end = 0.9) +
    scale_fill_viridis_c(name = "Mean annual temperature (°C)", 
                         option = "plasma", end = 0.9) +
    scale_y_continuous(breaks = pretty_breaks(n = 5),
                       expand = expansion(mult = c(0.05, 0.2))) +
    scale_x_discrete(labels = species_labels) +
    labs(
      x = NA_character_,
      y = figure_label_lookup[trait_name]) +
    guides(
      color    = guide_colorbar(
        title.position = "top",
        barwidth       = unit(5, "cm"),
        barheight      = unit(0.3, "cm"),
        order          = 1),
      fill    = guide_colorbar(
        title.position = "top",
        barwidth       = unit(5, "cm"),
        barheight      = unit(0.3, "cm"),
        order          = 1)) +
    theme(axis.text.x     = element_text(angle = 45, hjust = 1, face = "italic", 
                                         size = trc_br$text * 0.9),
          axis.title.y    = element_markdown(),
          axis.title.x    = element_blank(),
          legend.position = "bottom",
          legend.box      = "horizontal")
}


theme_top <- theme(axis.text.x = element_blank(), 
                   # axis.ticks.x = element_blank(), 
                   legend.position = "none", 
                   plot.margin = margin(t = 5, r = 5, b = 2, l = 5, unit = "pt"))

theme_bottom <- theme(legend.position = "none",
                      plot.margin = margin(t = 2, r = 5, b = 5, l = 5, unit = "pt"))

## Margin relative to Topt 
plot_margin_forest <- function(ref, show_y = TRUE) {
  p <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = trc_br$line) +
    geom_jitter(data = margin_long |> filter(reference == ref),
                aes(x = margin, y = species, color = species_mean_temp),
                height = 0.15, alpha = 0.5, size = trc_br$point * 0.5) +
    geom_linerange(data = margin_ci |> filter(reference == ref),
                   aes(y = species, xmin = mean - ci, xmax = mean + ci,
                       color = species_mean_temp),
                   linewidth = trc_br$line * 1.5) +
    geom_point(data = margin_ci |> filter(reference == ref),
               aes(x = mean, y = species, color = species_mean_temp),
               size = trc_br$point) +
    scale_color_viridis_c(name = "Mean annual temperature (°C)",
                          option = "plasma", end = 0.9) +
    scale_x_continuous(breaks = pretty_breaks(n = 5),
                       expand = expansion(mult = c(0.12, 0.05))) +
    scale_y_discrete(limits = rev, labels = species_labels) +
    labs(x = figure_label_lookup[ref], y = NULL) +
    guides(color = guide_colorbar(title.position = "top",
                                  barwidth       = unit(5, "cm"),
                                  barheight      = unit(0.3, "cm"))) +
    theme(axis.text.y     = element_text(face = "italic"),
          axis.title.x    = element_markdown(),
          legend.position = "bottom")
  
  if (show_y == FALSE) {
    p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  }
  p
}


## Load lookups ----------------------------------------------------------------
species_labels <- ind_table |>
  distinct(species, species_short) |>
  with(setNames(as.character(species_short), as.character(species)))

table_label_lookup <- c(
  species_short     = "Species",
  height            = "Height (m)",
  dbh               = "DBH (cm)",
  mat               = "MAT (°C)",
  tmax_daily        = "Tmax daily (°C)",
  tmax_peak         = "Warmest-month Tmax (°C)",
  tmax_dry          = "Tmax dry season (°C)",
  tmean_dry         = "Tmean dry season (°C)",
  tmean_wet         = "Tmean wet season (°C)",
  mat_excl2025      = "MAT excl. 2025 (°C)",
  river_distance    = "Distance to river (m)",
  larea             = "Larea (cm²)",
  lma               = "LMA (g m⁻²)",
  ldmc              = "LDMC (mg g⁻¹)",
  lthickness        = "Lthickness (mm)",
  chl               = "[Chl] (µmol m⁻²)",
  sd                = "SD (mm⁻²)",
  ss                = "SS (µm²)",
  pore_length       = "Pore length (µm)",
  guard_cell_length = "Guard cell length (µm)",
  guard_cell_width  = "Guard cell width (µm)",
  saf               = "SAF",
  spi               = "SPI",
  gmax              = "gsmax (mol m⁻² s⁻¹)",
  topt              = "TOpt (°C)",
  aopt              = "AOpt (µmol m⁻² s⁻¹)",
  e                 = "EA (eV)",
  eh                = "ED (eV)",
  breadth_50        = "TBreadth50 (°C)",
  breadth_80        = "TBreadth80 (°C)",
  tmax_80           = "TMax80 (°C)",
  tmax_cr           = "TMax (°C)",
  tsm_cr            = "TSM (°C)",
  vcmax             = "V̂cMax (µmol m⁻² s⁻¹)",
  margin_mat       = "TOpt - MAT",
  margin_tmax_peak = "TOpt - WMMT"
  )


figure_label_lookup <- c(
  species_short     = "Species",
  height            = "Height (m)",
  dbh               = "DBH (cm)",
  mat               = "MAT (°C)",
  tmax_daily        = "Tmax daily (°C)",
  tmax_peak         = "Warmest-month Tmax (°C)",
  tmax_dry          = "Tmax dry season (°C)",
  tmean_dry         = "Tmean dry season (°C)",
  tmean_wet         = "Tmean wet season (°C)",
  mat_excl2025      = "MAT excl. 2025 (°C)",
  river_distance    = "Distance to river (m)",
  larea             = "Larea (cm²)",
  lma               = "LMA (g m⁻²)",
  ldmc              = "LDMC (mg g⁻¹)",
  lthickness        = "Lthickness (mm)",
  chl               = "[Chl] (µmol m⁻²)",
  sd                = "SD (mm⁻²)",
  ss                = "SS (µm²)",
  pore_length       = "Pore length (µm)",
  guard_cell_length = "Guard cell length (µm)",
  guard_cell_width  = "Guard cell width (µm)",
  saf               = "SAF",
  spi               = "SPI",
  gmax              = "g<sub>smax</sub> (mol m⁻² s⁻¹)",
  topt              = "T<sub>Opt</sub> (°C)",
  aopt              = "A<sub>Opt</sub> (µmol m⁻² s⁻¹)",
  e                 = "E<sub>A</sub> (eV)",
  eh                = "E<sub>D</sub> (eV)",
  breadth_50        = "T<sub>Breadth,50</sub> (°C)",
  breadth_80        = "T<sub>Breadth,80</sub> (°C)",
  tmax_80           = "T<sub>Max80</sub> (°C)",
  tmax_cr           = "T<sub>Max</sub> (°C)",
  tsm_cr            = "TSM (°C)",
  vcmax             = "V̂<sub>cMax</sub> (µmol m⁻² s⁻¹)",
  margin_mat       = "T<sub>Opt</sub> − MAT (°C)",
  margin_tmax_peak = "T<sub>Opt</sub> − WMMT (°C)")

# PROCESSING ###################################################################
## Summary -----
ind_table |> 
  summarise(across(c(height:vcmax),
                   list(mean = \(x) mean(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
            .by = species_short) |> 
  arrange(species_short)

summary_all <- ind_table_l |> 
  summarise(n    = sum(!is.na(values)),
            mean = mean(values, na.rm = TRUE),
            sd   = sd(values, na.rm = TRUE),
            .by  = c(species_short, trait)) |> 
  mutate(label = sprintf("%.2f ± %.2f", mean, sd)) |> 
  dplyr::select(species_short, trait, label) |> 
  pivot_wider(names_from = trait, values_from = label) |> 
  arrange(species_short); summary_all |> 
  print(width = Inf)

## Leaf traits ----
### Anatomy -----
traits_anatomy <- c("sd", "ss", "saf", "spi", "gmax")
t_anatomy <- ind_table_l |> 
  filter(trait %in% traits_anatomy) |> 
  mutate(trait = fct_relevel(trait, traits_anatomy))

t_anatomy |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = trait)

t_anatomy |> 
  # filter(trait %in% c("tmax_cr", "breadth_50", "breadth_80")) |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = c(trait, species)) |> 
  group_by(trait) |> 
  arrange(values_mean, .by_group = TRUE) |> print(n = 100)

leaf_anatomy <- summary_all |> 
  dplyr::select(species_short, sd, ss, saf, spi, gmax) |> 
  flextable() |> 
  set_header_labels(values = as.list(table_label_lookup)) |> 
  autofit(); leaf_anatomy

### Morphology -----
traits_morphology <- c("larea", "lma", "ldmc", "lthickness", "chl")
t_morphology <- ind_table_l |> 
  filter(trait %in% traits_morphology) |> 
  mutate(trait = fct_relevel(trait, traits_morphology))

t_morphology |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = trait)

t_morphology |> 
  # filter(trait %in% c("tmax_cr", "breadth_50", "breadth_80")) |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = c(trait, species)) |> 
  group_by(trait) |> 
  arrange(values_mean, .by_group = TRUE) |> print(n = 100)

leaf_morphology <- summary_all |> 
  dplyr::select(species_short, larea, lma, ldmc, lthickness, chl) |> 
  flextable() |> 
  set_header_labels(values = as.list(table_label_lookup)) |> 
  autofit(); leaf_morphology

### Temperature response curves ----------
traits_trc <- c("topt", "aopt", "e", "eh", "breadth_50", "breadth_80", "tmax_cr", "tsm_cr", "vcmax")
t_trc <- ind_table_l |> 
  filter(trait %in% traits_trc) |> 
  mutate(trait = fct_relevel(trait, traits_trc))

t_trc |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = trait)

t_trc |> 
  # filter(trait %in% c("tmax_cr", "breadth_50", "breadth_80")) |> 
  summarise(
    across(values, list(min  = \(x) min(x, na.rm = TRUE), 
                        mean = \(x) mean(x, na.rm = TRUE), 
                        max  = \(x) max(x, na.rm = TRUE),
                        sd   = \(x) sd(x, na.rm = TRUE))),
    .by = c(trait, species)) |> 
  group_by(trait) |> 
  arrange(values_mean, .by_group = TRUE) |> print(n = 100)


leaf_trc <- summary_all |> 
  dplyr::select(species_short, topt, aopt, e, eh, breadth_50, breadth_80, tmax_cr, tsm_cr, vcmax) |> 
  flextable() |> 
  set_header_labels(values = as.list(table_label_lookup)) |> 
  autofit(); leaf_trc

#### CI Topt ----------
topt_ci_table <- ind_table |>
  group_by(species, species_short) |>
  summarise(
    n_ind      = n(),
    mean_topt  = mean(topt, na.rm = TRUE),
    sd_topt    = sd(topt, na.rm = TRUE),
    se_topt    = sd_topt / sqrt(n_ind),
    ci_mult    = qt(0.975, df = n_ind - 1),
    ci_lower   = mean_topt - ci_mult * se_topt,
    ci_upper   = mean_topt + ci_mult * se_topt,
    .groups = "drop"
  )

## Margin -----
ind_margin <- ind_table |> 
  filter(!is.na(topt)) |> 
  mutate(margin_mat       = topt - mat,
         margin_tmax_peak = topt - tmax_peak)

margin_long <- ind_margin |> 
  pivot_longer(c(margin_mat, margin_tmax_peak),
               names_to = "reference", values_to = "margin")

margin_overall <- margin_long |> 
  summarise(n         = sum(!is.na(margin)),
            n_above   = sum((margin > 0) == TRUE, na.rm = TRUE),
            pct_above = round(100 * n_above / n, 1),
            .by = reference); margin_overall

margin_ci <- margin_long |> 
  summarise(n    = sum(!is.na(margin)),
            mean = mean(margin, na.rm = TRUE),
            sd   = sd(margin, na.rm = TRUE),
            se   = sd / sqrt(n),
            ci   = qt(0.975, df = n - 1) * se,
            .by  = c(reference, species, species_short, species_mean_temp))

margin_table <- margin_ci |> 
  left_join(margin_long |> 
              summarise(n_above = sum((margin > 0) == TRUE, na.rm = TRUE),
                        .by = c(reference, species)),
            by = join_by(reference, species)) |> 
  mutate(above = str_c(n_above, "/", n),
         mean  = round(mean, 2),
         sd    = round(sd, 2),
         reference = unname(table_label_lookup[reference])) |> 
  arrange(reference, species) |> 
  dplyr::select(reference, species_short, above, mean, sd) |> 
  flextable() |> 
  set_header_labels(reference = "Reference", species_short = "Species",
                    above = "n above Topt", mean = "Mean (°C)", sd = "SD (°C)") |> 
  autofit(); margin_table

# ANALYSIS #####################################################################
## Compare values from individuals with and without temperature-response curve traits ----
mat_check <- ind_table |> 
  mutate(has_trc = !is.na(topt))

### Overall
mat_check |> 
  group_by(has_trc) |> 
  summarise(n = n(),
            mat_mean = mean(mat, na.rm = TRUE),
            mat_min  = min(mat, na.rm = TRUE),
            mat_max  = max(mat, na.rm = TRUE))

### By species
mat_check |> 
  group_by(species_short, has_trc) |> 
  summarise(n = n(),
            mat_mean = mean(mat, na.rm = TRUE),
            mat_min  = min(mat, na.rm = TRUE),
            mat_max  = max(mat, na.rm = TRUE), .groups = "drop") |> 
  print(n = Inf)

### Simple test
wilcox.test(mat ~ has_trc, data = mat_check)

## Models -----
### Anatomy ------
options(scipen = 999)
log_traits <- c("sd", "ss", "saf", "spi", "larea", "lma", "lthickness", "chl", "eh")

anatomy_models <- t_anatomy |> 
  mutate(values = if_else(trait %in% log_traits, log(values), values)) |> 
  nest(data = -trait) |> 
  mutate(
    model      = map(data, \(x) feols(values ~ species, x, vcov = "hetero")),
    tidied     = map(model, broom::tidy),
    glanced    = map(model, broom::glance),
    f          = map_dbl(model, \(x) fitstat(x, "f")$f$stat),
    df         = map_chr(model, \(x) paste(fitstat(x, "f")$f$df1, fitstat(x, "f")$f$df2)),
    p_value    = map_dbl(model, \(x) fitstat(x, "f")$f$p),
    ar2        = map_dbl(model, \(x) fitstat(x, "ar2")$ar2),
    m_emmeans  = map2(model, data, \(m, d) emmeans(m, specs = "species", data = d)),
    cld_df     = map(m_emmeans, \(x) {
      cld_obj <- cld(x, Letters = letters, adjust = "bh")
      as_tibble(cld_obj)}),
    resid_df   = map2(model, data, \(m, d) {
      d_clean <- d |> filter(!is.na(values), !is.na(species))
      d_clean |> mutate(resid = resid(m))}),
    gh_model   = map(data, \(x) rstatix::pairwise_t_test(x, values ~ species,
                                                         pool.sd = FALSE,
                                                         p.adjust.method = "BH")),
    pvals_gh   = map(gh_model, \(x) setNames(x$p.adj, paste(x$group1, x$group2, sep = "-"))),
    gh_letters = map(pvals_gh, \(p) multcompLetters(p, threshold = 0.05)$Letters),
    shapiro    = map_dbl(resid_df, \(x) shapiro.test(x$resid)$p.value),
    levene     = map_dbl(resid_df, \(x) leveneTest(resid ~ as.factor(species), x)$`Pr(>F)`[1])
  )

walk(anatomy_models$model, \(x) print(check_model(x)))
anatomy_models$p_value

anatomy_pletters <- anatomy_models |> 
  dplyr::select(trait, gh_letters) |> 
  unnest_longer(gh_letters, values_to = "letter", indices_to = "species") |> 
  left_join(t_anatomy |> 
              group_by(species, trait) |> 
              summarize(y_max = max(values, na.rm = TRUE)), by = join_by(trait, species)) |> 
  left_join(species_temp, by = join_by(species)) |> 
  mutate(species = fct_reorder(species, species_mean_temp, .fun = mean),
         y_range = max(y_max) - min(y_max), .by = trait) |> 
  mutate(y_pos = y_max + 0.05 * y_range); anatomy_pletters



### Morphology ------     
options(scipen = 999)
morphology_models <- t_morphology |>
  mutate(values = if_else(trait %in% log_traits, log(values), values)) |> 
  nest(data = -trait) |> 
  mutate(
    model      = map(data, \(x) feols(values ~ species, x, vcov = "hetero")),
    tidied     = map(model, broom::tidy),
    glanced    = map(model, broom::glance),
    f          = map_dbl(model, \(x) fitstat(x, "f")$f$stat),
    df         = map_chr(model, \(x) paste(fitstat(x, "f")$f$df1, fitstat(x, "f")$f$df2)),
    p_value    = map_dbl(model, \(x) fitstat(x, "f")$f$p),
    ar2        = map_dbl(model, \(x) fitstat(x, "ar2")$ar2),
    m_emmeans  = map2(model, data, \(m, d) emmeans(m, specs = "species", data = d)),
    cld_df     = map(m_emmeans, \(x) {
      cld_obj <- cld(x, Letters = letters, adjust = "bh")
      as_tibble(cld_obj)}),
    resid_df   = map2(model, data, \(m, d) {
      d_clean <- d |> filter(!is.na(values), !is.na(species))
      d_clean |> mutate(resid = resid(m))}),
    gh_model   = map(data, \(x) rstatix::pairwise_t_test(x, values ~ species,
                                                         pool.sd = FALSE,
                                                         p.adjust.method = "BH")),
    pvals_gh   = map(gh_model, \(x) setNames(x$p.adj, paste(x$group1, x$group2, sep = "-"))),
    gh_letters = map(pvals_gh, \(p) multcompLetters(p, threshold = 0.05)$Letters),
    shapiro    = map_dbl(resid_df, \(x) shapiro.test(x$resid)$p.value),
    levene     = map_dbl(resid_df, \(x) leveneTest(resid ~ as.factor(species), x)$`Pr(>F)`[1])
  )

morphology_models |>  print(width = Inf)

walk(morphology_models$model, \(x) print(check_model(x)))

morphology_models$gh_letters; morphology_models$cld_df

morphology_pletters <- morphology_models |> 
  dplyr::select(trait, gh_letters) |> 
  unnest_longer(gh_letters, values_to = "letter", indices_to = "species") |> 
  left_join(t_morphology |> 
              group_by(species, trait) |> 
              summarize(y_max = max(values, na.rm = TRUE)), by = join_by(trait, species)) |> 
  left_join(species_temp, by = join_by(species)) |> 
  mutate(species = fct_reorder(species, species_mean_temp, .fun = mean),
         y_range = max(y_max) - min(y_max), .by = trait) |> 
  mutate(y_pos = y_max + 0.05 * y_range); morphology_pletters

### trc ------
options(scipen = 999)
trc_models <- t_trc |>
  mutate(values = if_else(trait %in% log_traits, log(values), values)) |> 
  nest(data = -trait) |> 
  mutate(
    model      = map(data, \(x) feols(values ~ species, x, vcov = "hetero")),
    tidied     = map(model, broom::tidy),
    glanced    = map(model, broom::glance),
    f          = map_dbl(model, \(x) fitstat(x, "f")$f$stat),
    df         = map_chr(model, \(x) paste(fitstat(x, "f")$f$df1, fitstat(x, "f")$f$df2)),
    p_value    = map_dbl(model, \(x) fitstat(x, "f")$f$p),
    ar2        = map_dbl(model, \(x) fitstat(x, "ar2")$ar2),
    m_emmeans  = map2(model, data, \(m, d) emmeans(m, specs = "species", data = d)),
    cld_df     = map(m_emmeans, \(x) {
      cld_obj <- cld(x, Letters = letters, adjust = "bh")
      as_tibble(cld_obj)}),
    resid_df   = map2(model, data, \(m, d) {
      d_clean <- d |> filter(!is.na(values), !is.na(species))
      d_clean |> mutate(resid = resid(m))}),
    gh_model   = map(data, \(x) rstatix::pairwise_t_test(x, values ~ species,
                                                         pool.sd = FALSE,
                                                         p.adjust.method = "BH")),
    pvals_gh   = map(gh_model, \(x) setNames(x$p.adj, paste(x$group1, x$group2, sep = "-"))),
    gh_letters = map(pvals_gh, \(p) multcompLetters(p, threshold = 0.05)$Letters),
    shapiro    = map_dbl(resid_df, \(x) shapiro.test(x$resid)$p.value),
    levene     = map_dbl(resid_df, \(x) leveneTest(resid ~ as.factor(species), x)$`Pr(>F)`[1])
  )
trc_models |> print(width = Inf)

walk(trc_models$model, \(x) print(check_model(x)))

trc_models$gh_letters; trc_models$cld_df

trc_pletters <- trc_models |> 
  dplyr::select(trait, gh_letters) |> 
  unnest_longer(gh_letters, values_to = "letter", indices_to = "species") |> 
  left_join(t_trc |> 
              group_by(species, trait) |> 
              summarize(y_max = max(values, na.rm = TRUE)), by = join_by(trait, species)) |> 
  left_join(species_temp, by = join_by(species)) |> 
  mutate(letter = if_else(trait %in% c("aopt", "e", "tsm_cr"), NA_character_, letter),
         species = fct_reorder(species, species_mean_temp, .fun = mean),
         y_range = max(y_max) - min(y_max), .by = trait) |> 
  mutate(y_pos = y_max + 0.05 * y_range); trc_pletters

### margin ----
m_margin_mat  <- glmmTMB(margin_mat ~ 1 + (1 | species), data = ind_margin)
m_margin_tmax <- glmmTMB(margin_tmax_peak ~ 1 + (1 | species), data = ind_margin)

margin_models <- tibble(
  reference = c("margin_mat", "margin_tmax_peak"),
  model     = list(m_margin_mat, m_margin_tmax)) |> 
  mutate(
    estimate   = map_dbl(model, \(m) fixef(m)$cond[[1]]),
    ci         = map(model, \(m) confint(m, parm = "beta_")),
    lower      = map_dbl(ci, \(x) x[1, 1]),
    upper      = map_dbl(ci, \(x) x[1, 2]),
    z          = map_dbl(model, \(m) coef(summary(m))$cond[1, "z value"]),
    p_value    = map_dbl(model, \(m) coef(summary(m))$cond[1, "Pr(>|z|)"]),
    species_sd = map_dbl(model, \(m) attr(VarCorr(m)$cond$species, "stddev")[[1]]),
    resid_sd   = map_dbl(model, \(m) sigma(m))) |> 
  dplyr::select(reference, estimate, lower, upper, z, p_value, species_sd, resid_sd)
margin_models

# VISUALIZE ####################################################################
## Anatomy ----
ridge_lanatomy    <- plot_species_ridge(t_anatomy,    values, "Values", traits_anatomy, 3, nrow_f = 2); ridge_lanatomy

p_ss   <- plot_trait(ind_table, anatomy_pletters, "ss") + theme_top; p_ss
p_sd   <- plot_trait(ind_table, anatomy_pletters, "sd") + theme_top; p_sd
p_saf  <- plot_trait(ind_table, anatomy_pletters, "saf") + theme_top; p_saf
p_spi  <- plot_trait(ind_table, anatomy_pletters, "spi") + theme_bottom; p_spi
p_gmax <- plot_trait(ind_table, anatomy_pletters, "gmax") + theme_bottom; p_gmax

plots_anatomy <- c(p_ss, p_sd, p_saf, p_spi, p_gmax)

plots_anatomy_f <- (
  wrap_plots(plots_anatomy, ncol = 3) + guide_area() +
    plot_layout(design = "ABC\nDEF",
                guides = "collect",
                heights = c(1, 1)) +
    plot_annotation(tag_levels = "a",
                    tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        legend.position = "bottom",
        plot.margin = margin(2, 2, 3, 2))

## Morphology ----
ridge_lmorphology <- plot_species_ridge(t_morphology, values, "Values", traits_morphology, 3, nrow_f = 2); ridge_lmorphology

p_larea     <- plot_trait(ind_table, morphology_pletters, "larea") + theme_top; p_larea
p_lma       <- plot_trait(ind_table, morphology_pletters, "lma") + theme_top; p_lma
p_ldmc      <- plot_trait(ind_table, morphology_pletters, "ldmc") + theme_top; p_ldmc
p_lthickness <- plot_trait(ind_table, morphology_pletters, "lthickness") + theme_bottom; p_lthickness
p_chl       <- plot_trait(ind_table, morphology_pletters, "chl") + theme_bottom; p_chl

plots_morphology <- c(p_larea, p_lma, p_ldmc, p_lthickness, p_chl)

plots_morphology_f <- (
  wrap_plots(plots_morphology, ncol = 3) + guide_area() +
    plot_layout(design = "ABC\nDEF",
                guides = "collect",
                heights = c(1, 1)) +
    plot_annotation(tag_levels = "a",
                    tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        legend.position = "bottom",
        plot.margin = margin(2, 2, 3, 2))




## TRC ----
### Boxplot ----
ridge_ltrc        <- plot_species_ridge(t_trc, values, "Values", traits_trc, 3, nrow_f = 3); ridge_ltrc

p_topt      <- plot_trait(ind_table, trc_pletters, "topt") + theme_top; p_topt
p_aopt      <- plot_trait(ind_table, trc_pletters, "aopt") + theme_top; p_aopt
p_tmax_cr   <- plot_trait(ind_table, trc_pletters, "tmax_cr") + theme_top; p_tmax_cr
p_breadth50 <- plot_trait(ind_table, trc_pletters, "breadth_50") + theme_top; p_breadth50
p_breadth80 <- plot_trait(ind_table, trc_pletters, "breadth_80") + theme_top; p_breadth80
p_tsm_cr    <- plot_trait(ind_table, trc_pletters, "tsm_cr") + theme_top; p_tsm_cr
p_e         <- plot_trait(ind_table, trc_pletters, "e") + theme_bottom; p_e
p_eh        <- plot_trait(ind_table, trc_pletters, "eh") + theme_bottom; p_eh
p_vcmax     <- plot_trait(ind_table, trc_pletters, "vcmax") + theme_bottom; p_vcmax


plots_trc <- c(p_topt, p_aopt, p_tmax_cr, p_breadth50, p_breadth80, p_tsm_cr,
               p_e, p_eh, p_vcmax)

plots_trc_f <- (
  wrap_plots(plots_trc) + guide_area() +
    plot_layout(design = "ABC\nDEF\nGHI",
                guides = "collect",
                heights = c(1, 1, 1)) +
    plot_annotation(tag_levels = "a",
                    tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        legend.position = "bottom",
        plot.margin = margin(2, 2, 3, 2))


### Curves -----
trc_plot_spp <- ggplot() +
  geom_rect(
    data = topt_ci_table,
    aes(xmin = ci_lower, xmax = ci_upper, ymin = -Inf, ymax = Inf),
    fill = "grey70", alpha = 0.4, inherit.aes = FALSE) +
  geom_vline(
    data = topt_ci_table,
    aes(xintercept = mean_topt, linetype = ""),
    key_glyph = "path", color = "grey10", linewidth = trc_br$line * 1.5) +
  geom_vline(
    data = ind_table,
    aes(xintercept = species_mean_temp, color = species_mean_temp),
    linetype = "solid", linewidth = trc_br$line * 1.5) +
  geom_line(
    data = fitted_pawar,
    aes(x = tleaf , y = a_pred, group = id),
    color = "grey40", linewidth = trc_br$line * 0.6, alpha = 0.8) +
  scale_x_continuous(breaks = seq(15, 45, 5)) +
  scale_y_continuous(breaks = pretty_breaks(n = 6)) + 
  scale_linetype_manual(name = expression(bolditalic(T)[bold(Opt)]~bold("(°C)")),
                        values = "dotdash") +
  scale_color_viridis_c(name = "Mean annual temperature (°C)", 
                        option = "plasma", end = 0.9) +
  facet_wrap(~ species_short, scales = "free_y") +
  labs(
    x = "Leaf temperature (°C)",
    y = expression(Photosynthesis~(µmol~m^{-2}~s^{-1}))) +
  guides(
    color    = guide_colorbar(
      title.position = "top",
      barwidth       = unit(5, "cm"),
      barheight      = unit(0.3, "cm"),
      order          = 1),
    linetype = guide_legend(
      title.position = "top",
      keywidth       = unit(2, "cm"), 
      order          = 2)) +
  theme(legend.position = "bottom",
        legend.box      = "horizontal",
        strip.text      = element_text(face = "italic")); trc_plot_spp

## Margin relative to Topt ----
p_forest_mat  <- plot_margin_forest("margin_mat")
p_forest_tmax <- plot_margin_forest("margin_tmax_peak", show_y = FALSE)

plots_margin_forest <- (
  wrap_plots(p_forest_mat, p_forest_tmax, ncol = 2) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a",
                    tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag = element_text(face = "bold", size = trc_br$tag,
                                hjust = 0, vjust = 1),
        plot.tag.location = "panel",
        plot.tag.position = c(0.02, 0.98),
        legend.position = "bottom",
        plot.margin = margin(2, 2, 3, 2))

plots_margin_forest

# EXPORT #######################################################################
## Tables -----
landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))

save_as_docx(leaf_anatomy, path = "results/tables/leaf_anatomy.docx",     pr_section = landscape)
save_as_docx(leaf_morphology, path = "results/tables/leaf_morphology.docx",     pr_section = landscape)
save_as_docx(leaf_trc, path = "results/tables/leaf_trc.docx",     pr_section = landscape)
save_as_docx(margin_table, path = "results/tables/margin_topt.docx", pr_section = landscape)

## Figures ------
### Anatomy ----
save_fig(ridge_lanatomy, "ridge_lanatomy", trc_br, height_mm = 140)
save_fig(plots_anatomy_f, "plots_anatomy_f", trc_br, height_mm = 130)

### Morphology ----
save_fig(ridge_lmorphology, "ridge_lmorphology", trc_br, height_mm = 140)
save_fig(plots_morphology_f, "plots_morphology_f", trc_br, height_mm = 130)


### TRC -----
save_fig(ridge_ltrc, "ridge_ltrc", trc_br, height_mm = 210)
save_fig(plots_trc_f, "plots_trc_f", trc_br, height_mm = 190)
save_fig(trc_plot_spp, "trc_plot_spp", trc_br, height_mm = 170)

### Margin ----
save_fig(plots_margin_forest, "plots_margin_forest", trc_br, height_mm = 100)


