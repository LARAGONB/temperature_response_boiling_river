################################################################################
# Gamma GLMM models of trc vs. anatomical/morphological values
################################################################################
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date: November 12, 2026
#
# Description: Script to identify relationships between anatomical/morphological
# traits and TRC traits
#
################################################################################

# SET UP #######################################################################
## Load packages ----------------------------------------------------------------
pkgs <- c("readr", "dplyr", "tidyverse", "nls.multstart", "hms", "caret",
          "pls", "see", "lme4", "lmerTest", "MuMIn", "car", "performance",
          "ggeffects", "glue", "cowplot", "broom.mixed", "ggtext", "patchwork",
          "glmmTMB", "flextable", "DHARMa")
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


## Load functions ---------------------------------------------------------------
### Gamma model ------
fit_gamma_traits <- function(df, trait_x, trait_y, lrt_cut = 0.1, min_n = 5) {
  raw <- df |>
    filter(!is.na(.data[[trait_x]]), !is.na(.data[[trait_y]])) |>
    mutate(species = droplevels(species))
  
  baseline_sd   <- sd(raw[[trait_x]], na.rm = TRUE)
  baseline_mean <- mean(raw[[trait_x]], na.rm = TRUE) 
  
  data <- raw |> 
    mutate(across(all_of(c(trait_x)), \(x) as.numeric(scale(x, center = T, scale = T))))
  
  
  formula <- reformulate(c(trait_x, "(1 | species)"), response = trait_y)
  hom  <- glmmTMB(formula, family = Gamma("log"), data = data) 
  enough <- (min(count(data, species)$n) >= min_n)
  
  het <- NULL; lrt_p <- NA_real_
  if (enough) {
    het   <- update(hom, dispformula = ~ species)
    lrt_p <- anova(hom, het)[["Pr(>Chisq)"]][2]
  }
  use_het <- !is.na(lrt_p) && lrt_p < lrt_cut
  m  <- if (use_het) het else hom
  
  cf <- summary(m)$coefficients$cond[trait_x, ]
  est <- cf["Estimate"] 
  se <- cf["Std. Error"]
  varcor <- attr(VarCorr(m)$cond$species, "stddev")["(Intercept)"]
  
  
  tibble(
    pairs      = paste(trait_y, trait_x, sep = "~"),
    trait_x    = trait_x,
    trait_y    = trait_y,
    model      = list(m),
    model_used = if_else(use_het, "heteroscedastic", "homoscedastic"),
    het_tested = enough, lrt_p,
    x_sd       = baseline_sd,
    slope      = est,
    z          = cf["z value"],
    chisq      = cf["z value"]^2,
    chisq_df   = 1,
    p          = cf["Pr(>|z|)"],
    pct_per_sd  = 100 * (exp(est) - 1),
    ci_low     = 100 * (exp(est - 1.96 * se) - 1),
    ci_high    = 100 * (exp(est + 1.96 * se) - 1),
    varcor     = varcor,
    n          = nobs(m),
    converged  = (m$sdr$pdHess == TRUE)) 
} 

### Model within and between -----
fit_gamma_traits_wb <- function(df, trait_x, trait_y, lrt_cut = 0.1, min_n = 5) {
  raw <- df |>
    filter(!is.na(.data[[trait_x]]), !is.na(.data[[trait_y]])) |>
    mutate(species = droplevels(species))
  
  sd_x       <- sd(raw[[trait_x]])
  grand_mean <- mean(raw[[trait_x]])
  
  data <- raw |>
    group_by(species) |>
    mutate(sp_mean = mean(.data[[trait_x]])) |>
    ungroup() |>
    mutate(x_within  = (.data[[trait_x]] - sp_mean) / sd_x,
           x_between = (sp_mean - grand_mean) / sd_x)
  
  form <- reformulate(c("x_within", "x_between", "(1 | species)"), response = trait_y)
  hom  <- glmmTMB(form, family = Gamma("log"), data = data)
  enough <- (min(count(data, species)$n) >= min_n)
  
  het <- NULL; lrt_p <- NA_real_
  if (enough == TRUE) {
    het   <- update(hom, dispformula = ~ species)
    lrt_p <- anova(hom, het)[["Pr(>Chisq)"]][2]
  }
  use_het <- !is.na(lrt_p) && lrt_p < lrt_cut
  m  <- if (use_het == TRUE) het else hom
  
  cf     <- summary(m)$coefficients$cond
  varcor <- attr(VarCorr(m)$cond$species, "stddev")["(Intercept)"]
  
  map(c(within = "x_within", among = "x_between"), \(term) {
    est <- cf[term, "Estimate"]
    se  <- cf[term, "Std. Error"]
    tibble(
      pairs        = paste(trait_y, trait_x, sep = "~"),
      effect       = if_else(term == "x_within", "within", "among"),
      trait_x      = trait_x,
      trait_y      = trait_y,
      model        = list(m),
      model_used   = if_else(use_het == TRUE, "heteroscedastic", "homoscedastic"),
      het_tested   = enough, lrt_p,
      x_sd         = sd_x,
      slope        = est,
      z            = cf[term, "z value"],
      p            = cf[term, "Pr(>|z|)"],
      pct_per_sd   = 100 * (exp(est) - 1),
      ci_low       = 100 * (exp(est - 1.96 * se) - 1),
      ci_high      = 100 * (exp(est + 1.96 * se) - 1),
      varcor       = varcor,
      n            = nobs(m),
      n_species    = n_distinct(data$species),
      converged    = (m$sdr$pdHess == TRUE))
  }) |> list_rbind()
}

### Species fixed model -----
fit_fixed_species <- function(df, trait_x, trait_y) {
  data <- df |>
    filter(!is.na(.data[[trait_x]]), !is.na(.data[[trait_y]])) |>
    mutate(species = droplevels(species),
           across(all_of(trait_x), \(x) as.numeric(scale(x))))
  
  form <- reformulate(c(trait_x, "species"), response = trait_y)
  m <- glmmTMB(form, family = Gamma("log"), dispformula = ~ species, data = data)
  
  cf  <- summary(m)$coefficients$cond[trait_x, ]
  est <- cf["Estimate"]
  se  <- cf["Std. Error"]
  
  tibble(
    pairs      = paste(trait_y, trait_x, sep = "~"),
    model      = list(m),
    slope      = est,
    p          = cf["Pr(>|z|)"],
    pct_per_sd = 100 * (exp(est) - 1),
    ci_low     = 100 * (exp(est - 1.96 * se) - 1),
    ci_high    = 100 * (exp(est + 1.96 * se) - 1),
    n          = nobs(m),
    converged  = (m$sdr$pdHess == TRUE))
}

### Slope check -----
slope_check_tt <- function(pair, models) {
  mt      <- models |> filter(pairs == pair)
  trait_x <- mt$trait_x
  d       <- mt$model[[1]]$frame
  
  m_int   <- update(mt$model[[1]], data = d)
  m_slope <- update(
    m_int,
    formula = as.formula(paste(". ~ . - (1 | species) + (1 +", trait_x, "| species)")),
    data    = d)
  
  tibble(
    pairs       = pair,
    p_slope_var = anova(m_int, m_slope)[["Pr(>Chisq)"]][2],
    dAIC        = AIC(m_int) - AIC(m_slope),
    pd_hess     = (m_slope$sdr$pdHess == TRUE))
}

### Make plot ------
make_trait_plot <- function(df, models, trait_x, trait_y, q_cut = 0.1) {
  raw <- df |>
    filter(!is.na(.data[[trait_x]]), !is.na(.data[[trait_y]])) |>
    mutate(species = droplevels(species))
  
  baseline_sd   <- sd(raw[[trait_x]])
  baseline_mean <- mean(raw[[trait_x]])
  
  data <- raw |>
    mutate(across(all_of(trait_x), \(x) as.numeric(scale(x))))
  
  pair <- paste(trait_y, trait_x,  sep = "~")
  
  model_table <- models |> filter(pairs %in% pair)
  
  # Same model that was reported in the table
  m <- model_table |> pull(model) |>  pluck(1)
  
  # Fit per species
  nd_sp <- data |>
    group_by(species, species_short) |>
    reframe("{trait_x}" := seq(min(.data[[trait_x]]), max(.data[[trait_x]]), length.out = 30))
  
  nd_sp$fit <- predict(m, newdata = nd_sp, type = "response", re.form = NULL)
  
  # Population-level prediction (random effect set to zero), CI on the link scale
  nd <- tibble("{trait_x}" := seq(min(data[[trait_x]]), max(data[[trait_x]]), length.out = 100),
               species = factor(levels(data$species)[1], levels = levels(data$species)))
  
  pr <- predict(m, newdata = nd, type = "link", re.form = NA, se.fit = TRUE)
  nd <- nd |>
    mutate(fit  = exp(pr$fit),
           low  = exp(pr$fit - 1.96 * pr$se.fit),
           high = exp(pr$fit + 1.96 * pr$se.fit))
  
  supported <- (model_table$q_bh < q_cut) == TRUE
  
  label <- paste0(
    "", sprintf("%+.1f", model_table$pct_per_sd), "% per SD ",
    "[", sprintf("%.1f", model_table$ci_low), ", ", sprintf("%.1f", model_table$ci_high), "]<br>",
    "p ", ifelse(model_table$p < 0.001, "< 0.001", sprintf("= %.3f", model_table$p)),
    " - q<sub>BH</sub> ", ifelse(model_table$q_bh < 0.001, "< 0.001", sprintf("= %.3f", model_table$q_bh)))
  
  ggplot(data, aes(x = .data[[trait_x]] * baseline_sd + baseline_mean, y = .data[[trait_y]])) +
    geom_point(aes(color = species_short), size = trc_br$point) +
    geom_ribbon(data = nd, aes(x = .data[[trait_x]] * baseline_sd + baseline_mean, ymin = low, ymax = high),
                inherit.aes = FALSE, alpha = 0.3, fill = "grey60") +
    geom_line(data = nd_sp, aes(x = .data[[trait_x]] * baseline_sd + baseline_mean, y = fit, 
                                color = species_short, group = species_short),
              linewidth = trc_br$line * 0.6, inherit.aes = FALSE, show.legend = FALSE) +
    geom_line(data = nd, aes(x = .data[[trait_x]] * baseline_sd + baseline_mean, y = fit),
              inherit.aes = FALSE, color = "grey10", linewidth = trc_br$line * 1.3,
              linetype = if (supported == TRUE) "solid" else "dashed") +
    scale_color_viridis_d(name = "Species", option = "plasma", end = 0.9,
                          guide = guide_legend(title.position = "left", nrow = 3, byrow = TRUE,
                                               override.aes = list(size = trc_br$point))) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 6)) +
    labs(x = figure_label_lookup[[trait_x]],
         y = figure_label_lookup[[trait_y]],
         subtitle = label) +
    theme(plot.title.position = "panel",
          plot.subtitle = element_markdown(size = trc_br$text * 0.8, lineheight = 1.4,
                                           margin = margin(b = 3)),
          axis.text = element_text(margin = margin(t = 1, r = 1)),
          axis.title.y = element_markdown(margin = margin(r = 2)),
          axis.title.x = element_markdown(),
          axis.ticks.length = unit(1.5, "pt"),
          plot.margin = margin(1, 3, 1, 1),
          legend.text = element_markdown(face = "italic", margin = margin(l = 2)),
          legend.title = element_markdown(face = "bold"),
          legend.key.height = unit(0.3, "cm"),
          legend.key.spacing.y = unit(0.05, "cm"),
          legend.key.spacing.x = unit(0.4, "cm"),
          legend.position = "bottom")
   
}

## Load lookups ----------------------------------------------------------------
y_label_lookup <- c(
  "aopt"       = "Photosynthesis at *T<sub>Opt</sub>*<br>(*A<sub>Opt</sub>*, µmol m<sup>-2</sup>s<sup>-1</sup>)",
  "topt"       = "Optimum Temperature <br>(*T<sub>Opt</sub>*, °C)",
  "tmax_cr"    = "Maximum Temperature <br>(*T<sub>Max</sub>*, °C)",
  "tsm_cr"     = "Thermal Safety Margin<br>(*TSM*, °C)",
  "breadth_50" = "Thermal Breadth 50%<br>(*T<sub>Breadth,50</sub>, °C)",
  "breadth_80" = "Thermal Breadth 80%<br>(*T<sub>Breadth,50</sub>, °C)",
  "vcmax"      = "V\u0302<sub>cMax</sub> at *T<sub>Opt</sub>*<br>(µmol m<sup>-2</sup>s<sup>-1</sup>)",
  "e"          = "E (eV)",
  "eh"         = "Eh (eV)")

x_label_lookup <- c(
  "larea"  = "Leaf area<br>(*LA*, cm<sup>2</sup>)",
  "lma"    = "Leaf mass per area<br>(*LMA*, g m<sup>-2</sup>)",
  "ldmc"   = "Leaf dry matter content<br>(*LDMC*, mg g<sup>-1</sup>)",
  "lthickness" = "Leaf thickness<br>(*Lthick*, mm)",
  "chl"    = "Chlorophyll<br>(*CHL*, µmol m<sup>-2</sup>)",
  "sd"     = "Stomatal density<br>(*SD*, mm<sup>-2</sup>)",
  "ss"     = "Stomatal size<br>(*SS*, µm<sup>2</sup>)",
  "saf"    = "Stomatal area fraction<br>(*SAF*)",
  "spi"    = "Stomatal pore index<br>(*SPI*)",
  "gmax"   = "Maximum Anatomical Conductance<br>(*g<sub>max</sub>*, mol m<sup>-2</sup> s<sup>-1</sup>)")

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
  vcmax             = "V̂<sub>cMax</sub> (µmol m⁻² s⁻¹)"
)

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
  vcmax             = "V̂cMax (µmol m⁻² s⁻¹)"
)


# PROCESSING ###################################################################
## Traits grid ------
y_trait <- names(y_label_lookup)
x_trait   <- names(x_label_lookup)  

pairs <- expand_grid(trait_x = x_trait, trait_y = y_trait) |>
  mutate(traits = paste(trait_y, trait_x, sep = "~")) |> 
  filter(!trait_x == trait_y)

# ANALYSIS #####################################################################
## Gamma model all ------
safe_fit <- possibly(fit_gamma_traits, otherwise = NULL, quiet = FALSE)

all_models_list <- pairs |>
  select(trait_x, trait_y) |>
  pmap(\(trait_x, trait_y) safe_fit(ind_table, trait_x, trait_y),
       .progress = TRUE)

all_models <- all_models_list |>
  list_rbind() |> 
  mutate(
    significant_p = p < 0.05,
    q_bh = p.adjust(p, method = "BH"))

all_models |> arrange(q_bh) |> print(width = Inf, n = 200)

sig_models <- all_models |> filter(q_bh < 0.1)

## Within - between for significant ------
safe_fit_wb <- possibly(fit_gamma_traits_wb, otherwise = NULL, quiet = FALSE)

wb_models_list <- sig_models |>
  select(trait_x, trait_y) |>
  pmap(\(trait_x, trait_y) safe_fit_wb(ind_table, trait_x, trait_y),
       .progress = TRUE)

wb_models <- wb_models_list |>
  list_rbind() |> 
  mutate(
    significant_p = p < 0.05,
    q_bh = p.adjust(p, method = "BH"))

wb_models |> arrange(q_bh) |> print(width = Inf, n = 200)

## Residuals check ------
resid_checks <- all_models |>
  mutate(
    sim    = map(model, \(m) simulateResiduals(m, n = 1000, plot = FALSE)),
    p_unif = map_dbl(sim, \(s) testUniformity(s, plot = FALSE)$p.value),
    p_disp = map_dbl(sim, \(s) testDispersion(s, plot = FALSE)$p.value),
    p_out  = map_dbl(sim, \(s) testOutliers(s, plot = FALSE)$p.value),
    p_sp   = map2_dbl(sim, model, \(s, m)
                      testCategorical(s, m$frame$species, plot = FALSE)$homogeneity$`Pr(>F)`[1])
  )

resid_checks |> filter(pairs %in% sig_models$pairs) |> print(width = Inf)

walk(c(sig_models$pairs), \(pair) {
  s <- resid_checks |> filter(pairs %in% pair) |> pull(sim) |> pluck(1)
  plot(s, main = pair)
})


## Species fixed  --------------
tmax_fixed <- map2(c("saf", "spi"), c("tmax_cr", "tmax_cr"),
                   \(x, y) fit_fixed_species(ind_table, x, y)) |>
  list_rbind()

# compare with pooled
bind_rows(
  all_models |> filter(pairs %in% tmax_fixed$pairs) |>
    select(pairs, slope, p, pct_per_sd, ci_low, ci_high) |> mutate(model = "pooled"),
  tmax_fixed |> select(pairs, slope, p, pct_per_sd, ci_low, ci_high) |> mutate(model = "fixed species")
) |> arrange(pairs, model)

# residual check
walk(tmax_fixed$model, \(m) plot(simulateResiduals(m, n = 1000)))

## Slope check -----
slope_checks <- map(sig_models$pairs, slope_check_tt, models = sig_models) |>
  list_rbind()

slope_checks

# VISUALIZE ####################################################################
## Plots ------------
plots <- sig_models |> 
  select(trait_x, trait_y) |> 
  pmap(\(trait_x, trait_y) make_trait_plot(ind_table, sig_models, trait_x, trait_y))

names(plots) <- sig_models$pairs

plots_ordered <- plots[c("topt~chl", "tmax_cr~saf", "tmax_cr~spi","tsm_cr~lma", "tsm_cr~lthickness", "tsm_cr~sd")]

plots_f <- (
  wrap_plots(plots_ordered, nrow = 2) + guide_area() +
    plot_layout(design = "ABC\n###\nDEF\nGGG",
                axis_titles = "collect_x",
                guides = "collect",
                heights = c(1, 0.05, 1, 0.22)) +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag          = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        legend.position   = "bottom",
        legend.justification = "center",
        plot.margin = margin(1, 1, 1, 1))

## Residuals -----
walk(c(sig_models$pairs), \(pair) {
  s <- resid_checks |> filter(pairs == pair) |> pull(sim) |> pluck(1)
  s
})

walk(c("tmax_cr~saf", "tmax_cr~spi"), \(pair) {
  s <- sig_models |> filter(pairs %in% pair)
  mod <- s$model[[1]]
  
  plot_data <- tibble(
    species = model.frame(mod)$species,
    residuals = residuals(mod))
  
  p <- ggplot(plot_data, aes(x = species, y = residuals)) +
    geom_point() 
  print(p)
  
})

## Tables -------------------
traits_traits_models_et <- all_models |> 
  select(trait_x, trait_y, model_used, slope, z, p, q_bh, pct_per_sd,
         ci_low, ci_high, varcor, n) |> 
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    q_bh       = if_else(q_bh < 0.001, "<0.001", sprintf("%.3f", q_bh)),
    pct_per_sd  = round(pct_per_sd, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]"),
    varcor     = round(varcor, 2)) |> 
  mutate(trait_x = table_label_lookup[trait_x],
         trait_y = table_label_lookup[trait_y]) |> 
  select(trait_x, trait_y, model_used, slope, z, p, q_bh, pct_per_sd,
         ci, varcor, n) |> 
  arrange(q_bh) |> 
  flextable() |> 
  set_header_labels(
    trait_x = "Predictor",
    trait_y = "Response",
    family = "Family",
    model_used = "Model",
    slope = "\u03b2",
    p = "P",
    q_bh = "q",
    pct_per_sd = "% per SD",
    ci        = "95% CI",
    varcor = "Random-intercept SD (log scale)") |> 
  autofit()

traits_traits_models_et


wb_traits_traits <- wb_models |>
  select(trait_x, trait_y, effect, model_used, slope, z, p, pct_per_sd,
         ci_low, ci_high, n) |>
  arrange(trait_y, trait_x, factor(effect, levels = c("within", "among"))) |>
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    pct_per_sd = round(pct_per_sd, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]")) |>
  mutate(trait_x = table_label_lookup[trait_x],
         trait_y = table_label_lookup[trait_y],
         effect  = case_when(effect == "within" ~ "Within spp.",
                             effect == "among"  ~ "Among spp.")) |>
  select(trait_x, trait_y, effect, model_used, slope, z, p, pct_per_sd, ci, n) |>
  flextable() |>
  set_header_labels(
    trait_x    = "Predictor",
    trait_y    = "Response",
    effect     = "Effect",
    model_used = "Model",
    slope      = "\u03b2",
    p          = "P",
    pct_per_sd = "% per SD",
    ci         = "95% CI") |>
  merge_v(j = c("trait_x", "trait_y")) |>
  autofit()

wb_traits_traits

# EXPORT #######################################################################
## Figures -----
save_fig(plots_f, "traits_traits_plot", trc_br, height_mm = 190)


## Tables -----
landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))

save_as_docx(traits_traits_models_et, path = "results/tables/traits_traits_models.docx",
             pr_section = landscape)

save_as_docx(wb_traits_traits, path = "results/tables/wb_traits_traits_models.docx",
             pr_section = landscape)
