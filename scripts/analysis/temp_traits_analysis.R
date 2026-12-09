################################################################################
# Gamma GLMM models of temperature vs. trait values
################################################################################
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date: November 11, 2026
#
# Description: Gamma generalized linear mixed models of mean annual temperature
# vs trait values
#
################################################################################

# SET UP #######################################################################
## Load packages ----------------------------------------------------------------
pkgs <- c("nls.multstart", "hms", "caret", "pls", "see",
          "lme4", "lmerTest", "MuMIn", "car", "performance",
          "ggeffects", "glue", "cowplot", "broom.mixed", "ggtext",
          "patchwork", "glmmTMB", "flextable", "DHARMa",
          "readr", "tidyverse", "dplyr")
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

gsw_onset_trc      <- read_csv("data/processed/gsw_onset_trc.csv")
gsw_analysis_table <- read_csv("data/processed/gsw_analysis_table.csv")

## Load functions ---------------------------------------------------------------
### Gamma models -----
fit_gamma <- function(data, lrt_cut = 0.1, min_n = 5, x = "mat_c") {
  data <- data |> filter(!is.na(values)) |> mutate(species = droplevels(species))
  f    <- reformulate(c(x, "(1 | species)"), response = "values")
  hom  <- glmmTMB(f, family = Gamma("log"), data = data)
  enough <- (min(count(data, species)$n) >= min_n)
  
  het <- NULL; lrt_p <- NA_real_
  if (enough) {
    het   <- update(hom, dispformula = ~ species)
    lrt_p <- anova(hom, het)[["Pr(>Chisq)"]][2]
  }
  use_het <- !is.na(lrt_p) && lrt_p < lrt_cut
  m  <- if (use_het) het else hom
  
  cf <- summary(m)$coefficients$cond[x[1], ]
  est <- cf["Estimate"]; 
  se <- cf["Std. Error"]
  varcor <- attr(VarCorr(m)$cond$species, "stddev")["(Intercept)"]
  
  
  tibble(
    model      = list(m),
    model_used = if_else(use_het, "heteroscedastic", "homoscedastic"),
    het_tested = enough, lrt_p,
    slope      = est,
    z          = cf["z value"],
    chisq      = cf["z value"]^2,
    chisq_df   = 1,
    p          = cf["Pr(>|z|)"],
    pct_per_C  = 100 * (exp(est) - 1),
    ci_low     = 100 * (exp(est - 1.96 * se) - 1),
    ci_high    = 100 * (exp(est + 1.96 * se) - 1),
    varcor     = varcor,
    n          = nobs(m),
    converged  = (m$sdr$pdHess == TRUE)
  )
}

### Model within and between -----
fit_gamma_wb <- function(tr, lrt_cut = 0.1, min_n = 5, xv = "mat", xf = identity,
                         quad = FALSE) {
  d <- ind_table_l |>
    filter(trait == tr, !is.na(values)) |>
    mutate(species = droplevels(species), x = xf(.data[[xv]])) |>
    group_by(species) |>
    mutate(sp_mean = mean(x)) |>
    ungroup() |>
    mutate(x_within  = (x - sp_mean) / sd(x),
           x_between = (sp_mean - mean(sp_mean)) / sd(x))
  
  hom <- glmmTMB(values ~ x_within + x_between + (1 | species),
                 family = Gamma("log"), data = d)
  enough <- min(count(d, species)$n) >= min_n
  het <- NULL; lrt_p <- NA_real_
  if (enough == TRUE) {
    het   <- update(hom, dispformula = ~ species)
    lrt_p <- anova(hom, het)[["Pr(>Chisq)"]][2]
  }
  use_het <- !is.na(lrt_p) && lrt_p < lrt_cut
  m  <- if (use_het == TRUE) het else hom
  model_used <- if_else(use_het == TRUE, "heteroscedastic", "homoscedastic")
  
  # Curvature: add a squared term for one component at a time (same dispersion as m)
  if (quad == TRUE) {
    terms <- c(within = "I(x_within^2)", between = "I(x_between^2)")
    mods  <- list(within  = update(m, . ~ . + I(x_within^2)),
                  between = update(m, . ~ . + I(x_between^2)))
    
    return(map_dfr(names(terms), \(nm) {
      mq  <- mods[[nm]]
      cfq <- summary(mq)$coefficients$cond
      tibble(trait = tr, effect = nm, model_used = model_used,
             b_quad = cfq[terms[[nm]], "Estimate"],
             se     = cfq[terms[[nm]], "Std. Error"],
             p_wald = cfq[terms[[nm]], "Pr(>|z|)"],
             p_lrt  = anova(m, mq)[["Pr(>Chisq)"]][2],
             dAIC   = AIC(m) - AIC(mq),
             n      = nobs(m))
    }))
  }
  
  cf <- summary(m)$coefficients$cond
  
  map_dfr(c(within = "x_within", between = "x_between"), \(term) {
    est <- cf[term, "Estimate"]; se <- cf[term, "Std. Error"]
    tibble(trait = tr, effect = term,
           model_used = model_used,
           slope = est, z = cf[term, "z value"], p = cf[term, "Pr(>|z|)"],
           pct_per_sd = 100 * (exp(est) - 1),
           ci_low  = 100 * (exp(est - 1.96 * se) - 1),
           ci_high = 100 * (exp(est + 1.96 * se) - 1),
           n = nobs(m))
  })
}
### Curved screen ------
curve_screen <- function(data, het = FALSE) {
  data <- data |> filter(!is.na(values)) |> mutate(species = droplevels(species))
  disp <- if (het == TRUE) ~ species else ~ 1
  
  lin  <- glmmTMB(values ~ mat_c + (1 | species),
                  dispformula = disp, family = Gamma("log"), data = data)
  quad <- update(lin, . ~ . + I(mat_c^2))
  
  cf <- summary(quad)$coefficients$cond
  b1 <- cf["mat_c", "Estimate"]
  b2 <- cf["I(mat_c^2)", "Estimate"]
  vertex_c <- -b1 / (2 * b2)
  
  tibble(
    het_used      = het,
    p_quad        = anova(lin, quad)[["Pr(>Chisq)"]][2],
    dAIC          = AIC(lin) - AIC(quad),
    b_linear      = b1,
    b_quad        = b2,
    varcor        = attr(VarCorr(quad)$cond$species, "stddev")["(Intercept)"],
    varcor_linear = attr(VarCorr(lin)$cond$species, "stddev")["(Intercept)"],
    shape         = if_else(b2 < 0, "peak (hump)", "trough (U)"),
    turning_C     = vertex_c + mat_baseline,
    in_range      = (vertex_c >= min(data$mat_c)) & (vertex_c <= max(data$mat_c)),
    converged     = (quad$sdr$pdHess == TRUE)
  )
}

### Slope check ------
### Slope check ------
slope_check <- function(tr, models) {
  d <- ind_table_l |>
    filter(trait == tr, !is.na(values)) |>
    mutate(species = droplevels(species))
  
  model_table <- models |> filter(trait == tr)
  disp        <- if (model_table$model_used == "heteroscedastic") ~ species else ~ 1
  
  m_int   <- glmmTMB(values ~ mat_c + (1 | species),
                     dispformula = disp, family = Gamma("log"), data = d)
  m_slope <- update(m_int, . ~ . - (1 | species) + (1 + mat_c | species))
  
  tibble(trait = tr,
         p_slope_var = anova(m_int, m_slope)[["Pr(>Chisq)"]][2],
         dAIC        = AIC(m_int) - AIC(m_slope),
         singular    = (m_slope$sdr$pdHess == FALSE))
}

slope_check_quad <- function(tr, models = analysis_all) {
  d <- ind_table_l |>
    filter(trait == tr, !is.na(values)) |>
    mutate(species = droplevels(species))
  
  disp <- if (models$model_used[models$trait == tr] == "heteroscedastic") ~ species else ~ 1
  
  m_int   <- glmmTMB(values ~ mat_c + I(mat_c^2) + (1 | species),
                     dispformula = disp, family = Gamma("log"), data = d)
  m_slope <- update(m_int, . ~ . - (1 | species) + (1 + mat_c | species))
  
  tibble(trait = tr,
         p_slope_var = anova(m_int, m_slope)[["Pr(>Chisq)"]][2],
         dAIC        = AIC(m_int) - AIC(m_slope),
         singular    = (m_slope$sdr$pdHess == FALSE))
}

### Run family -----
run_family <- function(x) {
  imap_dfr(families, \(tr, fam) {
    ind_table_l |> 
      filter(trait %in% tr) |>
      nest(data = -trait) |> 
      mutate(results = map(data, possibly(\(d) fit_gamma(d, x = x), otherwise = NULL))) |> 
      select(-data) |> 
      unnest(results) |> 
      mutate(family = fam, q_bh = p.adjust(p, method = "BH"))
  })
}

### Make plot ------
make_trait_plot <- function(df, models, tr, q_cut = 0.1,
                            x = "mat_c",
                            back = \(v) v + mat_baseline,
                            x_lab = "Mean annual temperature (°C)",
                            unit = "°C",
                            x_scale = scale_x_continuous(),
                            quad = FALSE,
                            quad_info = NULL) {   # one-row tibble from curve_all
  d <- df |>
    filter(trait == tr, !is.na(values)) |>
    mutate(species = droplevels(species),
           xp = back(.data[[x]]))
  
  model_table <- models |> filter(trait == tr)
  
  # Linear: the reported model. Quadratic: refit with the same dispersion structure
  if (quad == TRUE) {
    disp <- if (model_table$model_used == "heteroscedastic") ~ species else ~ 1
    m <- glmmTMB(values ~ mat_c + I(mat_c^2) + (1 | species),
                 dispformula = disp, family = Gamma("log"), data = d)
  } else {
    m <- model_table |> pull(model) |> pluck(1)
  }
  
  # Fit per species
  nd_sp <- d |>
    group_by(species, species_short) |>
    reframe(!!x := seq(min(.data[[x]]), max(.data[[x]]), length.out = 30))
  
  nd_sp$fit <- predict(m, newdata = nd_sp, type = "response", re.form = NULL)
  nd_sp$xp  <- back(nd_sp[[x]])
  
  # Population-level prediction (random effect set to zero), CI on the link scale
  nd <- tibble(!!x := seq(min(d[[x]]), max(d[[x]]), length.out = 100),
               species = factor(levels(d$species)[1], levels = levels(d$species)))
  pr <- predict(m, newdata = nd, type = "link", re.form = NA, se.fit = TRUE)
  nd <- nd |>
    mutate(fit  = exp(pr$fit),
           low  = exp(pr$fit - 1.96 * pr$se.fit),
           high = exp(pr$fit + 1.96 * pr$se.fit),
           xp   = back(.data[[x]]))
  
  supported <- if (quad == TRUE) {
    (quad_info$q_all < q_cut) == TRUE
  } else {
    (model_table$q_bh < q_cut) == TRUE
  }
  
  fmt_p <- \(v) if (v < 0.001) "< 0.001" else paste("=", sprintf("%.3f", v))
  
  label <- if (quad == TRUE) {
    paste0("Quadratic term, LRT p ", fmt_p(quad_info$p_quad),
           " - q<sub>BH</sub> ", fmt_p(quad_info$q_all))
  } else {
    paste0(sprintf("%+.1f", model_table$pct_per_C), "% per ", unit, " ",
           "[", sprintf("%.1f", model_table$ci_low), ", ",
           sprintf("%.1f", model_table$ci_high), "]<br>",
           "p ", fmt_p(model_table$p), " - q<sub>BH</sub> ", fmt_p(model_table$q_bh))
  }
  ggplot(d, aes(x = xp, y = values)) +
    geom_point(aes(color = species_short), size = trc_br$point) +
    geom_ribbon(data = nd, aes(x = xp, ymin = low, ymax = high),
                inherit.aes = FALSE, alpha = 0.3, fill = "grey60") +
    geom_line(data = nd_sp, aes(x = xp, y = fit,
                                color = species_short, group = species_short),
              linewidth = trc_br$line * 0.6, inherit.aes = FALSE, show.legend = FALSE) +
    geom_line(data = nd, aes(x = xp, y = fit),
              inherit.aes = FALSE, color = "grey10", linewidth = trc_br$line * 1.3,
              linetype = if (supported == TRUE) "solid" else "dashed") +
    scale_color_viridis_d(name = "Species", option = "plasma", end = 0.9,
                          guide = guide_legend(title.position = "left", nrow = 3, byrow = TRUE,
                                               override.aes = list(size = trc_br$point))) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 6)) +
    x_scale +
    labs(x = x_lab,
         y = figure_label_lookup[[tr]],
         subtitle = label) +
    theme(plot.title.position  = "panel",
          plot.subtitle        = element_markdown(size = trc_br$text * 0.8, lineheight = 1.4,
                                                  margin = margin(b = 3)),
          axis.text            = element_text(margin = margin(t = 1, r = 1)),
          axis.title.y         = element_markdown(margin = margin(r = 2)),
          axis.title.x         = element_markdown(),
          axis.ticks.length    = unit(1.5, "pt"),
          plot.margin          = margin(1, 3, 1, 1),
          legend.text          = element_markdown(face = "italic", margin = margin(l = 2)),
          legend.title         = element_markdown(face = "bold"),
          legend.key.height    = unit(0.3, "cm"),
          legend.key.spacing.y = unit(0.05, "cm"),
          legend.key.spacing.x = unit(0.4, "cm"),
          legend.position      = "bottom")
}


## Load lookups ----------------------------------------------------------------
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

# PROCESSING ###################################################################
ind_table_l <- ind_table |> 
  mutate(mat_c  = mat - mean(mat, na.rm = TRUE),
         dist_c = log2(river_distance) - mean(log2(river_distance), na.rm = TRUE)) |> 
  select(id:longitude, species_mean_temp, mat, mat_c, river_distance, dist_c, height:vcmax) |> 
  pivot_longer(height:vcmax, names_to = "trait", values_to = "values")

traits_anatomy <- c("sd", "ss", "saf", "spi", "gmax")
t_anatomy <- ind_table_l |> 
  filter(trait %in% traits_anatomy) |> 
  mutate(trait = fct_relevel(trait, traits_anatomy))

traits_morphology <- c("larea", "lma", "ldmc", "lthickness", "chl")
t_morphology <- ind_table_l |> 
  filter(trait %in% traits_morphology) |> 
  mutate(trait = fct_relevel(trait, traits_morphology))


traits_trc <- c("topt", "aopt", "e", "eh", "breadth_50", "breadth_80", "tmax_cr", "tsm_cr", "vcmax")
t_trc <- ind_table_l |> 
  filter(trait %in% traits_trc) |> 
  mutate(trait = fct_relevel(trait, traits_trc))

all_traits <- c(traits_anatomy, traits_morphology, traits_trc)


# ANALYSIS #####################################################################
## All GLMM ---------------------
families <- list(anatomy = traits_anatomy, morphology = traits_morphology, trc = traits_trc)

analysis_all <- imap_dfr(families, \(tr, fam) {
  ind_table_l |> 
    filter(trait %in% tr) |>
    nest(data = -trait) |> 
    mutate(results = map(data, possibly(fit_gamma, otherwise = NULL))) |> 
    select(-data) |> 
    unnest(results) |> 
    mutate(family = fam, q_bh = p.adjust(p, method = "BH"))
})

analysis_all |> arrange(q_bh) |> print(width = Inf)

## Within - between for significant ------
wb_results <- map_dfr(c("lma", "ldmc", "aopt"), possibly(fit_gamma_wb, otherwise = NULL))

wb_results |> arrange(p)

## Curved relations ----------
confirmatory <- c("breadth_50", "breadth_80", "tsm_cr")
het_lookup <- analysis_all |> select(trait, model_used)
mat_baseline <- mean(ind_table$mat, na.rm = TRUE) 

curve_all <- ind_table_l |>
  filter(trait %in% all_traits) |> 
  nest(data = -trait) |>
  left_join(het_lookup, by = "trait") |>
  mutate(res = map2(data, model_used,
                    \(d, mu) curve_screen(d, het = (mu == "heteroscedastic")) )) |>
  select(-data, -model_used) |>
  unnest(res) |>
  mutate(
    tier      = if_else(trait %in% confirmatory, "confirmatory", "exploratory"),
    q_all     = p.adjust(p_quad, method = "BH"),                
    q_confirm = if_else(tier == "confirmatory",
                        NA_real_, NA_real_)
  ) |>
  group_by(tier) |>
  mutate(q_tier = p.adjust(p_quad, method = "BH")) |>       
  ungroup() |>
  select(-q_confirm) |>
  arrange(p_quad)

curve_all |> print(n = 1, width = Inf)


slope_results_quad <- map_dfr("lthickness", possibly(slope_check_quad, otherwise = NULL))
slope_results_quad

## Leaf thickness: within vs among curvature ----
wb_curve <- map_dfr("lthickness", \(tr) fit_gamma_wb(tr, quad = TRUE))
wb_curve



## Residuals check ------
resid_checks <- ind_table_l |>
  filter(trait %in% all_traits) |>
  nest(data = -trait) |>
  left_join(analysis_all |> select(trait, model, model_used), by = "trait") |>
  mutate(
    sim   = map(model, \(m) simulateResiduals(m, n = 1000, plot = FALSE)),
    d_clean = map(data, \(d) d |> filter(!is.na(values)) |> mutate(species = droplevels(species))),
    p_unif  = map_dbl(sim, \(s) testUniformity(s, plot = FALSE)$p.value),
    p_disp  = map_dbl(sim, \(s) testDispersion(s, plot = FALSE)$p.value),
    p_out   = map_dbl(sim, \(s) testOutliers(s, plot = FALSE)$p.value),
    p_sp    = map2_dbl(sim, d_clean, \(s, d) testCategorical(s, d$species, plot = FALSE)$homogeneity$`Pr(>F)`[1])
  )

resid_checks |> select(trait, model_used, p_unif, p_disp, p_out, p_sp) |> print(n = 19)

## Per species slope check -----
slope_results <- map_dfr(c("lma", "ldmc", "aopt"),
                         possibly(\(tr) slope_check(tr, analysis_all), otherwise = NULL))
slope_results

## How far above Topt each curve was measured -----
curve_exposure <- gsw_analysis_table |>
  group_by(id_rep) |>
  summarise(topt = first(topt), tleaf_max = max(tleaf), .groups = "drop") |>
  mutate(margin_above = tleaf_max - topt)

### Curves where the onset analysis could run (68 of 69), plus MAT ----
count(gsw_onset_trc, evaluable = !is.na(gsw_slope_after))

dec_df <- gsw_onset_trc |>
  filter(!is.na(gsw_slope_after)) |>
  left_join(curve_exposure, by = "id_rep") |>
  left_join(ind_table |> dplyr::select(ind, species, mat), by = join_by(ind, species)) |>
  mutate(mat_c     = mat - mean(mat),
         decoupled = as.integer(decoupled == TRUE))

count(dec_df, decoupled)

### Does decoupling depend on individual MAT? ----
dec_model <- glmmTMB(decoupled ~ mat_c + (1 | species),
                     family = binomial, data = dec_df)
summary(dec_model)

# Odds ratio per °C of MAT with Wald 95% CI
dec_coef <- summary(dec_model)$coefficients$cond["mat_c", ]
exp(dec_coef["Estimate"] + c(-1.96, 0, 1.96) * dec_coef["Std. Error"])

### Was detection biased by how far curves were measured above TOpt? ----
dec_df |>
  group_by(decoupled) |>
  summarise(n = n(), margin_median = median(margin_above), n_above_median = median(n_above))

wilcox.test(margin_above ~ decoupled, data = dec_df)

## Distance analysis ----
dist_baseline <- mean(log2(ind_table$river_distance), na.rm = TRUE)
analysis_dist <- imap_dfr(families, \(tr, fam) {
  ind_table_l |> 
    filter(trait %in% tr) |>
    nest(data = -trait) |> 
    mutate(results = map(data, possibly(\(d) fit_gamma(d, x = "dist_c"), otherwise = NULL))) |> 
    select(-data) |> 
    unnest(results) |> 
    mutate(family = fam, q_bh = p.adjust(p, method = "BH"))
})

analysis_dist |> arrange(q_bh) |> print(width = Inf) #gmax, tsm, spi, tmax

### WB distance -----
wb_dist <- map_dfr(c("tsm_cr", "gmax", "tmax_cr", "spi"),
                   \(tr) fit_gamma_wb(tr, xv = "river_distance", xf = log2))
wb_dist |> arrange(p)

## Joint model: MAT and distance together ------
ind_table |> 
  summarise(rho = cor(mat, log2(river_distance), method = "spearman", use = "complete.obs"))

analysis_joint_mat  <- run_family(c("mat_c", "dist_c"))   # reports the MAT effect
analysis_joint_dist <- run_family(c("dist_c", "mat_c"))   # reports the distance effect

joint_table <- analysis_all |> 
  select(trait, mat_alone = slope, q_mat_alone = q_bh) |> 
  left_join(analysis_joint_mat |> select(trait, mat_joint = slope, q_mat_joint = q_bh, converged),
            by = "trait") |> 
  left_join(analysis_dist |> select(trait, dist_alone = slope, q_dist_alone = q_bh),
            by = "trait") |> 
  left_join(analysis_joint_dist |> select(trait, dist_joint = slope, q_dist_joint = q_bh),
            by = "trait") |> 
  arrange(q_mat_alone)

joint_table |> print(n = 19, width = Inf)

# VISUALIZE ####################################################################
## Temp -----
### Significant traits -------------
plot_traits <- c("topt", "tmax_cr", "aopt", "lma", "ldmc")
plots <- map(plot_traits, \(tr) make_trait_plot(ind_table_l, analysis_all, tr))
names(plots) <- plot_traits

plots$lthickness <- make_trait_plot(
  ind_table_l, analysis_all, "lthickness",
  quad = TRUE,
  quad_info = curve_all |> filter(trait == "lthickness"))

plots_ordered <- plots[c("topt", "tmax_cr", "aopt", "lma", "ldmc", "lthickness")]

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
        plot.margin = margin(1, 5, 1, 1))

### Residuals ------
# Plots for the headline traits
walk(c("lma", "ldmc", "aopt"), \(tr) {
  s <- resid_checks |> filter(trait == tr) |> pull(sim) |> pluck(1)
  plot(s, main = tr)
})

## Dist -----
### Significant traits -------------
plot_dist <- c("gmax", "spi", "tmax_cr", "tsm_cr")
plots_dist <- map(plot_dist, \(tr)
                  make_trait_plot(ind_table_l, analysis_dist, tr,
                                  x = "dist_c",
                                  back = \(v) 2^(v + dist_baseline),
                                  x_lab = "Distance to river (m)",
                                  unit = "doubling of distance",
                                  x_scale = scale_x_continuous(transform = "log2",
                                                               breaks = 2^seq(0, 8, 2))))
names(plots_dist) <- plot_dist

plots_dist_f <- (
  wrap_plots(plots_dist, nrow = 2) + guide_area() +
    plot_layout(design = "AB\n##\nDE\nGG",
                axis_titles = "collect_x",
                guides = "collect",
                heights = c(1, 0.05, 1, 0.22)) +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag          = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        legend.position   = "bottom",
        legend.justification = "center",
        plot.margin = margin(1, 5, 1, 1))

### Residuals ------
# Plots for the headline traits
walk(c("gmax", "tsm_cr"), \(tr) {
  s <- resid_checks |> filter(trait == tr) |> pull(sim) |> pluck(1)
  plot(s, main = tr)
})


## Tables----
### Temp ----
temp_traits_models_et <- analysis_all |> 
  select(family, trait, model_used, slope, z, p, q_bh, pct_per_C,
         ci_low, ci_high, varcor, n) |> 
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    q_bh       = if_else(q_bh < 0.001, "<0.001", sprintf("%.3f", q_bh)),
    pct_per_C  = round(pct_per_C, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]"),
    varcor     = round(varcor, 2)) |> 
  mutate(trait = table_label_lookup[trait],
         family = case_when(family == "anatomy" ~ "Anatomy",
                            family == "morphology" ~ "Morphology",
                            family == "trc" ~ "Thermal")) |> 
  select(family, trait, model_used, slope, z, p, q_bh, pct_per_C,
         ci, varcor, n) |> 
  arrange(family, q_bh) |> 
  flextable() |> 
  set_header_labels(
    trait = "Trait",
    family = "Family",
    model_used = "Model",
    slope = "\u03b2",
    p = "P",
    q_bh = "q",
    pct_per_C = "% per °C",
    ci        = "95% CI",
    varcor = "Random-intercept SD (log scale)") |> 
  merge_v(j = "family") |> 
  valign(j = "family", valign = "top") |> 
  autofit()

wb_temp_traits <- wb_results |> 
  select(trait, effect, model_used, slope, z, p, pct_per_sd,
         ci_low, ci_high, n) |> 
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    pct_per_sd  = round(pct_per_sd, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]")) |> 
  mutate(family = case_when(trait == "lma" ~ "Morphology",
                            trait == "ldmc" ~ "Morphology",
                            trait == "aopt" ~ "Thermal"),
         trait = table_label_lookup[trait],
         effect = case_when(effect == "within"  ~ "Within spp.",
                            effect == "between" ~ "Among spp.")) |> 
  select(family, trait, effect, model_used, slope, z, p, pct_per_sd,
         ci, n) |> 
  arrange(family, p) |> 
  flextable() |> 
  set_header_labels(
    trait = "Trait",
    family = "Family",
    effect = "Effect",
    model_used = "Model",
    slope = "\u03b2",
    p = "P",
    pct_per_sd = "% per SD",
    ci        = "95% CI") |> 
  merge_v(j = "family") |> 
  valign(j = "family", valign = "top") |> 
  autofit()

wb_temp_traits

### Dist ----
dist_traits_models_et <- analysis_dist |> 
  select(family, trait, model_used, slope, z, p, q_bh, pct_per_C,
         ci_low, ci_high, varcor, n) |> 
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    q_bh       = if_else(q_bh < 0.001, "<0.001", sprintf("%.3f", q_bh)),
    pct_per_C  = round(pct_per_C, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]"),
    varcor     = round(varcor, 2)) |> 
  mutate(trait = table_label_lookup[trait],
         family = case_when(family == "anatomy" ~ "Anatomy",
                            family == "morphology" ~ "Morphology",
                            family == "trc" ~ "Thermal")) |> 
  select(family, trait, model_used, slope, z, p, q_bh, pct_per_C,
         ci, varcor, n) |> 
  arrange(family, q_bh) |> 
  flextable() |> 
  set_header_labels(
    trait = "Trait",
    family = "Family",
    model_used = "Model",
    slope = "\u03b2",
    p = "P",
    q_bh = "q",
    pct_per_C = "% per doubling",
    ci        = "95% CI",
    varcor = "Random-intercept SD (log scale)") |> 
  merge_v(j = "family") |> 
  valign(j = "family", valign = "top") |> 
  autofit()

wb_dist_traits <- wb_dist |> 
  left_join(analysis_all |> select(trait, family), by = "trait") |> 
  select(family, trait, effect, model_used, slope, z, p, pct_per_sd,
         ci_low, ci_high, n) |> 
  mutate(
    slope      = round(slope, 3),
    z          = round(z, 2),
    p          = if_else(p < 0.001, "<0.001", sprintf("%.3f", p)),
    pct_per_sd = round(pct_per_sd, 1),
    ci         = paste0("[", sprintf("%.1f", ci_low), ", ", sprintf("%.1f", ci_high), "]"),
    family = case_when(family == "anatomy"    ~ "Anatomy",
                       family == "morphology" ~ "Morphology",
                       family == "trc"        ~ "Thermal"),
    trait  = table_label_lookup[trait],
    effect = case_when(effect == "within"  ~ "Within spp.",
                       effect == "between" ~ "Among spp.")) |> 
  select(family, trait, effect, model_used, slope, z, p, pct_per_sd, ci, n) |> 
  arrange(family, p) |> 
  flextable() |> 
  set_header_labels(
    trait = "Trait", family = "Family", effect = "Effect",
    model_used = "Model", slope = "\u03b2", p = "P",
    pct_per_sd = "% per SD", ci = "95% CI") |> 
  merge_v(j = "family") |> 
  valign(j = "family", valign = "top") |> 
  autofit()

wb_dist_traits

## Join table
fmt_q <- \(q) if_else(q < 0.001, "<0.001", sprintf("%.3f", q))
pct   <- \(b) sprintf("%+.1f", 100 * (exp(b) - 1))

joint_table_et <- joint_table |> 
  left_join(analysis_all |> select(trait, family), by = "trait") |> 
  arrange(family, q_mat_alone) |> 
  mutate(across(c(mat_alone, mat_joint, dist_alone, dist_joint), pct),
         across(c(q_mat_alone, q_mat_joint, q_dist_alone, q_dist_joint), fmt_q),
         trait  = table_label_lookup[trait],
         family = case_when(family == "anatomy"    ~ "Anatomy",
                            family == "morphology" ~ "Morphology",
                            family == "trc"        ~ "Temperature-response curves")) |> 
  select(family, trait,
         mat_alone,  q_mat_alone,  mat_joint,  q_mat_joint,
         dist_alone, q_dist_alone, dist_joint, q_dist_joint) |> 
  flextable() |> 
  set_header_labels(
    family = "Family", trait = "Trait",
    mat_alone = "Alone",         q_mat_alone = "q",
    mat_joint = "With distance", q_mat_joint = "q",
    dist_alone = "Alone",        q_dist_alone = "q",
    dist_joint = "With MAT",     q_dist_joint = "q") |> 
  add_header_row(top = TRUE,
                 values = c("Family", "Trait",
                            "MAT effect (% per °C)",
                            "Distance effect (% per doubling)"),
                 colwidths = c(1, 1, 4, 4)) |> 
  merge_v(part = "header", j = 1:2) |> 
  merge_v(j = "family") |> 
  align(part = "header", align = "center") |> 
  valign(j = "family", valign = "top") |> 
  autofit()

joint_table_et

# EXPORT #######################################################################
## Figures -----
save_fig(plots_f, "temp_traits_plot", trc_br, height_mm = 190)
save_fig(plots_dist_f, "dist_traits_plot", trc_br, height_mm = 190)

## Tables -----
landscape <- officer::prop_section(page_size = officer::page_size(orient = "landscape"))

save_as_docx(temp_traits_models_et, path = "results/tables/temp_traits_models.docx",
             pr_section = landscape)

save_as_docx(wb_temp_traits, path = "results/tables/wb_temp_traits_models.docx",
             pr_section = landscape)

save_as_docx(joint_table_et, path = "results/tables/temp_dist_traits_models.docx",
             pr_section = landscape)


