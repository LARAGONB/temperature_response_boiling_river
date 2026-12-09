################################################################################
# Photosynthetic light response curves 
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# date: October 19, 2026
#
# Description
# This code fits the equations from Lobo et al. (2013) and Davis et al. (2026) 
# using the package photosynthesisLRC, to determine all the parameters from
# the light response curves measured in the field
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
licor_lc_combine_f <- read_csv("data/processed/lrc_complete_table.csv")
lc_long <- read_csv("data/processed/lrc_long_analysis.csv")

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
### Extract the fitted cruves
extract_curves <- function(results, PARi_fine = seq(0, 6000, by = 0.1)) {
  map_dfr(names(results$fitted_curves), function(eq_name) {
    curves <- results$fitted_curves[[eq_name]]
    map_dfr(names(curves), function(ind_id) {
      pred <- curves[[ind_id]]$pred_fine
      if (is.null(pred)) return(NULL)
      tibble(equation = eq_name, ind = as.numeric(ind_id),
             PARi = PARi_fine[seq_along(pred)], A_pred = pred)
    })
  })
}

### Extract parameters obtained from light response curves fitting
extract_pars <- function(results) {
  map_dfr(names(results$fitted_curves), function(eq_name) {
    curves <- results$fitted_curves[[eq_name]]
    map_dfr(names(curves), function(ind_id) {
      fit  <- curves[[ind_id]]$fit
      calc <- curves[[ind_id]]$calc
      if (is.null(fit) || is.null(fit$pars) || is.null(calc)) return(NULL)
      tibble(equation = eq_name, ind = as.numeric(ind_id),
             r2 = fit$r2, mse = fit$mse, as_tibble(t(calc)))
    })
  })
}

### Extract Pmax at actual max
extract_pmax_at_actual_max <- function(results, actual_max_par = 1800,
                                       PARi_fine = seq(0, 6000, by = 0.1)) {
  idx <- which.min(abs(PARi_fine - actual_max_par))
  map_dfr(names(results$fitted_curves), function(eq_name) {
    curves <- results$fitted_curves[[eq_name]]
    map_dfr(names(curves), function(ind_id) {
      pred <- curves[[ind_id]]$pred_fine
      if (is.null(pred)) return(NULL)
      tibble(equation = eq_name, ind = as.numeric(ind_id),
             Pmax_at_actual_max = pred[idx])
    })
  })
}

### Compute to extract IC
compute_ic <- function(fit, n_obs) {
  k <- length(fit$pars)
  RSS <- fit$mse * n_obs
  aic <- n_obs * log(RSS / n_obs) + 2 * (k + 1)
  bic <- n_obs * log(RSS / n_obs) + log(n_obs) * (k + 1)
  aicc <- aic + (2 * (k + 1) * (k + 2)) / (n_obs - k - 2)
  tibble(AIC = aic, AICc = aicc, BIC = bic)
}

extract_ic <- function(results, n_by_ind) {
  map_dfr(names(results$fitted_curves), function(eq_name) {
    curves <- results$fitted_curves[[eq_name]]
    map_dfr(names(curves), function(ind_id) {
      fit <- curves[[ind_id]]$fit
      if (is.null(fit) || is.null(fit$pars)) return(NULL)
      n_obs <- n_by_ind$n[n_by_ind$ind == as.numeric(ind_id)]
      bind_cols(tibble(equation = eq_name, ind = as.numeric(ind_id),
                       converged = !is.null(fit$mod), n_obs = n_obs),
                compute_ic(fit, n_obs))
    })
  })
}

# Table helper
mean_se_label <- function(mean
, se, digits = 2) {
  sprintf(paste0("%.", digits, "f \u00b1 %.", digits, "f"), mean, se)
}

# PROCESSING ###################################################################
## Create tables for analysis --------
### Setpoints ------
range(licor_lc_combine_f$PARi)
unique(licor_lc_combine_f$PARi)
# We wont include 1500 because it was used to test for photoinhibition
setpoints <- c(0, 10, 50, 100, 200, 250, 400, 500, 600, 800, 900, 1000, 1200,  1400, 1800)

### Create main table to fit -----
exclude <- tribble(
  ~ind, ~PARi, ~reason,
  74,   900, "transient disturbance after 1500 check",
  90,  1800, "incomplete induction",
  90,  1400, "incomplete induction",
  91,  1800, "incomplete induction",
  91,  1400, "incomplete induction",
  91,  1000, "incomplete induction"
)

lc_long_fit <- lc_long |> 
  filter(PARi != 1500,
         ind  != 57) |> 
  anti_join(exclude, by = join_by(ind, PARi))

lc_wide_fit <- lc_long_fit |> 
  pivot_wider(
    id_cols = c(ind, species, id, replicate),
    names_from = PARi,
    names_prefix = "PARi_", 
    values_from = A)

id_key <- lc_wide_fit |> select(ind, species, id)

# ANALYSIS #####################################################################
## Run nls results ----
my_results_fit <- nls_results(data = lc_long_fit |> 
                                mutate(ind = as.character(ind)), 
                              species_col = "species",
                              sample_col = "ind", A_col = "A",
                              dat_wide = lc_wide_fit |> 
                                mutate(ind = as.character(ind)),
                              PARi = setpoints)

## Test photoinhibition
pred_1500 <- extract_pmax_at_actual_max(my_results_fit, actual_max_par = 1500) |>
  filter(equation == "eq8") |>
  rename(A_pred_1500 = Pmax_at_actual_max)

photoinhib <- lc_long |>
  filter(PARi == 1500,
         ind != c(57, 74)) |>
  select(ind, species, A_obs_1500 = A) |>
  left_join(pred_1500, by = join_by(ind)) |>
  mutate(pct_diff = (A_obs_1500 - A_pred_1500) / A_pred_1500 * 100)

photoinhib |> summarise(mean_pct = median(pct_diff), sd_pct = sd(pct_diff))
photoinhib |> arrange(pct_diff) |> select(ind, species, pct_diff)
wilcox.test(photoinhib$A_obs_1500, photoinhib$A_pred_1500, paired = TRUE)

## Extract fitted curves for plotting ----
curve_df <- extract_curves(my_results_fit) |> 
  left_join(id_key, by = "ind")

curve_plot <- curve_df |>
  filter(equation == "eq8",
         PARi <= 1800,
         PARi %% 10 == 0) |> 
  mutate(species_short = species_lookup[species])

## Extract parameters ----
pmax_df <- extract_pmax_at_actual_max(my_results_fit)

parameters_df <- extract_pars(my_results_fit) |>
  left_join(pmax_df, by = c("equation", "ind")) |>
  left_join(id_key, by = "ind")

### Check some things 
parameters_df |> count(equation, species)  |> print(n = 100)  # ~3 per species per equation
parameters_df |> filter(is.na(species))     # should be empty
parameters_df |> filter(equation == "eq8") |> slice_max(Imax, n = 3) |> select(ind, species, Imax)

a750 <- extract_pmax_at_actual_max(my_results_fit, actual_max_par = 750) |>
  filter(equation == "eq8") |>
  rename(A_750 = Pmax_at_actual_max)

parameters_df |>
  filter(equation == "eq8") |>
  select(ind, species, Imax, P_Imax) |>
  left_join(a750, by = "ind") |>
  mutate(pct_of_Amax = A_750 / P_Imax * 100) |>
  arrange(pct_of_Amax)

## Extract ic ----
n_by_ind <- lc_long_fit |> 
  filter(!is.na(A)) |> 
  count(ind) |> 
  mutate(ind = as.numeric(ind))
ic_df <- extract_ic(my_results_fit, n_by_ind)

## Order equations based on AIC and BIC
best_counts <- ic_df |>
  group_by(ind) |>
  slice_min(AICc, n = 1) |>
  ungroup() |>
  count(equation, name = "n_best")

ic_df |>
  group_by(equation) |>
  summarise(pct_converged = mean(converged) * 100,
            mean_AICc = mean(AICc), median_AICc = median(AICc),
            mean_BIC = mean(BIC), .groups = "drop") |>
  left_join(best_counts, by = "equation") |>
  arrange(mean_AICc)

## Compare the best equations after plotting them
compare_df <- parameters_df |> 
  filter(equation %in% c("eq1", "eq3", "eq8")) |> 
  dplyr::select(equation, ind, Rd, Pgmax, Pmax, Pmax_obs, Pmax_at_actual_max) |> 
  pivot_wider(id_cols = c(ind),
              names_from = equation,
              values_from = c(Rd, Pgmax, Pmax, Pmax_obs, Pmax_at_actual_max)) |> 
  mutate(
    gap_eq1 = Pmax_eq1 - Pmax_at_actual_max_eq1,
    gap_eq3 = Pmax_eq3 - Pmax_at_actual_max_eq3,
    gap_eq8 = Pmax_eq8 - Pmax_at_actual_max_eq8
  ) |> 
  pivot_longer(starts_with("gap"), names_to = "equation", 
               names_prefix = "gap_", values_to = "gap") |> 
  group_by(equation) |> 
  summarise(mean_gap = mean(gap, na.rm = TRUE), 
            median_gap = median(gap, na.rm = TRUE), 
            sd_gap = sd(gap, na.rm = TRUE),
            max_gap = max(gap, na.rm = TRUE),
            .groups = "drop") |> 
  arrange(mean_gap)

compare_df

## Check if Rd is zero for any individual and floor them to zero
parameters_df |> 
  filter(equation %in% c("eq3", "eq8"), Rd < 0) |> 
  dplyr::select(equation, ind, Rd, r2, mse)

parameters_df <- parameters_df |>
  mutate(Icomp = if_else(Rd < 0, NA_real_, Icomp),
         Rd    = if_else(Rd < 0, NA_real_, Rd))

## Summarise data by species
summary_lc <- parameters_df |> 
  filter(equation %in% c("eq8")) |> 
  group_by(species) |> 
  get_summary_stats(P_Imax, Imax, phi_Icomp, Rd, Icomp, r2)

summary_plot <- summary_lc |>
  mutate(
    species_short = species_lookup[species]) |> 
  select(species_short, variable, n, mean, se) |> 
  pivot_wider(
    id_cols = species_short,
    names_from = variable,
    values_from = c(n, mean, se)) 

range(summary_plot$mean_Imax)
range(summary_plot$mean_P_Imax)

summary_lc_f <- summary_lc |>
  mutate(
    species_short = species_lookup[species]) |> 
  select(species_short, variable, n, mean, se) |>
  pivot_wider(
    id_cols = species_short,
    names_from = variable,
    values_from = c(n, mean, se)) |>
  arrange(mean_Imax) |>
  mutate(
    Amax  = mean_se_label(mean_P_Imax, se_P_Imax),
    Imax  = mean_se_label(mean_Imax, se_Imax),
    `φ`   = mean_se_label(mean_phi_Icomp, se_phi_Icomp, digits = 3),
    Rd    = mean_se_label(mean_Rd, se_Rd),
    Icomp = mean_se_label(mean_Icomp, se_Icomp),
    R2    = mean_se_label(mean_r2, se_r2)) |>
  select(species_short, n = n_P_Imax, Amax, Imax, `φ`, Rd, Icomp, R2)
print(summary_lc_f)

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

## Predicted values per equation for all individuals
# ggplot() +
#   geom_point(aes(x = PARi, y = A_pred, col = as.factor(ind)), curve_df |> 
#                filter(equation %in% c("eq3", "eq8", "eq4","eq5", "eq1", "eq2"))) +
#   facet_wrap(~ equation, scales = "free_y")

## Fitted values per sepcies for best equation
sp_order <- summary_plot |> arrange(mean_Imax) |> pull(species_short) |> as.character()

curve_plot   <- curve_plot   |> mutate(species_short = factor(species_short, levels = sp_order))
summary_plot <- summary_plot |> mutate(species_short = factor(species_short, levels = sp_order))

lrc_plot <- ggplot() +
  geom_line(data = curve_plot, 
            aes(x = PARi, y = A_pred, col = as.factor(ind)), linewidth = 1.2) + 
  geom_vline(data = summary_plot, aes(xintercept = mean_Imax), linewidth = 1, linetype = "dashed") +
  geom_hline(data = summary_plot, aes(yintercept = mean_P_Imax), linewidth = 1, linetype = "dashed") +
  scale_color_viridis_d(option = "H") +
  scale_x_continuous(breaks = seq(0, 1800, 250)) +
  facet_wrap(~ species_short, scales = "free_y") +
  labs(y = "*A<sub>pred</sub>* (µmol CO<sub>2</sub> m<sup>-2</sup>s<sup>-1</sup>)",
       x = "PAR (µmol photon m<sup>-2</sup>s<sup>-1</sup>)") +
  theme_bw() +
  theme(
    panel.grid      = element_blank(),
    strip.text      = element_text(face = "bold.italic", size = 18),
    axis.text       = element_text(size = 16, color = "black"),
    axis.title.y    = element_markdown(size = 18),
    axis.title.x    = element_markdown(size = 18),
    legend.position = "none")

lrc_plot

## Tables
header_mapping <- list(
  Amax   = as_paragraph("Amax (", "\u03bc","mol CO", as_sub("2")," m", as_sup("-2"), "s", as_sup("-1"),")"),
  Imax   = as_paragraph("LSP (", "\u03bc","mol photons m", as_sup("-2"), "s", as_sup("-1"),")"),
  `φ`    = as_paragraph("φ", as_sub("LCP")),
  Rd     = as_paragraph("Rd (", "\u03bc","mol CO", as_sub("2")," m", as_sup("-2"), "s", as_sup("-1"),")"),
  Icomp  = as_paragraph("LCP (", "\u03bc","mol photons m", as_sup("-2"), "s", as_sup("-1"),")"),
  R2     = as_paragraph("R", as_sup("2")))

summary_lc_f_export <- summary_lc_f |> 
  flextable() |> 
  set_header_labels(
    species_short  = "Species")

for (col_name in names(header_mapping)) {
  summary_lc_f_export <- compose(
    x = summary_lc_f_export,
    j = col_name,
    part = "header",
    value = header_mapping[[col_name]])
}

summary_lc_f_export
# Export ########################################################################
## Data -----
write_csv(summary_lc_f, "data/output/lrc_summary.csv")
write_csv(lc_long_fit, "data/output/lrc_long_fit.csv")

## Doc tables ----
save_as_docx(summary_lc_f_export, path = "results/tables/lrc_summary.docx")

## Figures --------
ggsave("results/img/results/pdf/lrc_plot.pdf", lrc_plot, 
       width = 14, height = 10, dpi = 300)

ggsave("results/img/results/png/lrc_plot.png", lrc_plot, 
       width = 14, height = 10, dpi = 300)


## Doc tables ----
save_as_docx(summary_lc_f_export, path = "results/tables/lrc_summary.docx")

## Figures --------
ggsave("results/img/results/pdf/lrc_plot.pdf", lrc_plot, 
       width = 14, height = 10, dpi = 300)

ggsave("results/img/results/png/lrc_plot.png", lrc_plot, 
       width = 14, height = 10, dpi = 300)
