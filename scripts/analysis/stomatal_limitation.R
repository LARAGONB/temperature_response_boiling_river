################################################################################
# STOMATAL LIMITATION ANALYSIS
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# Date: November 20, 2026
#
# Description: This codes uses the table obtained from the cleaning and processing
# of the temperature response curves, to identify patterns of stomatal limitation
# at the Boiling River
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("glmmTMB", "ggeffects", "patchwork", "performance", "ggtext", "tidyverse", "DHARMa")
invisible(lapply(pkgs, library, character.only = TRUE))
remove(pkgs)

source("theme_trc_br.R")
trc_br <- trc_br_setup("paper_panels")

## Load lookup -----------------------------------------------------------------

## Load data -------------------------------------------------------------------
ind_table <- read_rds("data/processed/total_traits_w.rds") |> 
  mutate(
    species = fct_reorder(species, species_mean_temp, .fun = mean, na.rm = TRUE),
    species_short = fct_reorder(species_short, species_mean_temp, .fun = mean, na.rm = TRUE))

gsw_analysis_table <- read_csv("data/processed/gsw_analysis_table.csv")



## Load functions -------------------------------------------------------------------
### SLmitation ----
compute_stomatal_limitation <- function(data,
                                        reliable_col = "gsw_reliable_manual",
                                        reliable_only = TRUE,
                                        rday_frac = 0.015) {
  data |>
    ungroup() |>
    filter(exclude_entirely == FALSE,
           .data[[reliable_col]] == TRUE | reliable_only == FALSE) |> 
    mutate(
      above_topt = tleaf > topt,
      tk = tleaf + 273.15,
      kc = 404.9 * exp(79430 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham)/1000,
      ko = 278.4 * exp(36380 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham),
      gamma_star = (42.75 * exp(37830 * (tk - 298.15) / (298.15 * 8.314 * tk))) * (pa + d_pcham)/1000,
      poi = 210 * (pa + d_pcham),
      km = kc * (1 + poi / ko),
      ratio = (pci + km) / (pci - gamma_star),
      vcmax_pt = (a * ratio) / (1 - rday_frac * ratio),
      margin = pci - gamma_star) |>
    mutate(
      rday = rday_frac * vcmax_pt,
      ag_no_stomatal = vcmax_pt * (pca - gamma_star) / (pca + km),
      a_no_stomatal  = ag_no_stomatal - rday,
      l = 1 - (a / a_no_stomatal),
      l_final = if_else(
        is.na(a_no_stomatal) | a_no_stomatal <= 0 |
          l < 0 | l > 1 | is.infinite(l) | is.nan(l) |
          gsw < 0 | is.na(gsw),
        NA_real_, l))
}




# PROCESSING ###################################################################
## Create gsw_a80 ----------
gsw_a80 <- gsw_analysis_table |>
  left_join(ind_table |> 
              select(ind, species, aopt, mat) |> 
              mutate(mat_c = mat - mean(mat, na.rm = TRUE)),
            by = join_by(ind, species)) |>
  group_by(id_rep) |>
  arrange(elapsed, .by_group = TRUE) |>
  mutate(
    gsw_reliable_a80 = cumall(tleaf <= topt | a >= 0.8 * aopt)) |>
  ungroup()


# ANALYSIS ######################################################################## 
## Computes stomatal limitation -----------
sl_main <- compute_stomatal_limitation(gsw_a80, "gsw_reliable_a80")

### Range of l above Topt ------
sl_main |>
  filter(above_topt == TRUE) |>
  summarise(min = min(l_final, na.rm = TRUE),
            q05 = quantile(l_final, 0.05, na.rm = TRUE),
            q95 = quantile(l_final, 0.95, na.rm = TRUE),
            max = max(l_final, na.rm = TRUE))

### Filter sl_main ----------
sl_main_f <- sl_main |> 
  filter(above_topt == TRUE, !is.na(l_final)) 

nrow(sl_main_f)                     
sum(is.na(sl_main_f$mat))           
mean(sl_main_f$tleaf)  


## GLMM models ----
sl_model <- glmmTMB(l_final ~ tleaf_c * mat_c + (1 + tleaf_c | species) + (1 + tleaf_c | id_rep),
                    family = beta_family(link = "logit"), data = sl_main_f)
summary(sl_model)

### Test of the interaction
sl_noint <- update(sl_model, . ~ . - tleaf_c:mat_c)
anova(sl_noint, sl_model)

### Final model ----
sl_model_f <- glmmTMB(l_final ~ tleaf_c + (1 + tleaf_c | species) + (1 + tleaf_c | id_rep),
                      family = beta_family(link = "logit"), data = sl_main_f)

summary(sl_model_f)
anova(sl_model_f, sl_model)

centering_constant <- mean(sl_main_f$tleaf - sl_main_f$tleaf_c)

sl_pred <- ggeffects::ggpredict(sl_model_f, terms = "tleaf_c [all]") |>
  as_tibble() |>
  mutate(tleaf = x + centering_constant) |>
  filter(tleaf >= min(sl_main_f$tleaf), tleaf <= max(sl_main_f$tleaf))

## Residuals -------
resid_model_f <- simulateResiduals(sl_model_f)
plot(resid_model_f)

## Curve level check ----------
curve_slopes_l <- sl_main_f |>
  mutate(l_logit = qlogis(l_final)) |>
  group_by(id_rep) |>
  filter(n() >= 5, diff(range(tleaf)) >= 3) |>
  summarise(slope = coef(lm(l_logit ~ tleaf))[2], .groups = "drop")

nrow(curve_slopes_l)
t.test(curve_slopes_l$slope)

## Check gsw rules ----
sl_rules <- c(a80 = "gsw_reliable_a80",
              manual = "gsw_reliable_manual",
              onset = "gsw_reliable")


sl_sensitivity <- purrr::imap_dfr(sl_rules, \(rule, nm) {
  d <- compute_stomatal_limitation(gsw_a80, rule) |>
    filter(above_topt == TRUE, !is.na(l_final))
  
  m0 <- glmmTMB(l_final ~ tleaf_c + (1 + tleaf_c | species) + (1 + tleaf_c | id_rep),
                family = beta_family(link = "logit"), data = d)
  m1 <- update(m0, . ~ . + mat_c + tleaf_c:mat_c)
  
  p_mat <- anova(m0, m1)$`Pr(>Chisq)`[2]
  
  as_tibble(summary(m0)$coefficients$cond, rownames = "term") |>
    filter(term %in% c("tleaf_c")) |>
    mutate(rule = nm, n_points = nrow(d), 
           n_curves = n_distinct(d$id_rep),
           p_mat = p_mat,
           .before = 1)
})

sl_sensitivity

## Relative change in l per °C (delta-method approximation) + P ----------
sl_stats <- summary(sl_model_f)$coefficients$cond["tleaf_c", ]
k_rel <- mean(1 - sl_pred$predicted)
est <- sl_stats["Estimate"] * k_rel * 100
lo  <- (sl_stats["Estimate"] - 1.96 * sl_stats["Std. Error"]) * k_rel * 100
hi  <- (sl_stats["Estimate"] + 1.96 * sl_stats["Std. Error"]) * k_rel * 100
p_txt <- if (sl_stats["Pr(>|z|)"] < 0.001) "p < 0.001" else
  paste0("p = ", signif(sl_stats["Pr(>|z|)"], 2))
sl_label <- paste0("+", round(est, 1), "% per \u00b0C [", round(lo, 1), ", ",
                   round(hi, 1), "]\n", p_txt)

## Data for plots ----
sl_pts <- sl_main |>
  filter(!is.na(l_final)) |>
  mutate(species_ord = fct_reorder(species_short, mat, .fun = mean, na.rm = TRUE))

### Species-level predictions (species slope + intercept, population-level curve effects)
sp_map <- sl_pts |> distinct(species, species_ord)

sl_pred_sp <- sl_main_f |>
  group_by(species) |>
  summarise(lo = min(tleaf), hi = max(tleaf), .groups = "drop") |>
  tidyr::crossing(step = seq(0, 1, length.out = 50)) |>
  mutate(tleaf   = lo + step * (hi - lo),
         tleaf_c = tleaf - centering_constant,
         id_rep  = "new_curve")

sl_pred_sp$predicted <- predict(sl_model_f, newdata = sl_pred_sp,
                                type = "response", allow.new.levels = TRUE)

sl_pred_sp <- sl_pred_sp |> left_join(sp_map, by = "species")

# quick check
sl_pred_sp |> group_by(species_ord) |>
  summarise(min_t = min(tleaf), max_t = max(tleaf),
            l_start = first(predicted), l_end = last(predicted))

# VISUALIZE ####################################################################
## Check stomatal limitation per species -----
sl_main_f |>
  filter(above_topt == TRUE) |>
  ggplot(aes(x = tleaf, y = l_final, group = id_rep)) +
  geom_line(alpha = 0.4) +
  facet_wrap(~ species) +
  labs(x = "Leaf temperature (°C)", y = "Stomatal limitation (l)")

## Plot final -----
sl_cols <- viridisLite::plasma(2, begin = 0.2, end = 0.85)

sl_scales <- list(
  scale_color_manual(values = c("FALSE" = sl_cols[1], "TRUE" = sl_cols[2]),
                     guide = "none"),
  scale_shape_manual(values = c("FALSE" = 1, "TRUE" = 16),
                     labels = c("No", "Yes"),
                     name = expression(bold("Above ")*bolditalic(T)[bold(Opt)]),
                     guide = guide_legend(title.position = "top",
                                          direction = "vertical",
                                          override.aes = list(size = 2, alpha = 1,
                                                              color = sl_cols)))
)

sl_points <- list(
  geom_point(data = sl_pts |> filter(above_topt == FALSE),
             aes(x = tleaf, y = l_final, color = above_topt, shape = above_topt),
             alpha = 0.3, size = trc_br$point * 0.25, stroke = 0.25),
  geom_point(data = sl_pts |> filter(above_topt == TRUE),
             aes(x = tleaf, y = l_final, color = above_topt, shape = above_topt),
             alpha = 0.3, size = trc_br$point * 0.4)
)

# (a) all curves + population line
p_left <- ggplot() +
  sl_points +
  geom_ribbon(data = sl_pred, aes(x = tleaf, ymin = conf.low, ymax = conf.high),
              fill = "black", alpha = 0.25) +
  geom_line(data = sl_pred, aes(x = tleaf, y = predicted),
            linewidth = trc_br$line * 1.8, color = "black") +
  sl_scales +
  scale_x_continuous(limits = c(15, 45), breaks = seq(15, 45, 5)) +
  scale_y_continuous(limits = c(0.04, 0.76), breaks = seq(0.1, 0.7, 0.1)) +
  annotate("text", x = 15.8, y = Inf, label = sl_label,
           hjust = 0, vjust = 1.4, lineheight = 0.95, size = trc_br$geom_text) +
  labs(x = "Leaf temperature (°C)",
       y = expression("Stomatal limitation ("*italic(l)*")")) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.82, 0.1),
        legend.title = element_text(margin = margin(b = 0)),
        legend.key.height = unit(3, "mm"),
        legend.key.spacing.y = unit(0, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank())

# (b) one panel per species: population line + CI (black), species-level line (green)
p_right <- ggplot() +
  sl_points +
  geom_ribbon(data = sl_pred, aes(x = tleaf, ymin = conf.low, ymax = conf.high),
              fill = "black", alpha = 0.25) +
  geom_line(data = sl_pred, aes(x = tleaf, y = predicted),
            linewidth = trc_br$line * 1.2, color = "black") +
  geom_line(data = sl_pred_sp, aes(x = tleaf, y = predicted),
            linewidth = trc_br$line * 3, color = "white") +
  geom_line(data = sl_pred_sp, aes(x = tleaf, y = predicted),
            linewidth = trc_br$line * 1.8, color = "#CC4778") +
  facet_wrap(~ species_ord, nrow = 3) +
  sl_scales +
  scale_x_continuous(limits = c(15, 45), breaks = c(20, 30, 40)) +
  scale_y_continuous(limits = c(0.04, 0.76), breaks = seq(0.1, 0.7, 0.2)) +
  labs(x = NULL, y = NULL) +
  theme(strip.text = element_text(face = "italic", size = trc_br$text * 0.85),
        legend.position = "none")

sl_combined <- (
  p_left + plot_spacer() + p_right +
    plot_layout(widths = c(1, 0.05, 1.4)) +
    plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")) &
  theme(plot.tag          = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position = "topleft",
        plot.tag.location = "plot",
        plot.margin       = margin(1, 1, 1, 1))

sl_combined


# EXPORT #######################################################################
## Figures ------
save_fig(sl_combined, "stomatal_limitation_combined", trc_br, height_mm = 120)
