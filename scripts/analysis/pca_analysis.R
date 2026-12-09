################################################################################
# PCA ANALYSIS
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# Date: November 17, 2026
#
# Description: This script uses 10 traits to evalute the multivarite functional
# space occupied by the nine species
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("readr", "tidyverse", "hms", "glue", "nls.multstart", "caret", "pls", 
          "lme4", "lmerTest", "MuMIn", "car", "performance", "ggeffects", 
          "broom.mixed", "glmmTMB", "vegan", "funspace", "pairwiseAdonis",
          "e1071", "correlation", "rstatix", "emmeans", "lmtest", "multcompView",
          "see", "cowplot", "ggtext", "patchwork", "ggrepel", "flextable",
          "tidytext")
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

source("theme_trc_br.R")
trc_br <- trc_br_setup("paper_panels")

## Load data -------------------------------------------------------------------
ind_table <- read_rds("data/processed/total_traits_w.rds") |> 
  mutate(
    species = fct_reorder(species, species_mean_temp, .fun = mean, na.rm = TRUE),
    species_short = fct_reorder(species_short, species_mean_temp, .fun = mean, na.rm = TRUE))

species_temp <- ind_table |> 
  select(species, species_mean_temp) |>  distinct()

## Load functions --------------------------------------------------------------
prep <- function(df, x, y) {
  df |> rename(X = all_of(paste0("PC", x)), Y = all_of(paste0("PC", y)))
}

axis_labs <- function(x, y) {
  labs(x = paste0("PC", x, " (", var_exp[x], "%)"),
       y = paste0("PC", y, " (", var_exp[y], "%)"))
}

## Centroids (mean +/- SE) over faint individual points + trait arrows --------
plot_centroids <- function(x = 1, y = 2, arrows = TRUE, k = 6) {
  leg       <- guide_legend(nrow = 3, byrow = TRUE, title.position = "left",
                            override.aes = list(size = trc_br$point))
  leg_shape <- guide_legend(nrow = 3, byrow = TRUE, title.position = "left")
  
  sc <- prep(scores_all, x, y)
  ld <- prep(load_all, x, y) |>
    mutate(lab = unname(pca_label_lookup[as.character(trait)]))
  cent <- sc |>
    group_by(species_short) |>
    summarise(mx = mean(X), my = mean(Y),
              sex = sd(X) / sqrt(n()), sey = sd(Y) / sqrt(n()),
              .groups = "drop")
  
  p <- ggplot()
  
  # trait arrows (underneath)
  if (arrows == TRUE) {
    p <- p +
      geom_segment(data = ld, aes(x = 0, y = 0, xend = X * k, yend = Y * k),
                   arrow = arrow(length = unit(0.15, "cm")),
                   colour = "grey30", linewidth = trc_br$line * 0.6)
  }
  
  # individual points and species centroids
  p <- p +
    geom_point(data = sc, aes(X, Y, colour = species_short, shape = species_short),
               size = trc_br$point, alpha = 0.5, stroke = 1) +
    geom_segment(data = cent, aes(x = mx - sex, xend = mx + sex, y = my, yend = my,
                                  colour = species_short), linewidth = trc_br$line) +
    geom_segment(data = cent, aes(x = mx, xend = mx, y = my - sey, yend = my + sey,
                                  colour = species_short), linewidth = trc_br$line) +
    geom_point(data = cent, aes(mx, my, colour = species_short, shape = species_short),
               size = trc_br$point * 1.4, stroke = 1)
  
  # trait labels (on top, repelled from each other and from the centroids)
  if (arrows == TRUE) {
    lab_df <- bind_rows(
      ld   |> transmute(x = X * k, y = Y * k, lab = lab),
      cent |> transmute(x = mx,    y = my,    lab = ""))
    
    p <- p +
      ggrepel::geom_text_repel(
        data = lab_df, aes(x = x, y = y, label = lab),
        parse = TRUE, size = trc_br$geom_text, colour = "black",
        bg.color = scales::alpha("white", 0.6), bg.r = 0.15,
        box.padding = 0.25, point.padding = 0.8,
        min.segment.length = Inf, max.overlaps = Inf, seed = 4321)
  }
  
  p +
    scale_colour_viridis_d(name = "Species", option = "plasma", end = 0.9) +
    scale_fill_viridis_d(name = "Species", option = "plasma", end = 0.9) +
    scale_shape_manual(name = "Species", values = shapes9) +
    guides(colour = leg, shape = leg_shape, fill = "none") +
    axis_labs(x, y) +
    theme(
      plot.margin          = margin(1, 3, 1, 1),
      legend.text          = element_markdown(face = "italic", margin = margin(l = 2)),
      legend.title         = element_markdown(face = "bold", hjust = 0),
      legend.key.height    = unit(0.3, "cm"),
      legend.key.spacing.y = unit(0.1, "cm"),
      legend.key.spacing.x = unit(0.3, "cm"),
      legend.position      = "bottom")
}

## Funspace ---------------
make_funspace_plot <- function(pcs) {
  fs <- funspace(x = pca, PCs = pcs, group.vec = sp_ord)
  
  function() {
    layout(matrix(c(1, 1, 1, 2, 3, 4,
                  1, 1, 1, 5, 6, 7,
                  1, 1, 1, 8, 9, 10), nrow = 3, byrow = TRUE))
    
    par(mar = c(3.2, 3.2, 1, 0.5), mgp = c(1.8, 0.5, 0), oma = c(0, 0, 1.2, 0),
      cex.lab = 1, cex.axis = 0.9)
  
    plot(fs, type = "global", quant.plot = TRUE, arrows = TRUE, arrows.length = 0.9)
    plot(fs, type = "groups", quant.plot = TRUE,
         axis.title.x = "", axis.title.y = "")
  
    mtext("(a)", side = 3, outer = TRUE, adj = 0.01, font = 2, line = 0)
    mtext("(b)", side = 3, outer = TRUE, adj = 0.52, font = 2, line = 0)
  }
}

## Load lookup -----------------------------------------------------------------
pca_label_lookup <- c(
  sd = "SD", ss = "SS", gmax = "g[smax]",
  larea = "Larea", lma = "LMA", ldmc = "LDMC", chl = "'[Chl]'",
  topt = "T[Opt]", aopt = "A[Opt]", breadth_80 = "T[Breadth,80]")

figure_label_lookup <- c(
  height            = "Height",
  dbh               = "DBH",
  mat               = "MAT",
  tmax_daily        = "Tmax daily",
  tmax_peak         = "Warmest-month Tmax",
  tmax_dry          = "Tmax dry season",
  tmean_dry         = "Tmean dry season",
  tmean_wet         = "Tmean wet season",
  mat_excl2025      = "MAT excl. 2025",
  river_distance    = "Distance to river",
  larea             = "Larea",
  lma               = "LMA",
  ldmc              = "LDMC",
  lthickness        = "Lthickness",
  chl               = "[Chl]",
  sd                = "SD",
  ss                = "SS",
  pore_length       = "Pore length",
  guard_cell_length = "Guard cell length",
  guard_cell_width  = "Guard cell width",
  saf               = "SAF",
  spi               = "SPI",
  gmax              = "g<sub>smax</sub>",
  topt              = "T<sub>Opt</sub>",
  aopt              = "A<sub>Opt</sub>",
  e                 = "E<sub>A</sub>",
  eh                = "E<sub>D</sub>",
  breadth_50        = "T<sub>Breadth,50</sub> (°C)",
  breadth_80        = "T<sub>Breadth,80</sub> (°C)",
  tmax_80           = "T<sub>Max80</sub>",
  tmax_cr           = "T<sub>Max</sub>",
  tsm_cr            = "TSM",
  vcmax             = "V̂<sub>cMax</sub>")



# PROCESSING ###################################################################
## All traits vectors ------
traits_anatomy <- c("sd", "ss", "saf", "spi", "gmax")
traits_morphology <- c("larea", "lma", "ldmc", "lthickness", "chl")
traits_trc <- c("topt", "aopt", "e", "eh", "breadth_50", "breadth_80", "tmax_cr", "tsm_cr", "vcmax")
all_traits <- c(traits_anatomy, traits_morphology, traits_trc)

ind_table |> 
  select(c(species, all_of(all_traits))) |> 
  group_by(species) |> 
  summarise_all(\(x) sum(!is.na(x))) |> 
  print(width = Inf)

## Traits for PCA ----- 
traits_pca <- c("sd", "ss", "gmax", 
                "larea", "lma", "ldmc", "chl",
                "topt", "aopt",  "breadth_80")

ind_table |>
  mutate(cc = complete.cases(pick(all_of(c(traits_pca))))) |>
  group_by(species) |>
  summarise(n_complete = sum(cc))

pca_table <- ind_table |>
  select(c(species, species_short, all_of(traits_pca))) |>
  drop_na()

pca_final <- pca_table |> 
  mutate(across(all_of(c("larea", "sd", "lma", "chl", "ss")), log))

## Final matrix PCA ------
traits_matrix <- pca_final |> 
  select(-species, -species_short) |> 
  as.data.frame()


# ANALYSIS #####################################################################
## Correlation ----------------
corALL <- as.data.frame(correlation::correlation(ind_table |> 
                                     select(all_of(all_traits)),
                                   include_factors = TRUE, method = "spearman"))

corALL |> 
  filter(p < 0.05,
         rho <= -0.7 | rho >= 0.7)

corALL |> filter(p < 0.05)

corFull <- corALL |>
  mutate(across(c(Parameter1, Parameter2), \(x) factor(x, levels = all_traits))) |>
  select(Parameter1, Parameter2, rho, p)

corFull_f <- bind_rows(
  corFull,
  corFull |> select(Parameter1 = Parameter2, Parameter2 = Parameter1, rho, p)) |> 
  mutate(sig = case_when(p < 0.001 ~ "***",
                         p < 0.01 ~ "**",
                         p < 0.05 ~ "*",
                         .default = ""))

## Skewness --------------
pca_table |> 
  select(-species, -species_short) |> 
  summarise(across(everything(), e1071::skewness)) |>
  pivot_longer(everything(), names_to = "trait", values_to = "skew") |>
  arrange(desc(abs(skew)))

pca_final |> 
  select(-species, -species_short) |> 
  summarise(across(everything(), e1071::skewness)) |>
  pivot_longer(everything(), names_to = "trait", values_to = "skew") |>
  arrange(desc(abs(skew)))


## PCA ----
funspaceDim(traits_matrix)
pca <- princomp(traits_matrix, cor = TRUE)
summary(pca)

### Extract components --------------------
var_exp    <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
scores_all <- data.frame(pca$scores[, 1:3], species_short = pca_final$species_short) |> 
  select(species_short, PC1 = Comp.1, PC2 = Comp.2, PC3 = Comp.3)
load_all   <- data.frame(unclass(pca$loadings)[, 1:3]) |> 
  rownames_to_column(var = "trait") |> 
  select(trait, PC1 = Comp.1, PC2 = Comp.2, PC3 = Comp.3)

### Contribution ---------------------
contrib <- load_all |>
  mutate(across(starts_with("PC"), \(x) round(100 * x^2, 1)))


contrib_long <- contrib |>
  pivot_longer(starts_with("PC"), names_to = "axis", values_to = "contrib") 

contrib_long|> 
  filter(contrib >= (100 / ncol(traits_matrix))) |>
  arrange(axis, desc(contrib))

### Loadings ----------------------
sc_long <- scores_all |> 
  pivot_longer(starts_with("PC"), names_to = "axis", values_to = "scores")

set.seed(4321)
model_axes <- sc_long |>
  group_by(axis) |>
  nest() |>
  mutate(
    # model fits
    lm_mod     = map(data, \(x) lm(scores ~ species_short, data = x)),
    oneway_mod = map(data, \(x) oneway.test(scores ~ species_short, data = x, var.equal = FALSE)),
    
    # assumption checks (scalars, so they print directly)
    levene_p   = map_dbl(data, \(x) levene_test(x, scores ~ species_short)$p[1]),
    bp_stat    = map_dbl(lm_mod, \(x) unname(lmtest::bptest(x)$statistic)),
    bp_p       = map_dbl(lm_mod, \(x) lmtest::bptest(x)$p.value),
    shapiro_W  = map_dbl(lm_mod, \(x) unname(shapiro.test(residuals(x))$statistic)),
    shapiro_p  = map_dbl(lm_mod, \(x) shapiro.test(residuals(x))$p.value),
    
    # tests of species_short differences
    R2         = map_dbl(lm_mod, \(x) summary(x)$r.squared),
    lm_F       = map_dbl(lm_mod, \(x) car::Anova(x)$`F value`[1]),
    lm_p       = map_dbl(lm_mod, \(x) car::Anova(x)$`Pr(>F)`[1]),
    welch_F    = map_dbl(oneway_mod, \(x) unname(x$statistic)),
    welch_df1  = map_dbl(oneway_mod, \(x) unname(x$parameter[1])),
    welch_df2  = map_dbl(oneway_mod, \(x) unname(x$parameter[2])),
    welch_p    = map_dbl(oneway_mod, \(x) x$p.value),
    perm_p     = map_dbl(data, \(x) adonis2(dist(x$scores) ~ species_short, data = x,
                                            permutations = 9999)$`Pr(>F)`[1]),
    
    # pairwise comparisons
    games_howell = map(data, \(x) games_howell_test(x, scores ~ species_short)),
    emm_bh       = map(lm_mod, \(x) as.data.frame(
      emmeans::emmeans(x, pairwise ~ species_short, adjust = "BH")$contrasts))
  ) |>
  ungroup()

#### Summary sig PCs -----
summary_tab <- model_axes |>
  mutate(welch_p_BH = p.adjust(welch_p, method = "BH")) |>
  select(axis, R2, levene_p, bp_p, shapiro_W, shapiro_p,
         lm_F, lm_p, welch_F, welch_df1, welch_df2, welch_p, welch_p_BH, perm_p)
print(summary_tab, width = Inf)

#### Games-Howell pairwise results (valid with unequal variances) ----
gh_all <- model_axes |>
  select(axis, games_howell) |>
  unnest(games_howell)

gh_sig <- gh_all |> filter(p.adj < 0.05) |> arrange(axis, p.adj)
print(gh_sig, n = Inf, width = Inf)      
# print(gh_all, n = Inf, width = Inf)    

#### Letters -----
letters_tab <- model_axes |>
  select(axis, games_howell) |>
  mutate(letters = map(games_howell, \(gh) {
    p <- setNames(gh$p.adj, paste(gh$group1, gh$group2, sep = "-"))
    l <- multcompLetters(p, threshold = 0.05)$Letters
    tibble(species_short = names(l), letter = unname(l))
  })) |>
  select(axis, letters) |>
  unnest(letters)


lab_pos <- sc_long |>
  group_by(axis, species_short) |>
  summarise(y = max(scores) + 0.3, .groups = "drop") |>
  left_join(letters_tab, by = join_by(axis, species_short))

### Betadisper test -----------------
dist_mat <- dist(scale(traits_matrix), method = "euclidean")

bd_test <- betadisper(dist_mat, pca_final$species)
set.seed(4321)
permutest(bd_test, permutations = 9999)

set.seed(4321)
permutest(bd_test, pairwise = TRUE, permutations = 9999)
boxplot(bd_test)

### Permanova species ---------
set.seed(4321)
perm_res <- adonis2(dist_mat ~ species, pca_final, permutations = 9999)

set.seed(4321)
pw <- pairwise.adonis2(dist_mat ~ species, pca_final, nperm = 9999) 

pw_tab <- names(pw)[names(pw) != "parent_call"] |>  
  map(\(name) {
    pair <- pw[[name]]
    data.frame(pair = name, R2 = pair$R2[1], F = pair$F[1], p = pair$`Pr(>F)`[1])
  }) |> 
  list_rbind()

pw_tab$p_BH <- p.adjust(pw_tab$p, method = "BH")
pw_tab |> arrange(p_BH)


# VISUALIZE ####################################################################
## Correlation plot ------------
corplot_f <- corFull_f |> 
  ggplot(aes(Parameter1, Parameter2, fill = rho)) +
  geom_tile() +
  geom_text(aes(label = sig), size = trc_br$geom_text * 0.9) +
  scale_fill_gradient2(name = "\u03c1", limits = c(-1, 1), low = "#1AFF1A",
                       mid = "white", high = "#4B0092") +
  scale_x_discrete(labels = figure_label_lookup) +
  scale_y_discrete(labels = figure_label_lookup) +
  labs(x = NULL, y = NULL) + 
  theme(axis.text.x = element_markdown(angle = 45, hjust = 1),
        axis.text.y = element_markdown())

corplot_f

## Histogram --------
pca_table |> 
  pivot_longer(c(sd:breadth_80), names_to = "trait", values_to = "value") |> 
  ggplot() +
  geom_histogram(aes(x = value), bins = 12) + 
  facet_wrap(~trait, scales = "free")

pca_final |> 
  pivot_longer(c(sd:breadth_80), names_to = "trait", values_to = "value") |> 
  ggplot() +
  geom_histogram(aes(x = value), bins = 12) + 
  facet_wrap(~trait, scales = "free")

## PC contrib -----------------
oi_colors <- palette.colors(palette = "Okabe-Ito")
extended_colors <- c(oi_colors, "#661100")

contrib_plot <- ggplot(contrib_long, aes(x = reorder_within(figure_label_lookup[trait], -contrib, axis), y = contrib, fill = figure_label_lookup[trait])) +
  geom_col(position = position_dodge(width = 2)) +
  geom_hline(yintercept = 100/ncol(traits_matrix), color = "black", 
             linewidth = trc_br$line, 
             linetype = "dashed") +  
  scale_x_reordered() +
  scale_y_continuous(expand = expansion(mult = c(0.01, 0.05))) +
  scale_fill_manual(values = extended_colors) +
  facet_wrap(~ axis, scales = "free_x") + 
  labs(x = NULL, y = "% Contribution", fill = "Trait") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.text = element_markdown())

contrib_plot

## PC scores ------------------
orig_levels <- levels(factor(sc_long$species_short))
sp_colors   <- setNames(viridisLite::plasma(length(orig_levels), end = 0.9), orig_levels)


pc_scores_f <-  sc_long |>
  mutate(
    species_short = fct_reorder(species_short, 
                                ifelse(axis == "PC1", -scores, NA_real_), 
                                .fun = mean, .na_rm = TRUE)) |>  
  ggplot(aes(species_short, scores, color = species_short, fill = species_short)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_boxplot(alpha = 0.5) +
  geom_jitter(width = 0.15, alpha = 0.6) +
  geom_text(data = lab_pos, aes(label = letter, x = species_short, y = y),
            col = "black") +
  scale_fill_manual(values = sp_colors, guide = "none") +
  scale_color_manual(values = sp_colors, guide = "none") +
  labs(x = NULL, y = "Scores") +
  facet_wrap(~ axis, ncol = 1) +
  theme(strip.text  = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"))

pc_scores_f

## PCA -------------------------------------------------------------------------
shapes9 <- unname(species_shapes)

main_fig <- plot_centroids(1, 2, arrows = TRUE, k = 6) +
  plot_spacer() +
  plot_centroids(1, 3, arrows = TRUE, k = 6) +
  guide_area()

main_fig_f <- main_fig +
  plot_layout(design  = "ABC\nDDD",
              guides  = "collect",
              widths  = c(1, 0.05, 1),
              heights = c(1, 0.22)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag             = element_text(face = "bold", size = trc_br$tag),
        plot.tag.position    = "topleft",
        plot.tag.location    = "plot",
        legend.position      = "bottom",
        legend.justification = "center",
        plot.margin          = margin(1, 1, 1, 1))

## Funspace -------------------------
sp_ord <- factor(pca_final$species, levels = species_order) 

funspace_fig_12 <- make_funspace_plot(c(1, 2))
funspace_fig_13 <- make_funspace_plot(c(1, 3))


# EXPORT #######################################################################
## Figures -----
save_fig(corplot_f, "corplot_fig", trc_br, height_mm = 165)

save_fig(contrib_plot, "pc_contrib_fig", trc_br, height_mm = 90)

save_fig(pc_scores_f, "pc_scores_fig", trc_br, width_mm = 127, height_mm = 203)

save_fig(main_fig_f, "pca_main_fig", trc_br, height_mm = 115)

save_base_fig(make_funspace_plot(c(1, 2)), "funspace_pc1_pc2", trc_br, height_mm = 100)

save_base_fig(make_funspace_plot(c(1, 3)), "funspace_pc1_pc3", trc_br, height_mm = 100)
