################################################################################
# Shared figure theme across scripts
################################################################################
#
# Lina Marcela Aragón Baquero
# linamaragonb@gmail.com
# Date: November 19, 2026
#
# Description: This code creates function to make sure all figures are saved 
# using the same parameters
#
################################################################################

# TARGET SIZES #################################################################
.trc_br_targets <- list(
  paper_half   = list(width_mm = 80,  title = 10, text = 9,  tag = 12, point = 3.2, line = 0.66),
  paper        = list(width_mm = 180, title = 12, text = 11, tag = 15, point = 3.6, line = 0.66),
  paper_panels = list(width_mm = 180, title = 10, text = 9,  tag = 9, point = 2.0, line = 0.50),
  slide        = list(width_mm = 300, title = 20, text = 18, tag = 24, point = 3.5, line = 1.30)
)

# `scale` multiplies canvas, fonts, points and lines together. Use scale = 2 if
# the journal wants figures presented at twice their printed size:
# trc_br <- trc_br_setup("paper_panels", scale = 2)
trc_br_params <- function(target = "paper", scale = 1) {
  if (!target %in% names(.trc_br_targets)) {
    stop("target must be one of: ", paste(names(.trc_br_targets), collapse = ", "))
  }
  p <- lapply(.trc_br_targets[[target]], function(x) x * scale)
  p$geom_text <- p$text / ggplot2::.pt   
  p$target    <- target
  p$scale     <- scale
  p
}

# THEME ########################################################################
## Most plots -----
theme_trc_br <- function(p) {
  ggplot2::theme_bw(base_size = p$text,
                    base_line_size = p$line,
                    base_rect_size = p$line) +
    ggplot2::theme(
      panel.grid        = ggplot2::element_blank(),
      panel.border      = ggplot2::element_rect(fill = NA, colour = "black", linewidth = p$line),
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      
      axis.text         = ggplot2::element_text(size = p$text, colour = "black"),
      axis.title        = ggplot2::element_text(size = p$title, colour = "black"),
      axis.ticks        = ggplot2::element_line(colour = "black", linewidth = p$line),
      
      legend.text       = ggplot2::element_text(size = p$text, colour = "black"),
      legend.title      = ggplot2::element_text(size = p$title, colour = "black", face = "bold"),
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      
      strip.background  = ggplot2::element_rect(fill = "grey90", colour = "black", linewidth = p$line),
      strip.text        = ggplot2::element_text(size = p$title, colour = "black"),
      
      plot.title        = ggplot2::element_blank(),
      plot.caption      = ggplot2::element_blank(),
      plot.subtitle     = ggplot2::element_text(size = p$text, colour = "black", hjust = 0),

      plot.tag          = ggplot2::element_text(size = p$tag, face = "bold", colour = "black")
    )
}

## Ridge plots
theme_ridges_trc_br <- function(p) {
  ggplot2::theme(
    panel.border           = ggplot2::element_blank(),
    axis.line.x            = ggplot2::element_line(colour = "black", linewidth = p$line),
    axis.ticks.y           = ggplot2::element_blank(),
    legend.position        = "inside",
    legend.position.inside = c(0.9, 0.95),
    legend.direction       = "horizontal"
  )
}

# SETUP ########################################################################
trc_br_setup <- function(target = "paper", scale = 1) {
  p <- trc_br_params(target, scale)
  
  ggplot2::theme_set(theme_trc_br(p))
  
  set_default <- function(geom, ...) {
    tryCatch(ggplot2::update_geom_defaults(geom, list(...)),
             error = function(e) warning("Could not update defaults for geom_", geom))
  }
  set_default("point",    size = p$point)
  set_default("line",     linewidth = p$line)
  set_default("path",     linewidth = p$line)
  set_default("smooth",   linewidth = p$line)
  set_default("errorbar", linewidth = p$line)
  set_default("hline",    linewidth = p$line)
  set_default("vline",    linewidth = p$line)
  set_default("abline",   linewidth = p$line)
  set_default("text",     size = p$geom_text)
  set_default("label",    size = p$geom_text)
  
  invisible(p)
}

# SPECIES SYMBOLS ##############################################################
species_order  <- c("TETMAC", "GUAGRA", "TABUND", "RANARM", "CORNOD", "CEILUP", "HIMART", "TOURET", "CHRARG")
species_shapes <- setNames(c(1, 16, 0, 15, 2, 17, 5, 18, 6), species_order)

# Re-key a vector named by species code with a script's own lookup, e.g.
#   scale_shape_manual(values = trc_br_key(species_shapes, species_lookup))
trc_br_key <- function(x, lookup) setNames(x, unname(lookup[names(x)]))

# EXPORT #######################################################################
save_fig <- function(plot, name, p,
                     height_mm = NULL,
                     width_mm  = NULL,
                     ratio     = 0.7,
                     formats   = NULL,
                     dir       = NULL) {
  w <- if (is.null(width_mm)) p$width_mm else width_mm * p$scale
  h <- if (is.null(height_mm)) w * ratio else height_mm * p$scale
  
  is_slide <- identical(p$target, "slide")
  if (is.null(formats)) formats <- if (is_slide) "png" else c("pdf", "png")
  if (is.null(dir))     dir     <- if (is_slide) "results/img/slides" else "results/img/results"
  dpi <- if (is_slide) 300 else 600
  
  files <- character(0)
  for (fmt in formats) {
    out_dir <- file.path(dir, fmt)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    file <- file.path(out_dir, paste0(name, ".", fmt))
    
    if (fmt == "pdf") {
      ggplot2::ggsave(file, plot, width = w, height = h, units = "mm",
                      device = grDevices::cairo_pdf)
    } else if (fmt == "png") {
      ggplot2::ggsave(file, plot, width = w, height = h, units = "mm",
                      dpi = dpi, bg = "white")
    } else if (fmt == "tiff") {
      ggplot2::ggsave(file, plot, width = w, height = h, units = "mm",
                      dpi = dpi, bg = "white", compression = "lzw")
    } else {
      stop("Unknown format: ", fmt)
    }
    files <- c(files, file)
  }
  
  size_mb <- round(file.size(files) / 1e6, 1)
  message(paste0(basename(files), " (", size_mb, " MB)", collapse = "\n"))
  invisible(files)
}

save_base_fig <- function(plot_fun, name, p,
                          height_mm = 100,
                          width_mm  = NULL,
                          dir       = "results/img/results") {
  w <- (if (is.null(width_mm)) p$width_mm else width_mm * p$scale) / 25.4  # inches
  h <- height_mm * p$scale / 25.4
  
  files <- character(0)
  for (fmt in c("pdf", "png")) {
    out_dir <- file.path(dir, fmt)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    file <- file.path(out_dir, paste0(name, ".", fmt))
    
    if (fmt == "pdf") {
      grDevices::cairo_pdf(file, width = w, height = h, pointsize = p$text)
    } else {
      grDevices::png(file, width = w, height = h, units = "in",
                     res = 600, pointsize = p$text)
    }
    plot_fun()
    grDevices::dev.off()
    files <- c(files, file)
  }
  
  message(paste0(basename(files), " (", round(file.size(files) / 1e6, 1), " MB)",
                 collapse = "\n"))
  invisible(files)
}