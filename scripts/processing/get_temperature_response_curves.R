################################################################################
# Extract Assimilation-temperature response curves (ATC)
################################################################################
#
# Lina M. Aragón B.
# linamaragonb@gmail.com
# Date: September 2026
#
# Description: This code extracts the parameters from the assimilation-temperature
# response curves measured at the Boiling River. It applies the match correction
# offset and non-equilibrium corrections following Garen & Michaletz (2024).
# It fits Pawar, Schoolfield and Cunningham & Read models, classifies the
# stomatal response above Topt, detects decoupling onset, summarises VPD,
# and estimates Vcmax at Topt.
#
################################################################################

# SET UP #######################################################################
## Load packages ---------------------------------------------------------------
pkgs <- c("readr", "dplyr", "tidyverse", "nls.multstart", 
          "rTPC", "janitor", "segmented", "flextable")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data -------------------------------------------------------------------
all_trc_files <- list.files(path = "data/raw/temperature_response_curves", 
                            pattern = "^[^.]+$", 
                            recursive = TRUE, 
                            full.names = TRUE)

## Load functions --------------------------------------------------------------
### Read 6800 data -------------------------------------------------------------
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
  
  # Remove instrument messages
  block <- block[!grepl("Stability Definition", block)]
  
  # Remove units line (second line); block[1] is the header
  if (length(block) > 1) block <- block[-2]
  
  data <- read_tsv(I(paste(block, collapse = "\n")), 
                   col_types = cols(.default = "c"), 
                   show_col_types = FALSE)
  data$filename <- filename
  return(data)
}

### Shared helper: conductances, Ci, partial pressures -------------------------
calc_conductances <- function(df) {
  df |> 
    mutate(
      w_leaf = 1000 * 0.61365 * exp(17.502 * tleaf_cnd / (240.97 + tleaf_cnd)) / (pa + d_pcham),
      gtw = e * (1000 - (w_leaf + h2o_s) / 2) / (w_leaf - h2o_s),
      gsw = 2 / ((1/gtw - 1/gbw) + sign(gtw) * sqrt((1/gtw - 1/gbw)^2 +
                                                      4 * k / ((k + 1)^2) * (2 / (gtw * gbw) - 1 / (gbw^2)))),
      gtc = 1 / ((k + 1) / (gsw / 1.6) + 1 / (gbw / 1.37)) +
        k / ((k + 1) / (gsw / 1.6) + k / (gbw / 1.37)),
      ci  = ((gtc - e / 2) * ca - a) / (gtc + e / 2),
      pci = ci * (pa + d_pcham) / 1000,
      pca = (co2_s - ifelse(corr_fact > 1, a * s * 100 / (fan * fan_speed), 0)) * (pa + d_pcham) / 1000
    ) |> 
    dplyr::select(-w_leaf)
}

### Recalculate LI-6800 values -------------------------------------------------
calc_licor6800 <- function(licor) {
  licor |> 
    mutate(
      e  = flow * corr_fact * (h2o_s - h2o_r) / (100 * s * (1000 - corr_fact * h2o_s)),
      a  = flow * corr_fact * (co2_r - co2_s * (1000 - corr_fact * h2o_r) / (1000 - corr_fact * h2o_s)) / (100 * s),
      ca = co2_s - ifelse(corr_fact > 1, a * s * 100, 0),
      rabs       = qin * convert,
      vp_cham    = h2o_s * (pa + d_pcham) / 1000,
      svp_cham   = 0.61365 * exp(17.502 * tair / (240.97 + tair)),
      rh_cham    = vp_cham / svp_cham * 100,
      tleaf_cnd  = tleaf,
      svp_leaf   = 0.61365 * exp(17.502 * tleaf_cnd / (240.97 + tleaf_cnd)),
      vpd_leaf   = svp_leaf - h2o_s * (pa + d_pcham) / 1000,
      lat_h_flux = -e * 44100,
      sen_h_flux = 2 * 29.3 * gbw * 0.92 * (tair - tleaf_cnd)
    ) |> 
    calc_conductances()
}

### Match correct --------------------------------------------------------------
match_correct <- function(data) {
  data |> 
    dplyr::group_by(id_rep) |> 
    dplyr::group_modify(function(a, key) {
      len <- nrow(a)
      
      # If data has 0 or 1 row, interpolation isn't possible
      if (len <= 1) return(a[0, ])
      
      # 1. Check that match point exists
      same_adj <- a$co2_adj[1] == a$co2_adj[len]
      if (!is.na(same_adj) && same_adj == TRUE) {
        warning(paste("Warning: id_rep", key$id_rep, "appears to have no match test point."))
      }
      
      # 2. Linearly interpolate match offset by txchg value
      txchg_diff_total <- a$txchg[len] - a$txchg[1]
      
      if (!is.na(txchg_diff_total) && (txchg_diff_total == 0) == TRUE) {
        a$correction_co2 <- 0
        a$correction_h2o <- 0
      } else {
        a$correction_co2 <- (a$txchg - a$txchg[1]) * (a$co2_adj[len] - a$co2_adj[len - 1]) / txchg_diff_total
        a$correction_h2o <- (a$txchg - a$txchg[1]) * (a$h2o_adj[len] - a$h2o_adj[len - 1]) / txchg_diff_total
      }
      
      # 3. Apply the correction to sample lines
      a$co2_s <- a$co2_s + a$correction_co2
      a$h2o_s <- a$h2o_s + a$correction_h2o
      
      # 4. Recalculate gas exchange variables
      a <- calc_licor6800(a)
      
      # 5. Drop the final match test point
      a[-len, ]
    }) |> 
    dplyr::ungroup()
}

### Compute dynamic assimilation values ----------------------------------------
# Value of y at (time - lag), linear interpolation; NA before the curve starts
lag_interp <- function(time, y, lag) {
  stats::approx(time, y, xout = time - lag, rule = 1, ties = mean)$y
}

noneq_correct_full <- function(data, dt1_c, dt2_c, aV_c, dt1_h, dt2_h, aV_h) {
  
  out <- list()
  
  for (i in unique(data$id_rep)) {
    
    curve <- subset(data, id_rep == i)
    len   <- nrow(curve)
    
    # Need >= 3 points so the derivative has >= 2 values to interpolate
    if (len < 3) next
    
    time <- curve$elapsed
    
    # co2 and h2o in mol/mol
    co <- curve$co2_s / 1e6
    ce <- curve$co2_r / 1e6
    wo <- curve$h2o_s / 1e3
    we <- curve$h2o_r / 1e3
    
    # 1. Effective "dry" CO2 (umol/mol)
    crd <- ce / (1 - we) * 1e6
    csd <- co / (1 - wo) * 1e6
    
    wr <- curve$h2o_r # mmol/mol
    ws <- curve$h2o_s # mmol/mol
    
    # 2. Crd at t - dt1
    crd_dt1 <- lag_interp(time, crd, dt1_c)
    
    # 3-4. dCsd/dt at t - dt2
    dcsd_dt     <- c(NA, diff(csd) / diff(time))
    dcsd_dt_dt2 <- lag_interp(time, dcsd_dt, dt2_c)
    
    # 4.1 Wr at t - dt1
    wr_dt1 <- lag_interp(time, wr, dt1_h)
    
    # 4.2 dWs/dt at t - dt2
    dws_dt     <- c(NA, diff(ws) / diff(time))
    dws_dt_dt2 <- lag_interp(time, dws_dt, dt2_h)
    
    # 5. Dynamic A and E
    s    <- curve$s
    tair <- curve$tair
    flow <- curve$flow
    pa   <- curve$pa
    
    molar_dens <- pa * 1000 / (8.314 * (tair + 273.15))
    
    curve$a <- (crd_dt1 - csd - molar_dens * aV_c / flow * dcsd_dt_dt2) *
      flow / (100 * s) * (1000 - wr) / 1000
    curve$e <- (1 / 1000) * (ws - wr_dt1 + molar_dens * aV_h / flow * dws_dt_dt2) *
      flow / (100 * s) * 1000 / (1000 - ws)
    
    # Recalculate gsw, Ci, etc. with the new A and E
    out[[length(out) + 1]] <- calc_conductances(curve)
  }
  
  bind_rows(out) |> 
    filter(!is.na(a), !is.na(e))
}

### Pawar ----------------------------------------------------------------------
pawar_2018 <- function(temp, r_tref, e, eh, topt) {
  k <- 8.62e-05
  boltzmann.term <- r_tref * (1 + (e / (eh - e))) *
    exp(e / k * (1 / (topt + 273.15) - 1 / (temp + 273.15)))
  inactivation.term <- 1 / (1 + (e / (eh - e)) *
                              exp(eh / k * (1 / (topt + 273.15) - 1 / (temp + 273.15))))
  boltzmann.term * inactivation.term
}

### Cunningham -----------------------------------------------------------------
cunningham_read_2002 <- function(temp, b, tmin, tmax, c) {
  b * (temp - tmin) * (1 - exp(c * (temp - tmax)))
}

### Temperature thresholds function --------------------------------------------
find_threshold_temp <- function(topt, r_tref, e, eh, aopt,
                                fraction, side = c("upper", "lower"),
                                tleaf_min = NULL, tleaf_max = NULL) {
  side   <- match.arg(side)
  target <- aopt * fraction
  f      <- function(temp) pawar_2018(temp, r_tref, e, eh, topt) - target
  
  if (side == "upper") {
    lower_bound <- topt
    upper_bound <- if (!is.null(tleaf_max)) tleaf_max + 20 else 80
  } else {
    lower_bound <- if (!is.null(tleaf_min)) max(0, tleaf_min - 10) else 0
    upper_bound <- topt
    if (f(lower_bound) < 0) return(NA_real_)
  }
  
  if (sign(f(lower_bound)) == sign(f(upper_bound))) return(NA_real_)
  
  tryCatch(
    uniroot(f, lower = lower_bound, upper = upper_bound)$root,
    error = function(e) NA_real_
  )
}

### Fit curves -----------------------------------------------------------------
extract_fit_quality <- function(fit, dat) {
  ss_tot <- sum((dat$a - mean(dat$a, na.rm = TRUE))^2)
  r_sq   <- if (!is.na(ss_tot) && (ss_tot > 0) == TRUE) {
    1 - sum(stats::resid(fit)^2) / ss_tot
  } else NA_real_
  
  tibble(
    AIC  = stats::AIC(fit),
    r_sq = r_sq
  )
}

# Shared loop with progress messages
run_fits <- function(all_dat, fit_one_curve, label) {
  n_curves <- length(unique(all_dat$id_rep))
  counter  <- 0L
  
  message("Starting ", label, " fitting: ", n_curves, " curves")
  
  res <- all_dat |> 
    group_by(id_rep) |> 
    group_modify(function(.x, .y) {
      counter <<- counter + 1L
      message(sprintf("  [%d/%d] Fitting curve: %s", counter, n_curves, .y$id_rep))
      fit_one_curve(.x)
    }) |> 
    ungroup()
  
  message("Done: ", n_curves, " curves fitted")
  res
}

#### Pawar-specific fitting and extraction -------------------------------------
fit_curves_pawar <- function(all_dat) {
  fit_one_curve <- function(dat) {
    dat <- dat |> dplyr::select(tleaf, a) |> filter(!is.na(tleaf), !is.na(a))
    
    fail_out <- tibble(
      n_points = nrow(dat), model = "pawar",
      aopt = NA_real_, e = NA_real_, eh = NA_real_, topt = NA_real_,
      aopt_SE = NA_real_, e_SE = NA_real_, eh_SE = NA_real_, topt_SE = NA_real_,
      tleaf_min_obs = NA_real_, tleaf_max_obs = NA_real_,
      breadth_50 = NA_real_, breadth_80 = NA_real_,
      tmax_80 = NA_real_, tsm_80 = NA_real_,
      AIC = NA_real_, r_sq = NA_real_,
      margin_above = NA_real_, margin_below = NA_real_,
      failure_status = NA_character_
    )
    
    if (nrow(dat) < 5) {
      fail_out$failure_status <- "Rejected: fewer than 5 points"
      return(fail_out)
    }
    
    fit <- tryCatch(
      nls.multstart::nls_multstart(
        a ~ pawar_2018(temp = tleaf, r_tref, e, eh, topt),
        data        = dat,
        iter        = 2500,
        lower       = c(r_tref = -2, e = 0.01, eh = 0.5, topt = 5),
        upper       = c(r_tref = 40, e = 5,    eh = 10,  topt = 55),
        start_lower = c(r_tref = 0,  e = 0.01, eh = 0.5, topt = 5),
        start_upper = c(r_tref = 25, e = 4.5,  eh = 9.5, topt = 50),
        supp_errors = "Y",
        na.action   = stats::na.omit
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      fail_out$failure_status <- "Convergence failure"
      return(fail_out)
    }
    
    tleaf_min_obs <- min(dat$tleaf, na.rm = TRUE)
    tleaf_max_obs <- max(dat$tleaf, na.rm = TRUE)
    
    raw_coefs <- stats::coef(fit)
    sm        <- summary(fit)$coefficients
    
    raw_df <- tibble(model   = "pawar",
                     aopt    = unname(raw_coefs["r_tref"]),
                     e       = unname(raw_coefs["e"]),
                     eh      = unname(raw_coefs["eh"]),
                     topt    = unname(raw_coefs["topt"]),
                     aopt_SE = unname(sm["r_tref", "Std. Error"]),
                     e_SE    = unname(sm["e",      "Std. Error"]),
                     eh_SE   = unname(sm["eh",     "Std. Error"]),
                     topt_SE = unname(sm["topt",   "Std. Error"])) |> 
      mutate(
        failure_status = if_else(!is.na(topt) &
                                   topt >= tleaf_min_obs &
                                   topt <= tleaf_max_obs,
                                 "Success",
                                 "Poor fit: Topt out of observed Tleaf range"))
    
    b50 <- tryCatch(as.numeric(rTPC::get_breadth(fit, level = 0.50)),
                    error = function(e) NA_real_)
    b80 <- tryCatch(as.numeric(rTPC::get_breadth(fit, level = 0.80)),
                    error = function(e) NA_real_)
    
    thr <- function(fraction) {
      find_threshold_temp(raw_df$topt, raw_df$aopt, raw_df$e, raw_df$eh,
                          raw_df$aopt, fraction, "upper",
                          tleaf_max = tleaf_max_obs)
    }
    # Drop thresholds more than 10 °C beyond the data
    cap <- function(x) if_else(x - tleaf_max_obs > 10, NA_real_, x)
    
    # Upper threshold: temperature above Topt where A falls to 80% of Aopt
    tmax_80 <- cap(thr(0.80))
    
    tibble(n_points = nrow(dat)) |>
      bind_cols(raw_df) |>
      bind_cols(tibble(
        tleaf_min_obs = tleaf_min_obs,
        tleaf_max_obs = tleaf_max_obs,
        breadth_50    = b50,
        breadth_80    = b80,
        tmax_80       = tmax_80,
        tsm_80        = tmax_80 - raw_df$topt
      )) |>
      bind_cols(extract_fit_quality(fit, dat)) |> 
      mutate(
        margin_above = tleaf_max_obs - topt,
        margin_below = topt - tleaf_min_obs
      )
  }
  
  run_fits(all_dat, fit_one_curve, "Pawar")
}

#### Schoolfield-specific fitting and extraction ------------------------------
fit_curves_schoolfield <- function(all_dat) {
  fit_one_curve <- function(dat) {
    dat <- dat |> dplyr::select(tleaf, a) |> filter(!is.na(tleaf), !is.na(a))
    
    fail_out <- tibble(
      n_points = nrow(dat), model = "schoolfield",
      r_tref = NA_real_, e = NA_real_, eh = NA_real_, th = NA_real_,
      topt = NA_real_, aopt = NA_real_,
      r_tref_SE = NA_real_, e_SE = NA_real_, eh_SE = NA_real_, th_SE = NA_real_,
      tleaf_min_obs = NA_real_, tleaf_max_obs = NA_real_,
      breadth_50 = NA_real_, breadth_80 = NA_real_,
      tmax_80 = NA_real_, tsm_80 = NA_real_,
      AIC = NA_real_, r_sq = NA_real_,
      failure_status = NA_character_
    )
    
    if (nrow(dat) < 5) {
      fail_out$failure_status <- "Rejected: fewer than 5 points"
      return(fail_out)
    }
    
    fit <- tryCatch(
      nls.multstart::nls_multstart(
        a ~ rTPC::sharpeschoolhigh_1981(temp = tleaf, r_tref, e, eh, th, tref = 25),
        data        = dat,
        iter        = 1000,
        lower       = c(r_tref = -2, e = 0.1, eh = 0.5, th = 0),
        upper       = c(r_tref = 40, e = 5.0, eh = 5.0, th = 60),
        start_lower = c(r_tref = 0,  e = 0.1, eh = 0.5, th = 20),
        start_upper = c(r_tref = 25, e = 5.0, eh = 5.0, th = 50),
        supp_errors = "Y",
        na.action   = stats::na.omit
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      fail_out$failure_status <- "Convergence failure"
      return(fail_out)
    }
    
    tleaf_min_obs <- min(dat$tleaf, na.rm = TRUE)
    tleaf_max_obs <- max(dat$tleaf, na.rm = TRUE)
    
    raw_coefs    <- stats::coef(fit)
    sm           <- summary(fit)$coefficients
    topt_derived <- rTPC::calc_params(fit)$topt
    
    raw_df <- tibble(model     = "schoolfield",
                     r_tref    = unname(raw_coefs["r_tref"]),
                     e         = unname(raw_coefs["e"]),
                     eh        = unname(raw_coefs["eh"]),
                     th        = unname(raw_coefs["th"]),
                     topt      = topt_derived,
                     r_tref_SE = unname(sm["r_tref", "Std. Error"]),
                     e_SE      = unname(sm["e",      "Std. Error"]),
                     eh_SE     = unname(sm["eh",     "Std. Error"]),
                     th_SE     = unname(sm["th",     "Std. Error"])) |> 
      mutate(
        aopt = rTPC::sharpeschoolhigh_1981(topt, r_tref, e, eh, th, tref = 25),
        .after = topt) |> 
      mutate(
        failure_status = if_else(!is.na(topt) &
                                   topt >= tleaf_min_obs &
                                   topt <= tleaf_max_obs,
                                 "Success",
                                 "Poor fit: Topt out of observed Tleaf range"))
    
    b50 <- tryCatch(as.numeric(rTPC::get_breadth(fit, level = 0.50)),
                    error = function(e) NA_real_)
    b80 <- tryCatch(as.numeric(rTPC::get_breadth(fit, level = 0.80)),
                    error = function(e) NA_real_)
    
    find_thr_school <- function(fraction, side) {
      target <- raw_df$aopt * fraction
      f <- function(temp) {
        rTPC::sharpeschoolhigh_1981(temp, raw_df$r_tref, raw_df$e,
                                    raw_df$eh, raw_df$th, tref = 25) - target
      }
      
      if (side == "upper") {
        lower_bound <- raw_df$topt
        upper_bound <- tleaf_max_obs + 20
      } else {
        lower_bound <- max(0, tleaf_min_obs - 10)
        upper_bound <- raw_df$topt
        if (f(lower_bound) < 0) return(NA_real_)
      }
      
      if (sign(f(lower_bound)) == sign(f(upper_bound))) return(NA_real_)
      
      tryCatch(
        uniroot(f, lower = lower_bound, upper = upper_bound)$root,
        error = function(e) NA_real_
      )
    }
    
    tmax_80 <- find_thr_school(0.80, "upper")
    
    tibble(n_points = nrow(dat)) |>
      bind_cols(raw_df) |>
      bind_cols(tibble(
        tleaf_min_obs = tleaf_min_obs,
        tleaf_max_obs = tleaf_max_obs,
        breadth_50    = b50,
        breadth_80    = b80,
        tmax_80       = tmax_80,
        tsm_80        = tmax_80 - raw_df$topt)) |>
      bind_cols(extract_fit_quality(fit, dat))
  }
  
  run_fits(all_dat, fit_one_curve, "Schoolfield")
}

#### Cunningham & Read (2002) fitting and extraction ---------------------------
fit_curves_cunningham <- function(all_dat) {
  fit_one_curve <- function(dat) {
    dat <- dat |> dplyr::select(tleaf, a) |> filter(!is.na(tleaf), !is.na(a))
    
    fail_out <- tibble(
      n_points = nrow(dat), model = "cunningham",
      b = NA_real_, tmin_cr = NA_real_, tmax_cr = NA_real_, c_cr = NA_real_,
      tmax_cr_SE = NA_real_, AIC_cr = NA_real_, r_sq_cr = NA_real_,
      tleaf_max_obs_cr = NA_real_, extrap_cr = NA_real_,
      failure_status = NA_character_
    )
    
    if (nrow(dat) < 5) {
      fail_out$failure_status <- "Rejected: fewer than 5 points"
      return(fail_out)
    }
    
    tleaf_min_obs <- min(dat$tleaf, na.rm = TRUE)
    tleaf_max_obs <- max(dat$tleaf, na.rm = TRUE)
    
    fit <- tryCatch(
      nls.multstart::nls_multstart(
        a ~ cunningham_read_2002(temp = tleaf, b, tmin, tmax, c),
        data        = dat,
        iter        = 1000,
        lower       = c(b = 0.01, tmin = tleaf_min_obs - 25, tmax = tleaf_max_obs,      c = 0.01),
        upper       = c(b = 5,    tmin = tleaf_min_obs - 2,  tmax = tleaf_max_obs + 25, c = 3),
        start_lower = c(b = 0.1,  tmin = tleaf_min_obs - 20, tmax = tleaf_max_obs,      c = 0.05),
        start_upper = c(b = 2,    tmin = tleaf_min_obs - 5,  tmax = tleaf_max_obs + 10, c = 1),
        supp_errors = "Y",
        na.action   = stats::na.omit
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      fail_out$failure_status <- "Convergence failure"
      return(fail_out)
    }
    
    coefs <- stats::coef(fit)
    sm    <- summary(fit)$coefficients
    
    tibble(
      n_points       = nrow(dat),
      model          = "cunningham",
      b              = unname(coefs["b"]),
      tmin_cr        = unname(coefs["tmin"]),
      tmax_cr        = unname(coefs["tmax"]),
      c_cr           = unname(coefs["c"]),
      tmax_cr_SE     = unname(sm["tmax", "Std. Error"]),
      failure_status = "Success"
    ) |>
      bind_cols(
        extract_fit_quality(fit, dat) |> rename(AIC_cr = AIC, r_sq_cr = r_sq)
      ) |>
      mutate(
        tleaf_max_obs_cr = tleaf_max_obs,
        extrap_cr        = tmax_cr - tleaf_max_obs   # how far beyond the data Tmax sits
      )
  }
  
  run_fits(all_dat, fit_one_curve, "Cunningham & Read")
}

### Extract fitted values ------------------------------------------------------
extract_fitted_values <- function(fit_params) {
  fit_params |>
    filter(failure_status == "Success") |>
    group_by(id_rep) |>
    group_modify(function(params, key) {
      temp_grid <- seq(params$tleaf_min_obs, params$tleaf_max_obs, by = 0.5)
      tibble(
        tleaf  = temp_grid,
        a_pred = pawar_2018(temp   = temp_grid,
                            r_tref = params$aopt,
                            e      = params$e,
                            eh     = params$eh,
                            topt   = params$topt)
      )
    }) |>
    ungroup()
}

### Reference value at Topt (mean within ±1 °C of Topt) -------------------------
# Used to express slopes as % of the value at Topt per °C. A at Topt (~ Aopt) is
# always clearly positive, so slopes stay meaningful even if A approaches zero.
ref_at_topt <- function(dat, var, topt, window = 1) {
  v <- dat[[var]][abs(dat$tleaf - topt) <= window]
  v <- v[!is.na(v)]
  if (length(v) == 0) v <- dat[[var]][which.min(abs(dat$tleaf - topt))]
  mean(v)
}

### Classify stomatal response above Topt ---------------------------------------
# Slopes are % of the value at Topt per °C, so variables and leaves are comparable
classify_stomatal_response <- function(dat, min_n = 10, flat_tol = 1, ref_window = 1) {
  topt  <- dat$topt[1]
  ref   <- c(a     = ref_at_topt(dat, "a",     topt, ref_window),
             gsw   = ref_at_topt(dat, "gsw",   topt, ref_window),
             ci_ca = ref_at_topt(dat, "ci_ca", topt, ref_window))
  above <- dat |> filter(tleaf > topt, !is.na(a), !is.na(gsw), !is.na(ci_ca))
  
  na_out <- tibble(n_above = nrow(above), a_slope = NA_real_, gsw_slope = NA_real_,
                   ci_ca_slope = NA_real_, vpd_slope = NA_real_, response = NA_character_)
  if (nrow(above) < min_n) return(na_out)
  
  rel_slope <- function(var) unname(coef(lm(above[[var]] ~ above$tleaf))[2]) / ref[[var]] * 100
  
  a_s   <- rel_slope("a")
  gsw_s <- rel_slope("gsw")
  ci_s  <- rel_slope("ci_ca")
  vpd_s <- unname(coef(lm(vpd_leaf ~ tleaf, data = above))[2])  # kPa per °C
  
  tibble(
    n_above     = nrow(above),
    a_slope     = a_s,
    gsw_slope   = gsw_s,
    ci_ca_slope = ci_s,
    vpd_slope   = vpd_s,
    response = case_when(
      a_s >= -flat_tol                         ~ "weak A decline",
      gsw_s >  flat_tol & ci_s >  flat_tol     ~ "strong decoupling",
      abs(gsw_s) <= flat_tol & ci_s > flat_tol ~ "weak decoupling",
      gsw_s < -flat_tol & ci_s >  flat_tol     ~ "non-stomatal limitation",
      gsw_s < -flat_tol & ci_s < -flat_tol     ~ "stomatal limitation",
      gsw_s < -flat_tol                        ~ "proportional coupling",
      gsw_s >  flat_tol                        ~ "gsw rising, Ci/Ca flat",
      TRUE                                     ~ "unclassified"
    )
  )
}

### Detect late decoupling onset (breakpoint in gsw above Topt) -----------------
detect_gsw_onset <- function(dat, min_n = 15, ref_window = 1) {
  topt  <- dat$topt[1]
  ref   <- c(a     = ref_at_topt(dat, "a",     topt, ref_window),
             gsw   = ref_at_topt(dat, "gsw",   topt, ref_window),
             ci_ca = ref_at_topt(dat, "ci_ca", topt, ref_window))
  above <- dat |> 
    filter(tleaf > topt, !is.na(gsw), !is.na(a), !is.na(ci_ca)) |> 
    arrange(tleaf)
  
  na_out <- tibble(n_above = nrow(above), onset_tleaf = NA_real_,
                   gsw_slope_before = NA_real_, gsw_slope_after = NA_real_,
                   a_slope_after = NA_real_, ci_slope_after = NA_real_)
  if (nrow(above) < min_n) return(na_out)
  
  lm0 <- lm(gsw ~ tleaf, data = above)
  seg <- tryCatch(segmented::segmented(lm0, seg.Z = ~ tleaf), error = function(e) NULL)
  if (is.null(seg) || is.null(seg$psi)) return(na_out)
  
  onset <- seg$psi[1, "Est."]
  after <- above |> filter(tleaf > onset)
  if (nrow(after) < 5) return(na_out)
  
  rel_slope <- function(d, var) unname(coef(lm(d[[var]] ~ d$tleaf))[2]) / ref[[var]] * 100
  sl <- segmented::slope(seg)$tleaf
  
  tibble(
    n_above          = nrow(above),
    onset_tleaf      = onset,
    gsw_slope_before = sl[1, "Est."] / ref[["gsw"]] * 100,
    gsw_slope_after  = sl[2, "Est."] / ref[["gsw"]] * 100,
    a_slope_after    = rel_slope(after, "a"),
    ci_slope_after   = rel_slope(after, "ci_ca")
  )
}

### Fit Vcmax ------------------------------------------------------------------
margin_sensitivity_check <- function(data, thresholds = c(5, 10, 20, 25, 30, 50),
                                     topt_window = 2, rday_frac = 0.015) {
  
  base <- data |> 
    filter(gsw_reliable == TRUE) |> 
    mutate(
      tk = tleaf + 273.15,
      kc = 404.9 * exp(79430 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham) / 1000,
      ko = 278.4 * exp(36380 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham),
      gamma_star = (42.75 * exp(37830 * (tk - 298.15) / (298.15 * 8.314 * tk))) * (pa + d_pcham) / 1000,
      poi = 210 * (pa + d_pcham),
      km = kc * (1 + poi / ko)
    ) |> 
    filter(abs(tleaf - topt) <= topt_window,
           pci > gamma_star) |> 
    mutate(
      ratio = (pci + km) / (pci - gamma_star),
      vcmax_pt = (a * ratio) / (1 - rday_frac * ratio),
      margin = pci - gamma_star
    ) |> 
    filter(vcmax_pt > 0, !is.infinite(vcmax_pt))
  
  map_dfr(thresholds, function(thresh) {
    base |> 
      filter(margin >= thresh) |> 
      group_by(ind, species) |> 
      summarise(
        vcmax = mean(vcmax_pt, na.rm = TRUE),
        n_points_vcmax = sum(!is.na(vcmax_pt)),
        .groups = "drop"
      ) |> 
      mutate(margin_threshold = thresh)
  })
}

fit_vcmax_topt <- function(data, margin_checked_vcmax, min_n_vcmax,
                           topt_window = 2, rday_frac = 0.015) {
  data |> 
    filter(gsw_reliable == TRUE, exclude_entirely == FALSE) |> 
    mutate(
      tk = tleaf + 273.15,
      kc = 404.9 * exp(79430 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham) / 1000, # Pa
      ko = 278.4 * exp(36380 * (tk - 298.15) / (298.15 * 8.314 * tk)) * (pa + d_pcham),        # Pa
      gamma_star = (42.75 * exp(37830 * (tk - 298.15) / (298.15 * 8.314 * tk))) * (pa + d_pcham) / 1000, # Pa
      poi = 210 * (pa + d_pcham), # Pa
      km = kc * (1 + poi / ko)) |> 
    filter(abs(tleaf - topt) <= topt_window,
           pci > gamma_star) |> 
    mutate(
      ratio = (pci + km) / (pci - gamma_star),
      vcmax_pt = (a * ratio) / (1 - rday_frac * ratio),
      margin = pci - gamma_star) |> 
    filter(vcmax_pt > 0, !is.infinite(vcmax_pt), margin >= margin_checked_vcmax) |> 
    group_by(ind, species) |> 
    summarise(
      vcmax = mean(vcmax_pt, na.rm = TRUE),
      vcmax_se = sd(vcmax_pt, na.rm = TRUE) / sqrt(sum(!is.na(vcmax_pt))),
      n_points_vcmax = sum(!is.na(vcmax_pt)),
      .groups = "drop") |> 
    mutate(
      vcmax    = if_else(n_points_vcmax >= min_n_vcmax, vcmax, NA_real_),
      vcmax_se = if_else(n_points_vcmax >= min_n_vcmax, vcmax_se, NA_real_)
    )
}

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

### Licor name fixes after clean_names() -----
licor_name_fix <- c(
  vp_cham  = "v_pcham",
  svp_cham = "sv_pcham",
  rh_cham  = "r_hcham",
  svp_leaf = "sv_pleaf",
  vpd_leaf = "vp_dleaf"
)

### Non-equilibrium correction parameters -----
# Each set: dt1_c, dt2_c, aV_c, dt1_h, dt2_h, aV_h
noneq_params <- list(
  list(pars = c(dt1_c = 3.99, dt2_c = 2.56, aV_c = 66.5, dt1_h = 4.92, dt2_h = 4.57, aV_h = 77.3),
       ids  = c("002_HIMART_1", "002_HIMART_2", "004_RANARM_1", "007_CORNOD_1", "011_TABUND_2",
                "017_TOURET_1", "018_TOURET_1", "019_CORNOD_1", "020_RANARM_1", "023_TABUND_1",
                "027_TOURET_1", "027_TOURET_2", "028_TABUND_1", "029_GUAGRA_1", "030_GUAGRA_2",
                "030_GUAGRA_3", "031_TABUND_1", "034_HIMART_2", "039_GUAGRA_1", "040_HIMART_1",
                "041_TOURET_1", "042_HIMART_1", "042_HIMART_2", "043_TOURET_1", "047_HIMART_1",
                "050_GUAGRA_1", "051_GUAGRA_2", "051_GUAGRA_3", "054_GUAGRA_1", "055_TETMAC_1",
                "056_TETMAC_1", "057_GUAGRA_1", "058_TABUND_1", "061_TETMAC_1", "061_TETMAC_2",
                "062_TETMAC_1", "066_CORNOD_1", "070_RANARM_1", "072_RANARM_1", "073_CHRARG_1",
                "074_RANARM_1", "077_CHRARG_1", "078_CORNOD_1", "080_CHRARG_1", "083_CHRARG_1",
                "087_CHRARG_1", "091_CORNOD_1", "094_CEILUP_1", "102_RANARM_1", "103_RANARM_1",
                "105_RANARM_1", "109_HIMART_1", "112_TETMAC_1", "114_LONSPE_1", "114_LONSPE_2")),
  list(pars = c(dt1_c = 4.3, dt2_c = 2.76, aV_c = 66.5, dt1_h = 4.92, dt2_h = 4.57, aV_h = 77.3),
       ids  = c("028_TABUND_2", "085_CHRARG_1")),
  list(pars = c(dt1_c = 4.58, dt2_c = 2.77, aV_c = 66.7, dt1_h = 4.2, dt2_h = 3.96, aV_h = 77.2),
       ids  = c("025_TOURET_1", "032_HIMART_1", "033_TOURET_1", "035_TABUND_1")),
  list(pars = c(dt1_c = 3.34, dt2_c = 2.09, aV_c = 66.9, dt1_h = 3.98, dt2_h = 3.85, aV_h = 77.3),
       ids  = c("001_CORNOD_1", "005_TOURET_1", "009_TABUND_1", "010_CEILUP_1", "011_TABUND_1",
                "015_TABUND_1", "016_HIMART_1", "022_TOURET_1", "036_HIMART_1", "044_HIMART_1",
                "046_CEILUP_1", "046_CEILUP_2", "051_GUAGRA_1", "063_GUAGRA_1", "064_CORNOD_1",
                "071_CEILUP_1", "079_CHRARG_1", "092_CEILUP_1", "099_TABUND_1", "104_CEILUP_1",
                "106_RANARM_1", "107_CHRARG_1", "108_CORNOD_1", "110_HIMART_1", "111_TETMAC_1",
                "111_TETMAC_2")),
  list(pars = c(dt1_c = 3.63, dt2_c = 2.22, aV_c = 66.7, dt1_h = 3.13, dt2_h = 3.26, aV_h = 78),
       ids  = c("012_TABUND_1", "012_TABUND_2", "013_CORNOD_1", "068_RANARM_1")),
  list(pars = c(dt1_c = 2.35, dt2_c = 1.35, aV_c = 67, dt1_h = 3.09, dt2_h = 3.38, aV_h = 77.6),
       ids  = c("030_GUAGRA_1", "034_HIMART_1", "038_CEILUP_1")),
  list(pars = c(dt1_c = 1.65, dt2_c = 1.24, aV_c = 67.2, dt1_h = 2.23, dt2_h = 2.79, aV_h = 78.5),
       ids  = c("008_CORNOD_1", "009_TABUND_2", "016_HIMART_2", "026_HIMART_1", "037_CEILUP_1",
                "060_GUAGRA_1", "065_CORNOD_1", "071_CEILUP_2", "075_CHRARG_1", "088_GUAGRA_1",
                "090_CHRARG_1", "093_CEILUP_1", "100_CEILUP_1", "101_CEILUP_1", "107_CHRARG_2",
                "113_LONSPE_1", "113_LONSPE_2")),
  list(pars = c(dt1_c = 2.11, dt2_c = 1.37, aV_c = 66.8, dt1_h = 2.17, dt2_h = 2.61, aV_h = 78.5),
       ids  = c("014_TABUND_1"))
)

### Curves removed, with reason -----
# Every measured curve not listed here is kept (checked by curve_status below)
id_remove_tbl <- tibble::tribble(
  ~id_rep,         ~reason,
  # Match stage: final log after the rematch was not recorded
  "002_HIMART_1",  "match correction",
  "051_GUAGRA_3",  "match correction",
  # Topt outside the measured range
  "034_HIMART_1",  "Topt out of range",
  "035_TABUND_1",  "Topt out of range",
  "051_GUAGRA_1",  "Topt out of range",
  "061_TETMAC_2",  "Topt out of range",
  "107_CHRARG_1",  "Topt out of range",
  "108_CORNOD_1",  "Topt out of range",
  # Automatic flags
  "002_HIMART_2",  "automatic flags",
  "009_TABUND_1",  "automatic flags",
  "016_HIMART_2",  "automatic flags",
  "019_CORNOD_1",  "automatic flags",
  "020_RANARM_1",  "automatic flags",
  "028_TABUND_1",  "automatic flags",
  "030_GUAGRA_1",  "automatic flags",
  "030_GUAGRA_2",  "automatic flags",
  "030_GUAGRA_3",  "automatic flags",
  "036_HIMART_1",  "automatic flags",
  "051_GUAGRA_2",  "automatic flags",
  "066_CORNOD_1",  "automatic flags",
  "071_CEILUP_2",  "automatic flags",
  "085_CHRARG_1",  "automatic flags",
  "100_CEILUP_1",  "automatic flags",
  "101_CEILUP_1",  "automatic flags",
  # Visual inspection: no measurable peak, or shape the model cannot represent
  "031_TABUND_1",  "visual: crash after peak",
  "032_HIMART_1",  "visual: crash and recovery",
  "033_TOURET_1",  "visual: second peak",
  "057_GUAGRA_1",  "visual: no peak in range",
  "026_HIMART_1", "visual: no rising side",
  "040_HIMART_1", "visual: no rising side",
  "072_RANARM_1",  "visual: no rising side",
  "091_CORNOD_1",  "visual: no rising side",
  "102_RANARM_1", "visual: no rising side",
  # Duplicates: another curve of the same individual retained
  "011_TABUND_2",  "duplicate",
  "012_TABUND_2",  "duplicate",
  "027_TOURET_1",  "duplicate",
  "042_HIMART_1",  "duplicate",
  "046_CEILUP_1",  "duplicate",
  "111_TETMAC_2",  "duplicate",
  # Species not in this study
  "113_LONSPE_1",  "species not in study",
  "113_LONSPE_2",  "species not in study",
  "114_LONSPE_1",  "species not in study",
  "114_LONSPE_2",  "species not in study"
)

id_remove <- id_remove_tbl$id_rep

### gsw cutoffs (manual inspection) -----
# Main analysis only uses: exclude_entirely, and cutoff_tleaf for category "late_disturbance".
# All other cutoffs are used only in the sensitivity version (gsw_reliable_manual).
gsw_cutoff_manual <- tibble::tribble(
  ~ind, ~species, ~category,                                ~cutoff_tleaf, ~exclude_entirely,
  1,    "CORNOD", "clean",                                  NA,            FALSE,
  4,    "RANARM", "clean",                                  NA,            FALSE,
  5,    "TOURET", "clean",                                  NA,            FALSE,
  7,    "CORNOD", "clean",                                  NA,            FALSE,
  8,    "CORNOD", "late_instability",                       35,            FALSE,
  9,    "TABUND", "clean",                                  NA,            FALSE,
  10,   "CEILUP", "late_instability",                       35,            FALSE,
  11,   "TABUND", "late_instability",                       35,            FALSE,
  12,   "TABUND", "clean",                                  NA,            FALSE,
  13,   "CORNOD", "clean",                                  NA,            FALSE,
  14,   "TABUND", "late_instability",                       35,            FALSE,
  15,   "TABUND", "clean",                                  NA,            FALSE,
  16,   "HIMART", "late_instability_mild",                  35,            FALSE,
  18,   "TOURET", "late_instability_mild",                  37.5,          FALSE,
  22,   "TOURET", "late_instability",                       35,            FALSE,
  23,   "TABUND", "ascending_gsw",                          35,            FALSE,
  25,   "TOURET", "clean",                                  NA,            FALSE,
  26,   "HIMART", "ci_decoupling",                          30,            FALSE,
  27,   "TOURET", "late_instability_mild",                  35,            FALSE,
  28,   "TABUND", "late_instability",                       35,            FALSE,
  31,   "TABUND", "noisy_throughout",                       NA,            TRUE,
  34,   "HIMART", "clean",                                  NA,            FALSE,
  37,   "CEILUP", "ascending_gsw",                          37.5,          FALSE,
  38,   "CEILUP", "ascending_gsw",                          35,            FALSE,
  39,   "GUAGRA", "late_instability",                       41,            FALSE,
  40,   "HIMART", "clean",                                  NA,            FALSE,
  41,   "TOURET", "late_instability_sharp_tail",            40,            FALSE,
  42,   "HIMART", "clean",                                  NA,            FALSE,
  43,   "TOURET", "late_instability_sharp_tail",            40,            FALSE,
  44,   "HIMART", "all_crash_together",                     30,            FALSE,
  46,   "CEILUP", "late_instability",                       37.5,          FALSE,
  47,   "HIMART", "clean",                                  NA,            FALSE,
  50,   "GUAGRA", "all_crash_together_ci_spike",            35,            FALSE,
  54,   "GUAGRA", "clean_mild_noise",                       35,            FALSE,
  55,   "TETMAC", "clean",                                  NA,            FALSE,
  56,   "TETMAC", "clean",                                  NA,            FALSE,
  57,   "GUAGRA", "clean_mild_noise",                       35,            FALSE,
  58,   "TABUND", "late_instability",                       35,            FALSE,
  60,   "GUAGRA", "clean_mild_noise",                       37.5,          FALSE,
  61,   "TETMAC", "late_instability_mild",                  37.5,          FALSE,
  62,   "TETMAC", "all_crash_together",                     37.5,          FALSE,
  63,   "GUAGRA", "late_instability",                       37.5,          FALSE,
  64,   "CORNOD", "late_instability",                       35,            FALSE,
  65,   "CORNOD", "clean",                                  NA,            FALSE,
  68,   "RANARM", "late_instability",                       35,            FALSE,
  70,   "RANARM", "late_instability_mild_noisy",            35,            FALSE,
  73,   "CHRARG", "late_instability",                       40,            FALSE,
  74,   "RANARM", "late_noisy_throughout",                  40,            FALSE,
  75,   "CHRARG", "clean",                                  NA,            FALSE,
  77,   "CHRARG", "clean_increasing_ci",                    40,            FALSE,
  78,   "CORNOD", "late_instability",                       40,            FALSE,
  79,   "CHRARG", "clean",                                  NA,            FALSE,
  80,   "CHRARG", "late_instability",                       35,            FALSE,
  83,   "CHRARG", "late_disturbance",                       37.5,          FALSE,
  87,   "CHRARG", "late_instability_mild",                  36,            FALSE,
  88,   "GUAGRA", "late_instability",                       40,            FALSE,
  90,   "CHRARG", "ci_decoupling",                          35,            FALSE,
  92,   "CEILUP", "late_instability",                       40,            FALSE,
  93,   "CEILUP", "clean_mild_noise",                       33,            FALSE,
  94,   "CEILUP", "late_instability",                       37.5,          FALSE,
  99,   "TABUND", "late_instability",                       35,            FALSE,
  102,  "RANARM", "late_instability",                       35,            FALSE,
  103,  "RANARM", "late_disturbance",                       39,            FALSE,
  105,  "RANARM", "late_instability",                       30,            FALSE,
  106,  "RANARM", "late_instability",                       35,            FALSE,
  107,  "CHRARG", "ci_decoupling",                          37.5,          FALSE,
  109,  "HIMART", "late_instability",                       35,            FALSE,
  110,  "HIMART", "all_crash_together",                     30,            FALSE,
  111,  "TETMAC", "late_instability",                       32,            FALSE,
  112,  "TETMAC", "clean",                                  NA,            FALSE
) |> 
  arrange(ind)

### Curves with a measurement disturbance: keep only Topt, Aopt and E -----
disturbance_keys <- gsw_cutoff_manual |> 
  filter(category == "late_disturbance") |> 
  transmute(key = str_c(ind, species, sep = "_")) |> 
  pull(key)

# PROCESSING ###################################################################
## COMBINED RAW TABLE ##########
### Read all the temperature response curves -----
licor_raw <- lapply(all_trc_files, read_6800)

### Combine all the trc in one dataset ----
licor_combine <- bind_rows(licor_raw) |> 
  clean_names() |> 
  rename(any_of(licor_name_fix)) |> 
  type_convert(guess_integer = FALSE,  
               na = c("", "NA", "nan", "NaN", "None", "-", "--:--:--"))

### Create id_1 and id_2 to find mismatches between the filename and the ind and species entered ----
licor_combine_1 <- licor_combine |> 
  mutate(ind_2 = str_match(filename, pattern = "logdata_(\\d+)")[,2],
         species_2 = str_match(filename, pattern = "logdata_\\d+_([A-Za-z]+)")[,2],
         id_1 = str_c(ind, species, sep = "_"),
         id_2 = str_c(ind_2, species_2, sep = "_"),
         .after = species) 

unique_inds_1 <- licor_combine_1 |> 
  distinct(id_1, id_2, .keep_all = TRUE)

mismatches <- unique_inds_1 |> 
  dplyr::filter(id_1 != id_2 | is.na(id_1) | is.na(id_2)) |> 
  dplyr::select(ind, species, ind_2, species_2, id_1, id_2); mismatches

### Fix mismatches ------
licor_combine_f <- licor_combine_1 |> 
  mutate(
    ind = case_when(id_2 == "038_CEILUP" ~ "038",
                    TRUE ~ ind),
    species = case_when(id_2 == "038_CEILUP" ~ "CEILUP",
                        id_2 == "104_CEILUP" ~ "CEILUP",
                        TRUE ~ species),
    id = str_c(ind, species, sep = "_"),
    ind = as.numeric(ind)) |> 
  dplyr::select(!c(ind_2, species_2, id_1, id_2)) |> 
  relocate(id, .before = ind)

unique(licor_combine_f$ind)

### Find if there are individuals measured twice ----
multiple_measurements <- licor_combine_f |> 
  mutate(date = str_extract(filename, "\\d{4}-\\d{2}-\\d{2}")) |> 
  group_by(id) |> 
  summarize(
    n_files = n_distinct(filename),
    n_dates = n_distinct(date)) |> 
  dplyr::filter(n_files > 1 | n_dates > 1)

### Include rep column, id_rep, set stomatal ratio (k) to 0 -----
licor_combine_f_rep <- licor_combine_f |> 
  group_by(id) |> 
  arrange(filename, .by_group = TRUE) |>
  mutate(rep = dense_rank(filename), .after = species) |>          
  ungroup() |> 
  mutate(id_rep = str_c(id, "_", rep), .after = id) |> 
  mutate(k = 0)

### Find the flow and flow_r combinations used for the non-equilibrium corrections ----
flow_per_rep <- licor_combine_f_rep |> 
  mutate(flow_round = round(flow),
         flow_r_round = round(flow_r)) |> 
  group_by(id_rep) |> 
  summarise(
    min_flow = min(flow_round, na.rm = TRUE),
    max_flow = max(flow_round, na.rm = TRUE),
    min_flow_r = min(flow_r_round, na.rm = TRUE),
    max_flow_r = max(flow_r_round, na.rm = TRUE),
    n = n()
  )

flow_per_rep |> dplyr::filter(between(min_flow, 240, 260)) |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 290, 310)) |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 340, 360)) |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 390, 410), between(min_flow_r, 587, 800))  |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 390, 410), between(min_flow_r, 900, 1100)) |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 490, 510)) |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 590, 610), between(min_flow_r, 400, 462))  |> pull(id_rep)
flow_per_rep |> dplyr::filter(between(min_flow, 590, 610), between(min_flow_r, 800, 1000)) |> pull(id_rep)

## CORRECTIONS ##########
### Match correct + recalculate LI-6800 values ------
match_correct_t <- match_correct(licor_combine_f_rep)

match_correct_t_f <- match_correct_t |> 
  filter_out(id_rep %in% c("002_HIMART_1", "051_GUAGRA_3"))

### Non-equilibrium correction ----
results_list <- list()

for (rep_id in unique(match_correct_t_f$id_rep)) {
  
  set_idx <- which(vapply(noneq_params, \(p) rep_id %in% p$ids, logical(1)))
  
  if (length(set_idx) == 0) {
    warning(paste("No parameter set for", rep_id, "- skipping"))
    next
  }
  
  p <- noneq_params[[set_idx[1]]]$pars
  
  results_list[[rep_id]] <- noneq_correct_full(
    data  = match_correct_t_f |> dplyr::filter(id_rep == rep_id),
    dt1_c = p[["dt1_c"]], dt2_c = p[["dt2_c"]], aV_c = p[["aV_c"]],
    dt1_h = p[["dt1_h"]], dt2_h = p[["dt2_h"]], aV_h = p[["aV_h"]]
  )
}

noneq_correct_t <- bind_rows(results_list)

### Remove first and last logged points (spikes) in 104 ----
noneq_correct_t <- noneq_correct_t |> 
  group_by(id_rep) |> 
  filter(!(id_rep == "104_CEILUP_1" & (row_number() == 1 | row_number() == n()))) |> 
  ungroup()

## CURVE FITTING ##########
### Fit curves ----------
set.seed(4321)
fit_curves_all_pawar       <- fit_curves_pawar(noneq_correct_t)
fit_curves_all_schoolfield <- fit_curves_schoolfield(noneq_correct_t)
fit_curves_all_cunningham  <- fit_curves_cunningham(noneq_correct_t)

# Quick check that fits worked
count(fit_curves_all_pawar, failure_status)
count(fit_curves_all_schoolfield, failure_status)
count(fit_curves_all_cunningham, failure_status)

### Find flagged curves -----
### Empirical Topt (peak of loess smooth) ----
empirical_topt <- noneq_correct_t |> 
  group_by(id_rep) |> 
  summarise(topt_emp = {
    sm   <- loess(a ~ tleaf, span = 0.3)
    grid <- seq(min(tleaf), max(tleaf), by = 0.1)
    grid[which.max(predict(sm, newdata = data.frame(tleaf = grid)))]
  }); empirical_topt

#### Pawar ----
flag_table_pawar <- fit_curves_all_pawar |>
  filter(failure_status == "Success") |>
  left_join(empirical_topt, by = "id_rep") |> 
  mutate(
    e_cv              = e_SE / e,
    eh_cv             = eh_SE / eh,
    topt_diff         = topt - topt_emp,
    flag_r_sq         = r_sq < 0.85,
    flag_topt         = topt_SE > 2,
    flag_e            = !(e_SE < 0.05 | e_cv < 0.3) | is.na(e_cv),
    flag_eh           = eh_cv > 0.5 | is.na(eh_cv),
    flag_n            = n_points < 8,
    flag_margin_below = margin_below < 3,  
    flag_margin_above = margin_above < 3,
    flag_topt_emp     = abs(topt_diff) > 2,
    flag_bound        = e >= 4.99 | e <= 0.011 | eh >= 9.99 | eh <= 0.51 |
      topt <= 5.01 | topt >= 54.99,
    n_flags           = flag_r_sq + flag_topt + flag_e + flag_eh + flag_n +
      flag_margin_below + flag_margin_above + flag_topt_emp) |>
  dplyr::select(id_rep, topt, topt_emp, topt_diff, topt_SE, r_sq, e, e_cv, eh, eh_cv,
                margin_below, margin_above, tleaf_min_obs, tleaf_max_obs,
                n_points, n_flags, starts_with("flag_")) |>
  arrange(desc(n_flags))

flag_table_pawar_f <- flag_table_pawar |> 
  filter(n_flags >= 2 | (flag_bound == TRUE & flag_topt_emp == TRUE)) |> 
  pull(id_rep); flag_table_pawar_f

#### Schoolfield ----
flag_table_schoolfield <- fit_curves_all_schoolfield |>
  filter(failure_status == "Success") |>
  mutate(
    eh_cv       = eh_SE / eh,
    flag_r_sq   = r_sq < 0.85,
    flag_th     = th_SE > 2,           # absolute SE > 2K is poor constraint
    flag_eh     = eh_cv > 0.5,
    flag_n      = n_points < 8,
    n_flags     = flag_r_sq + flag_th + flag_eh + flag_n
  ) |>
  dplyr::select(id_rep, r_sq, th, th_SE, eh, eh_cv, n_points, n_flags) |>
  arrange(desc(n_flags))

flag_table_schoolfield_f <- flag_table_schoolfield |> 
  filter(n_flags >= 2) |> 
  pull(id_rep); flag_table_schoolfield_f 

th_check <- fit_curves_all_schoolfield |>
  filter(failure_status == "Success") |>
  dplyr::select(id_rep, th, topt, tleaf_min_obs, tleaf_max_obs) |>
  mutate(th_minus_topt = th - topt) |>
  arrange(th_minus_topt); th_check

#### Cunningham ----
flag_table_cunningham <- fit_curves_all_cunningham |>
  filter(failure_status == "Success") |>
  left_join(fit_curves_all_pawar |> 
              dplyr::select(id_rep, topt, margin_above, tmax_80),
            by = "id_rep") |>
  mutate(
    tsm_cr              = tmax_cr - topt,
    flag_r_sq           = r_sq_cr < 0.85,
    flag_tmax_SE        = tmax_cr_SE > 2,
    flag_n              = n_points < 8,
    flag_extrap_cr      = extrap_cr > 10,
    flag_margin_above   = margin_above < 3,
    flag_below_obs      = tmax_cr < tleaf_max_obs_cr,
    flag_model_disagree = tmax_cr < tmax_80,   # informational only
    n_flags             = flag_r_sq + flag_tmax_SE + flag_n + flag_extrap_cr + flag_margin_above) |>
  dplyr::select(id_rep, tmax_cr, tmax_cr_SE, tsm_cr, extrap_cr, r_sq_cr,
                n_points, margin_above, n_flags, starts_with("flag_")) |>
  arrange(desc(n_flags))

flag_table_cunningham_f <- flag_table_cunningham |>
  filter(n_flags >= 2 | flag_below_obs == TRUE); flag_table_cunningham_f

#### Mix flags ----
flag_ids <- union(flag_table_pawar_f, flag_table_schoolfield_f); flag_ids 

### Combine pawar and schoolfield -----
combined_params <- fit_curves_all_pawar |>
  filter(failure_status == "Success") |> 
  dplyr::select(id_rep, n_points, 
                aopt, aopt_SE, topt, topt_SE,  
                e, e_SE, eh, eh_SE, 
                tleaf_min_obs, tleaf_max_obs,
                breadth_50, breadth_80,
                tmax_80, tsm_80,
                margin_above, margin_below,
                AIC_pawar = AIC, r_sq_pawar = r_sq, failure_status) |> 
  left_join(fit_curves_all_schoolfield |>
              dplyr::select(id_rep,
                            e_school = e,
                            eh_school = eh,
                            AIC_school = AIC, r_sq_school = r_sq), by = join_by(id_rep)) |> 
  mutate(
    delta_AIC = AIC_pawar - AIC_school,
    better_fit = if_else(AIC_pawar < AIC_school, "pawar", "schoolfield"),
    fit_preference = case_when(
      abs(delta_AIC) < 2  ~ "equivalent",
      better_fit == "pawar" ~ "pawar preferred",
      TRUE ~ "schoolfield preferred"))

n_distinct_combined <- combined_params |> 
  separate_wider_delim(id_rep, delim = "_", 
                       names = c("ind", "species", "replicate"),
                       cols_remove = FALSE) |> 
  group_by(species) |> 
  summarise(across(topt:tsm_80, \(x) sum(!is.na(x))))

### Final fit curves -------
fit_curves_final <- combined_params |> 
  filter(!id_rep %in% id_remove) |> 
  separate_wider_delim(id_rep, delim = "_", 
                       names = c("ind", "species", "replicate"),
                       cols_remove = FALSE) |> 
  mutate(ind = as.numeric(ind)) |> 
  dplyr::select(-e_school, -eh_school, -AIC_school, -r_sq_school, -AIC_pawar, -delta_AIC) |> 
  left_join(fit_curves_all_cunningham |> 
              filter(!id_rep %in% id_remove) |> 
              dplyr::select(id_rep, tmax_cr, tmax_cr_SE, tmax_cr_extrap = extrap_cr),
            by = join_by(id_rep)) |> 
  relocate(c(tmax_cr, tmax_cr_SE, tmax_cr_extrap), .after = tmax_80) |> 
  mutate(
    # Cunningham Tmax set to NA for flagged curves
    across(c(tmax_cr, tmax_cr_SE, tmax_cr_extrap),
           \(x) if_else(id_rep %in% flag_table_cunningham_f$id_rep, NA_real_, x))) |> 
  mutate(
    e_reliable  = e > 0.011 & e <= 2 & margin_below > 3,
    eh_reliable = eh > 0.51 & eh <= 9.8 & eh > e & margin_above > 5,
    e           = if_else(e_reliable,  e,  NA_real_),
    eh          = if_else(eh_reliable, eh, NA_real_),
    across(c(tmax_80, tsm_80),
           \(x) if_else(e_reliable & eh_reliable, x, NA_real_)),
    # Disturbance curves: the decline above Topt is not a heat response
    across(c(eh, tmax_80, tsm_80, tmax_cr, tmax_cr_SE, tmax_cr_extrap),
           \(x) if_else(str_c(ind, species, sep = "_") %in% disturbance_keys, NA_real_, x)),
    tsm_cr = tmax_cr - topt) |> 
  relocate(tsm_cr, .after = tsm_80)

### Sensitivity of Cunningham Tmax to extrapolation ----
# How far Tmax lies beyond the highest measured Tleaf, and agreement with Pawar Tmax80.
fit_curves_final |> 
  filter(!is.na(tmax_cr)) |> 
  summarise(n               = n(),
            extrap_median   = median(tmax_cr_extrap),
            extrap_min      = min(tmax_cr_extrap),
            extrap_max      = max(tmax_cr_extrap),
            n_extrap_over_10 = sum(tmax_cr_extrap > 10),
            n_both_tmax     = sum(!is.na(tmax_80)),
            n_at_max        = sum(tmax_cr_extrap < 0.1),
            cor_with_tmax80 = cor(tmax_cr, tmax_80, use = "complete.obs")) |> 
  print(width = Inf)

### Sensitivity of e/eh reliability to margin thresholds ----
base_traits <- combined_params |> filter(!id_rep %in% id_remove)

margin_sensitivity <- tidyr::expand_grid(mb = c(2, 3, 4), ma = c(4, 5, 6)) |> 
  rowwise() |> 
  mutate(
    e_ok   = sum(base_traits$e > 0.011 & base_traits$e <= 2 &
                   base_traits$margin_below > mb, na.rm = TRUE),
    eh_ok  = sum(base_traits$eh > 0.51 & base_traits$eh <= 9.8 &
                   base_traits$eh > base_traits$e &
                   base_traits$margin_above > ma, na.rm = TRUE),
    both_ok = sum(base_traits$e > 0.011 & base_traits$e <= 2 &
                    base_traits$margin_below > mb &
                    base_traits$eh > 0.51 & base_traits$eh <= 9.8 &
                    base_traits$eh > base_traits$e &
                    base_traits$margin_above > ma, na.rm = TRUE)) |> 
  ungroup(); margin_sensitivity

## TRC FULL TABLE ##########
trc_table <- fit_curves_final |> 
  dplyr::select(-replicate) |> 
  mutate(
    id = str_c(ind, species, sep = "_"),
    species_short = species_lookup[species], .after = species)

stopifnot("More than one curve per individual" = 
            nrow(trc_table |> count(id) |> filter(n > 1)) == 0)

id_rep_final <- trc_table |> 
  pull(id_rep)

count(trc_table, species)

# Check: disturbance curves keep only topt, aopt and e
trc_table |> 
  filter(id %in% disturbance_keys) |> 
  dplyr::select(id_rep, topt, aopt, e, eh, tmax_80, tsm_80, tmax_cr, tsm_cr)

### Curve status: every measured curve with its final decision -----
curve_status <- tibble(id_rep = unique(licor_combine_f_rep$id_rep)) |> 
  left_join(id_remove_tbl, by = "id_rep") |> 
  left_join(fit_curves_all_pawar |> 
              dplyr::select(id_rep, failure_status, topt, r_sq, margin_below, margin_above),
            by = "id_rep") |> 
  left_join(flag_table_pawar |> dplyr::select(id_rep, topt_diff, n_flags), by = "id_rep") |> 
  mutate(reason = coalesce(reason, "kept")) |> 
  arrange(reason, id_rep)

count(curve_status, reason)   # numbers for the methods

# Safeguard: curves labelled "kept" are exactly the curves in the final table
stopifnot("Kept curves don't match trc_table" =
            setequal(curve_status$id_rep[curve_status$reason == "kept"], id_rep_final))

### Extract fitted values for pawar models ----
fitted_pawar <- fit_curves_all_pawar |> 
  filter(failure_status == "Success", id_rep %in% id_rep_final) |> 
  extract_fitted_values() |> 
  separate_wider_delim(id_rep, delim = "_", 
                       names = c("ind", "species", "replicate"),
                       cols_remove = FALSE) |> 
  mutate(ind = as.numeric(ind),
         id = str_c(ind, species, sep = "_"), .after = replicate) |> 
  mutate(species_short = species_lookup[species])

### Tleaf summary for paper -----
tleaf_summary <- noneq_correct_t |> 
  filter(id_rep %in% id_rep_final) |> 
  group_by(id_rep) |> 
  summarise(tleaf_min = min(tleaf), tleaf_max = max(tleaf), .groups = "drop")

# Overall Tleaf range (first part of the sentence)
range(c(tleaf_summary$tleaf_min, tleaf_summary$tleaf_max))

# Range of the highest Tleaf per curve (second part)
range(tleaf_summary$tleaf_max)

## STOMATAL RESPONSE ##########
### Base table: full temperature range, cut only for measurement disturbances ----
gsw_base <- noneq_correct_t |> 
  filter(!is.na(a), !is.na(tleaf), !is.na(pci), !is.na(pca)) |> 
  filter(id_rep %in% id_rep_final) |> 
  left_join(trc_table |> 
              dplyr::select(id_rep, topt, tleaf_min_obs, tleaf_max_obs),
            by = join_by(id_rep)) |> 
  dplyr::select(id, id_rep, ind, species, elapsed, a, topt, gsw, ci, ca, tleaf, 
                tleaf_min_obs, tleaf_max_obs, vpd_leaf, pci, pca, pa, d_pcham) |> 
  mutate(
    species_short = species_lookup[species],
    ci_ca         = ci / ca,
    above_topt    = tleaf > topt,
    tleaf_c       = scale(tleaf, center = TRUE, scale = FALSE)[,1]) |> 
  relocate(ci_ca, .after = ca) |> 
  left_join(gsw_cutoff_manual |> 
              filter(category == "late_disturbance") |> 
              dplyr::select(ind, species, cutoff_tleaf),
            by = join_by(ind, species)) |> 
  filter(tleaf <= coalesce(cutoff_tleaf, Inf)) |> 
  dplyr::select(-cutoff_tleaf)

# Check: disturbance curves are cut
gsw_base |> 
  filter(str_c(ind, species, sep = "_") %in% disturbance_keys) |> 
  group_by(id_rep) |> 
  summarise(max_tleaf_kept = max(tleaf))

### Response above Topt ----
stomatal_response_table <- gsw_base |> 
  group_by(id_rep, ind, species) |> 
  group_modify(\(x, y) classify_stomatal_response(x)) |> 
  ungroup()

count(stomatal_response_table, response)

stomatal_response_table |> 
  filter(is.na(response) | response %in% c("unclassified", "gsw rising, Ci/Ca flat",
                                           "strong decoupling", "weak A decline")) |> 
  dplyr::select(id_rep, n_above, a_slope, gsw_slope, ci_ca_slope, response) |> 
  arrange(response)

### Late decoupling onset ----
gsw_onset_table <- gsw_base |> 
  group_by(id_rep, ind, species) |> 
  group_modify(\(x, y) detect_gsw_onset(x)) |> 
  ungroup() |> 
  mutate(
    decoupled_core = (gsw_slope_after > gsw_slope_before &
                        a_slope_after < -1 & ci_slope_after > 1) == TRUE,
    decoupling_class = case_when(
      decoupled_core == TRUE & gsw_slope_after > 3 ~ "strong (>3%/°C)",
      decoupled_core == TRUE & gsw_slope_after > 2 ~ "moderate (2-3%/°C)",
      decoupled_core == TRUE & gsw_slope_after > 1 ~ "weak (1-2%/°C)",
      TRUE                                         ~ "none"),
    # Main definition: gsw rises > 2 %/°C after onset
    decoupled = decoupling_class %in% c("strong (>3%/°C)", "moderate (2-3%/°C)"),
    onset_minus_topt = onset_tleaf - gsw_base$topt[match(id_rep, gsw_base$id_rep)])

count(gsw_onset_table, decoupling_class)

#### Sensitivity to the gsw threshold ----
map_dfr(c(1, 2, 3), \(tol) 
        gsw_onset_table |> 
          summarise(tol = tol,
                    n_decoupled = sum(decoupled_core == TRUE & gsw_slope_after > tol, na.rm = TRUE)))

#### Compare with manual categories ----
gsw_onset_table |> 
  filter(decoupling_class != "none") |> 
  left_join(stomatal_response_table |> dplyr::select(id_rep, response), by = "id_rep") |> 
  left_join(gsw_cutoff_manual |> dplyr::select(ind, species, category, cutoff_tleaf),
            by = join_by(ind, species)) |> 
  dplyr::select(id_rep, decoupling_class, onset_tleaf, cutoff_tleaf, gsw_slope_after,
                a_slope_after, ci_slope_after, response, category) |> 
  arrange(onset_tleaf) |> 
  print(n = 30)

### Clean onset table for export and report ----
#### Table to export (onset only for decoupled curves)
gsw_onset_table_export <- gsw_onset_table |> 
  mutate(onset_tleaf      = if_else(decoupled == TRUE, onset_tleaf, NA_real_),
         onset_minus_topt = if_else(decoupled == TRUE, onset_minus_topt, NA_real_))

#### Table to report (Table S2)
# Row: decoupled under the main criterion (strong + moderate)
decoupled_main <- gsw_onset_table |> 
  filter(decoupled == TRUE) |> 
  summarise(n = n(),
            onset_mean = mean(onset_tleaf), onset_sd = sd(onset_tleaf),
            diff_mean = mean(onset_minus_topt), diff_sd = sd(onset_minus_topt)) |> 
  mutate(decoupling_class = "main")

# Row: none
not_decoupled <- gsw_onset_table |> 
  filter(decoupling_class == "none") |> 
  summarise(n = n()) |> 
  mutate(decoupling_class = "none")

gsw_onset_table_report <- gsw_onset_table |> 
  filter(decoupling_class != "none") |> 
  group_by(decoupling_class) |> 
  summarise(n = n(),
            onset_mean = mean(onset_tleaf), onset_sd = sd(onset_tleaf),
            diff_mean = mean(onset_minus_topt), diff_sd = sd(onset_minus_topt)) |> 
  bind_rows(not_decoupled, decoupled_main) |> 
  mutate(decoupling_class = fct_relevel(decoupling_class,
                                        "strong (>3%/°C)", "moderate (2-3%/°C)", "weak (1-2%/°C)",
                                        "none", "main")) |> 
  arrange(decoupling_class) |> 
  flextable() |> 
  colformat_double(digits = 2)

### Table S1: stomatal response pattern ----
flat_tol <- 1
arrow_lookup <- c(up = "\u2191", down = "\u2193", flat = "\u2248")

stomatal_pattern <- stomatal_response_table |>
  filter(!is.na(a_slope)) |>                      # drops the unclassified curve
  mutate(
    a_dir   = if_else(a_slope < -flat_tol, "down", "flat"),
    gsw_dir = case_when(gsw_slope >  flat_tol ~ "up",
                        gsw_slope < -flat_tol ~ "down",
                        TRUE                  ~ "flat"),
    ci_dir  = case_when(ci_ca_slope >  flat_tol ~ "up",
                        ci_ca_slope < -flat_tol ~ "down",
                        TRUE                    ~ "flat"),
    pattern_group = case_when(
      a_dir == "flat"                         ~ "1. A declines < 1% per °C",
      ci_dir == "up"                          ~ "2. A declines, Ci/Ca rises",
      ci_dir == "flat" & gsw_dir == "down"    ~ "3. A declines, Ci/Ca flat",
      ci_dir == "down" & gsw_dir == "down"    ~ "4. A declines, Ci/Ca falls",
      TRUE                                    ~ "5. Other combinations"))
table_s1 <- stomatal_pattern |>
  mutate(
    # Group 1 is defined by A alone: no Ci/Ca or gsw direction
    ci_dir  = if_else(str_starts(pattern_group, "1."), NA_character_, ci_dir),
    gsw_dir = if_else(str_starts(pattern_group, "1."), NA_character_, gsw_dir)) |>
  count(pattern_group, ci_dir, gsw_dir) |>
  arrange(pattern_group, match(gsw_dir, c("up", "flat", "down"))) |>
  mutate(
    A         = if_else(str_starts(pattern_group, "1."), "\u2248", "\u2193"),
    Ci/Ca   = coalesce(unname(arrow_lookup[ci_dir]), "\u2013"),
    gsw       = coalesce(unname(arrow_lookup[gsw_dir]), "\u2013")) |>
  dplyr::select(Group = pattern_group, A, gsw, Ci/Ca, n_curves = n) |>
  bind_rows(tibble(Group = "Total classified", `n curves` = nrow(stomatal_pattern)))

table_s1_ft <- table_s1 |>
  flextable() |>
  merge_v(j = "Group") |>
  valign(j = "Group", valign = "top") |>
  autofit()


#### Visual check: red = onset, dashed = Topt ----
dec_ids <- gsw_onset_table |> filter(decoupling_class != "none")

gsw_base |> 
  filter(id_rep %in% dec_ids$id_rep) |> 
  group_by(id_rep) |> 
  mutate(across(c(a, gsw, ci_ca), \(x) x / mean(x, na.rm = TRUE))) |> 
  ungroup() |> 
  left_join(dec_ids |> dplyr::select(id_rep, decoupling_class), by = "id_rep") |> 
  mutate(label = str_c(id_rep, "\n", decoupling_class)) |> 
  pivot_longer(c(a, gsw, ci_ca), names_to = "var", values_to = "rel") |> 
  ggplot(aes(x = tleaf, y = rel, color = var)) +
  geom_point(size = 0.4, alpha = 0.4) +
  geom_vline(aes(xintercept = topt), linetype = "dashed") +
  geom_vline(data = dec_ids |> mutate(label = str_c(id_rep, "\n", decoupling_class)),
             aes(xintercept = onset_tleaf), color = "red") +
  facet_wrap(~ label, scales = "free", ncol = 4) +
  scale_color_manual(values = c(a = "darkgreen", gsw = "purple", ci_ca = "orange")) +
  theme_bw(base_size = 8)

### VPD along the curve ----
#### Fixed temperature bins ----
vpd_by_bin <- gsw_base |> 
  mutate(tleaf_bin = cut(tleaf, breaks = seq(15, 50, by = 5), right = FALSE)) |> 
  group_by(id_rep, species_short, tleaf_bin) |> 
  summarise(vpd = mean(vpd_leaf, na.rm = TRUE), .groups = "drop")

# Summary for reporting: by species and overall
vpd_summary_table <- bind_rows(
  vpd_by_bin |> 
    group_by(species_short, tleaf_bin) |> 
    summarise(n_curves = n(), vpd_mean = mean(vpd), vpd_sd = sd(vpd),
              vpd_min = min(vpd), vpd_max = max(vpd), .groups = "drop"),
  vpd_by_bin |> 
    group_by(tleaf_bin) |> 
    summarise(species_short = "All", n_curves = n(), vpd_mean = mean(vpd),
              vpd_sd = sd(vpd), vpd_min = min(vpd), vpd_max = max(vpd))
) |> 
  mutate(across(where(is.numeric) & !n_curves, \(x) round(x, 2)))

vpd_summary_table |> print(n = 100)

# Correlation between tleaf and VPD (if > 0.9, their effects can't be separated)
cor(gsw_base$tleaf, gsw_base$vpd_leaf, use = "complete.obs")

#### Phases defined by stomatal conductance ----
vpd_by_phase <- gsw_base |> 
  left_join(gsw_onset_table |> dplyr::select(id_rep, decoupled, onset_tleaf), by = "id_rep") |> 
  mutate(phase = case_when(
    tleaf <= topt                           ~ "1_below_topt",
    decoupled == TRUE & tleaf > onset_tleaf ~ "3_after_onset",
    TRUE                                    ~ "2_above_topt")) |> 
  group_by(id_rep, species_short, decoupled, phase) |> 
  summarise(vpd_min = min(vpd_leaf, na.rm = TRUE),
            vpd_mean = mean(vpd_leaf, na.rm = TRUE),
            vpd_max  = max(vpd_leaf, na.rm = TRUE), .groups = "drop")

# VPD at the moment of decoupling onset
vpd_at_onset <- gsw_base |> 
  inner_join(gsw_onset_table |> filter(decoupled == TRUE) |> 
               dplyr::select(id_rep, onset_tleaf),
             by = "id_rep") |> 
  group_by(id_rep, species_short) |> 
  slice_min(abs(tleaf - onset_tleaf), n = 1, with_ties = FALSE) |> 
  ungroup() |> 
  dplyr::select(id_rep, species_short, onset_tleaf, vpd_at_onset = vpd_leaf)

### gsw analysis table ----
onset_cut <- gsw_onset_table |> 
  transmute(id_rep, onset_cut = if_else(decoupled == TRUE, onset_tleaf, Inf))

gsw_analysis_table <- gsw_base |> 
  left_join(gsw_cutoff_manual |> dplyr::select(ind, species, category, cutoff_tleaf, exclude_entirely),
            by = join_by(ind, species)) |> 
  left_join(onset_cut, by = "id_rep") |> 
  mutate(
    exclude_entirely = coalesce(exclude_entirely, FALSE),
    onset_cut        = coalesce(onset_cut, Inf),
    cutoff_manual    = coalesce(cutoff_tleaf, Inf),
    # MAIN: decoupled curves cut at onset; disturbance curves already cut in gsw_base
    gsw_reliable         = exclude_entirely == FALSE & tleaf <= onset_cut,
    # Sensitivity 1: onset + manual cutoffs
    gsw_reliable_manual  = exclude_entirely == FALSE & tleaf <= pmin(onset_cut, cutoff_manual),
    # Sensitivity 2: same cutoff for all curves
    gsw_reliable_uniform = exclude_entirely == FALSE & tleaf <= 37.5) |> 
  dplyr::select(-cutoff_tleaf)

# Checks for the methods
gsw_analysis_table |> filter(exclude_entirely == TRUE) |> distinct(id_rep)      # should be none
gsw_analysis_table |> filter(gsw_reliable == TRUE) |> summarise(n_curves = n_distinct(id_rep))

## VCMAX ##########
### Margin sensitivity check ----
sensitivity_results <- margin_sensitivity_check(gsw_analysis_table)

# Vcmax at each threshold, per curve
sensitivity_wide <- sensitivity_results |> 
  dplyr::select(ind, species, margin_threshold, vcmax) |> 
  pivot_wider(names_from = margin_threshold, values_from = vcmax, names_prefix = "margin_")
print(sensitivity_wide, n = 70)

# How many points survive at each threshold, per curve
n_points_wide <- sensitivity_results |> 
  dplyr::select(ind, species, margin_threshold, n_points_vcmax) |> 
  pivot_wider(names_from = margin_threshold, values_from = n_points_vcmax, names_prefix = "n_margin_")
print(n_points_wide, n = 70)

n_points_wide |> pull(n_margin_20) |> summary()

n_points_wide |> 
  filter(n_margin_20 < 5 | is.na(n_margin_20)) |> 
  dplyr::select(ind, species, n_margin_20)

### Fit Vcmax ----
fit_vcmax_full <- fit_vcmax_topt(gsw_analysis_table, margin_checked_vcmax = 20, min_n_vcmax = 5)

## TRC-VCMAX COMPLETE TABLE ##########
trc_vcmax_table <- trc_table |> 
  left_join(fit_vcmax_full |> 
              dplyr::select(ind, species, vcmax, vcmax_se), by = join_by(ind, species)) |> 
  relocate(c(vcmax, vcmax_se), .after = tsm_cr)

n_distinct_final <- trc_vcmax_table |> 
  group_by(species) |> 
  summarise(across(topt:vcmax_se, \(x) sum(!is.na(x))))

trc_vcmax_table |>
  group_by(species) |>
  summarise(
    across(
      aopt:vcmax_se, 
      list(
        mean = \(x) mean(x, na.rm = TRUE),
        sd   = \(x) sd(x, na.rm = TRUE))), groups = "drop")


# EXPORT #######################################################################
## Curve-level traits and predictions ----
write_csv(noneq_correct_t,         "data/processed/nonequilibrium_correct_trc.csv")
write_csv(fit_curves_final,        "data/processed/fitted_traits_trc.csv")
write_csv(fitted_pawar,            "data/processed/predicted_pawar_trc.csv")
write_csv(trc_vcmax_table,         "data/processed/trc_vcmax_table.csv")
write_csv(n_distinct_final,        "data/processed/n_distinct_final_trc_vcmax.csv")

## Stomatal response and decoupling ----
write_csv(gsw_analysis_table,      "data/processed/gsw_analysis_table.csv")
write_csv(stomatal_response_table, "data/processed/stomatal_response_trc.csv")
write_csv(gsw_onset_table_export,  "data/processed/gsw_onset_trc.csv")
write_csv(stomatal_pattern, "data/processed/stomatal_pattern_trc.csv")

## VPD ----
write_csv(vpd_summary_table,       "data/processed/vpd_summary_trc.csv")
write_csv(vpd_by_phase,            "data/processed/vpd_by_phase_trc.csv")
write_csv(vpd_at_onset,            "data/processed/vpd_at_onset_trc.csv")

## Doc tables ----
write_csv(curve_status, "results/tables/curve_status_trc.csv")
save_as_docx(gsw_onset_table_report, path = "results/tables/gsw_onset_table_report.docx")
save_as_docx(table_s1_ft, path = "results/tables/table_s1_stomatal_pattern.docx")