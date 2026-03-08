###############################################################################
# Batch “Robust” Trend Analysis + Diagnostics for Multiple ENM Directories
#
# For each ENM folder in `root_dirs`, the script:
#  1) Finds all 8‐day binary TIFFs under `<ENM_dir>/thresholds/<thr>/_tmp/...`
#  2) Calculates total suitable‐area (km²) per TIFF
#  3) Runs per‐(threshold×year) LM diagnostics (scatter+LM, residual vs fitted, QQ, ACF)
#     • If |ACF₁| > 0.3, fits GLS(AR1) and records its p‐value
#     • Runs Mann–Kendall on the area‐time series
#     • Saves all diagnostic plots at 300 dpi, a CSV of per‐year test results (with BH corrections),
#       a CSV of per‐threshold overall test results (with BH corrections), 
#       plus two extra CSVs: one full time‐series of area_km² and one annual summary of area_km².
###############################################################################

library(terra)       # raster I/O + cellSize()
library(dplyr)       # data manipulation
library(stringr)     # string parsing
library(lubridate)   # date parsing
library(ggplot2)     # plotting
library(Kendall)     # Mann–Kendall test
library(nlme)        # gls() for AR(1)
library(scales)      # for comma() label

terraOptions(memfrac = 0.25)   # cap Terra’s block cache at ~25% of RAM


# ─── STEP 0: List all ENM root folders here ────────────────────────────────────
# Each folder in `root_dirs` must contain a “thresholds/” subdirectory with:
#    thresholds/<thr>/_tmp/<year>/YYYYMMDD-YYYYMMDD.tif
# e.g., root_dirs = c("C:/ENM_Project/SpeciesA", "C:/ENM_Project/SpeciesB", …)
root_dirs <- c(
  #"C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/glmulti/glmulti/Amblyomma.americanum",
  #"C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/glmulti_NF/glmulti_NF/Amblyomma.americanum",
  #"C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/Amblyomma.americanum",
  "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/Amblyomma.americanum_NF/Amblyomma.americanum_NF/Amblyomma.americanum"
  # … add as many as you need
)


# ─── MAIN LOOP: Process each ENM directory in turn ────────────────────────────
for (input_dir in root_dirs) {
  message("========= Processing ENM folder: ", input_dir, " =========\n")
  
  # ─── 1) Gather all 8-day binary TIFF paths under thresholds/ ────────────────
  all_tifs <- list.files(
    path       = input_dir,
    pattern    = "^\\d{8}-\\d{8}\\.tif$",
    full.names = TRUE,
    recursive  = TRUE
  )
  all_tifs <- all_tifs[
    str_detect(all_tifs, "thresholds[\\\\/][^\\\\/]+[\\\\/]+_tmp")
  ]
  if (length(all_tifs) == 0) {
    warning("  No 8-day TIFFs found under 'thresholds/' in: ", input_dir, "\n")
    next
  }
  
  # ─── 2) Build “results” table: (threshold, date, year, area_km2) ─────────────
  results <- tibble(
    threshold = character(),
    date      = as.Date(character()),
    year      = integer(),
    area_km2  = numeric()
  )
  
  pb <- txtProgressBar(min = 0, max = length(all_tifs), style = 3)
  for (i in seq_along(all_tifs)) {
    tif_path <- all_tifs[i]
    
    # (a) extract threshold name (folder immediately after "thresholds/")
    parts     <- str_split(tif_path, "[\\\\/]+")[[1]]
    thr_index <- which(parts == "thresholds") + 1
    thr_name  <- parts[thr_index]
    
    # (b) parse date from first 8 chars of filename
    fn   <- basename(tif_path)                      
    date <- as.Date(substr(fn, 1, 8), "%Y%m%d")
    yr   <- year(date)
    
    # (c) read the one-layer binary raster (0/1, NA outside US mask)
    r <- rast(tif_path)
    
    # (d) compute per-cell area in km² and mask to suitable cells
    area_per_cell <- cellSize(r, unit = "km")      # same extent/resolution
    r_mask        <- r == 1                        # 1 where suitable, 0 or NA otherwise
    area_masked   <- area_per_cell * r_mask        # km² only where r == 1
    
    # (e) sum to get total suitable area for this 8-day interval
    total_area <- global(area_masked, "sum", na.rm = TRUE)[1,1]
    
    # (f) append to results
    results <- bind_rows(results, tibble(
      threshold = thr_name,
      date      = date,
      year      = yr,
      area_km2  = total_area
    ))
    
    # (g) clean up
    rm(r, area_per_cell, r_mask, area_masked)
    terra::tmpFiles(remove = TRUE, current = TRUE, orphan = TRUE)
    gc()
    setTxtProgressBar(pb, i)
  }
  close(pb)
  
  # ─── 3) Prepare a diagnostics folder inside this ENM directory ──────────────
  diag_root <- file.path(input_dir, "trend_diagnostics_area")
  dir.create(diag_root, showWarnings = FALSE, recursive = TRUE)
  
  # ─── 4) Save area time-series & annual summary CSVs ─────────────────────────
  #  4a) Full 8-day time series
  write.csv(
    results,
    file      = file.path(diag_root, "area_timeseries.csv"),
    row.names = FALSE
  )
  
  #  4b) Annual summary: mean/min/max area per (threshold, year)
  annual_summary <- results %>%
    group_by(threshold, year) %>%
    summarise(
      mean_area_km2 = mean(area_km2, na.rm = TRUE),
      min_area_km2  = min(area_km2, na.rm = TRUE),
      max_area_km2  = max(area_km2, na.rm = TRUE),
      .groups       = "drop"
    )
  write.csv(
    annual_summary,
    file      = file.path(diag_root, "annual_area_summary.csv"),
    row.names = FALSE
  )
  
  # ─── 5) Per-year diagnostics + significance tests (LM, ACF, Residuals, GLS, MK) ─────
  yearly_tests <- tibble(
    threshold   = character(),
    year        = integer(),
    lm_slope    = numeric(),
    lm_pvalue   = numeric(),
    MK_tau      = numeric(),
    MK_pvalue   = numeric(),
    acf1        = numeric(),   # lag‐1 autocorr of LM residuals
    gls_slope   = numeric(),   # NA if not fit
    gls_pvalue  = numeric()    # NA if not fit
  )
  
  for (thr in unique(results$threshold)) {
    thr_dir <- file.path(diag_root, thr)
    dir.create(thr_dir, showWarnings = FALSE, recursive = TRUE)
    
    for (yr in sort(unique(results$year))) {
      df_sub <- results %>%
        filter(threshold == thr, year == yr) %>%
        arrange(date)
      
      if (nrow(df_sub) < 5) {
        next
      }
      
      df_sub <- df_sub %>%
        mutate(xnum = as.numeric(date))
      
      # 5a) Fit simple LM: area_km2 ~ xnum
      fit_lm <- lm(area_km2 ~ xnum, data = df_sub)
      slope_lm <- coef(fit_lm)["xnum"]
      p_lm     <- summary(fit_lm)$coefficients["xnum", "Pr(>|t|)"]
      
      # 5b) Generate and save diagnostic plots (300 dpi, white background, no grid)
      
      year_dir <- file.path(thr_dir, as.character(yr))
      dir.create(year_dir, showWarnings = FALSE, recursive = TRUE)
      
      # Scatter + LM line
      p_scatter <- ggplot(df_sub, aes(x = date, y = area_km2)) +
        geom_point(color = "darkgreen", size = 1.5) +
        geom_smooth(method = "lm", color = "blue", se = FALSE) +
        scale_y_continuous(labels = comma) +
        labs(
          title = paste0("Thresh=", thr, "  Year=", yr, "\nArea (km²) vs Date + LM"),
          x     = "Date",
          y     = "Suitable Area (km²)"
        ) +
        scale_x_date(date_breaks = "1 month", date_labels = "%b") +
        theme(
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line        = element_line(color = "black"),
          axis.text.x      = element_text(angle = 45, hjust = 1),
          plot.title       = element_text(hjust = 0.5)
        )
      
      ggsave(
        filename = file.path(year_dir, paste0("scatter_lm_area_", thr, "_", yr, ".png")),
        plot     = p_scatter,
        width    = 7, height = 4, dpi = 300, units = "in"
      )
      
      # Residuals vs Fitted
      resid_lm  <- residuals(fit_lm)
      fitted_lm <- fitted(fit_lm)
      df_resid  <- tibble(fitted = fitted_lm, residual = resid_lm)
      p_resid_f <- ggplot(df_resid, aes(x = fitted, y = residual)) +
        geom_hline(yintercept = 0, color = "grey50") +
        geom_point(color = "darkorange", size = 1.5) +
        scale_y_continuous(labels = comma) +
        labs(
          title = paste0("Thresh=", thr, "  Year=", yr, "\nResiduals vs Fitted (Area LM)"),
          x     = "Fitted values",
          y     = "Residuals"
        ) +
        theme(
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line        = element_line(color = "black"),
          plot.title       = element_text(hjust = 0.5)
        )
      
      ggsave(
        filename = file.path(year_dir, paste0("residuals_vs_fitted_area_", thr, "_", yr, ".png")),
        plot     = p_resid_f,
        width    = 6, height = 4, dpi = 300, units = "in"
      )
      
      # QQ-plot of residuals
      p_qq <- ggplot(df_resid, aes(sample = residual)) +
        stat_qq(color = "purple", size = 1.2) +
        stat_qq_line(color = "black") +
        scale_y_continuous(labels = comma) +
        labs(
          title = paste0("Thresh=", thr, "  Year=", yr, "\nQQ-Plot of Residuals (Area LM)"),
          x     = "Theoretical Quantiles",
          y     = "Sample Quantiles"
        ) +
        theme(
          panel.background = element_rect(fill = "white", color = NA),
          plot.background  = element_rect(fill = "white", color = NA),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.line        = element_line(color = "black"),
          plot.title       = element_text(hjust = 0.5)
        )
      
      ggsave(
        filename = file.path(year_dir, paste0("qqplot_residuals_area_", thr, "_", yr, ".png")),
        plot     = p_qq,
        width    = 6, height = 4, dpi = 300, units = "in"
      )
      
      # ACF of residuals (png at 300 dpi)
      acf_res  <- acf(resid_lm, plot = FALSE)
      acf1     <- acf_res$acf[2]   # lag-1 autocorr
      
      acf_file <- file.path(year_dir, paste0("acf_residuals_area_", thr, "_", yr, ".png"))
      png(
        filename = acf_file,
        width    = 6,     # inches
        height   = 4,     # inches
        units    = "in",
        res      = 300
      )
      plot(
        acf(resid_lm, lag.max = 20),
        main = paste0("Thresh=", thr, "  Year=", yr, "\nACF of Residuals (Area LM)")
      )
      dev.off()
      
      # 5c) If |acf1| > 0.3, fit GLS(AR1)
      slope_gls <- NA_real_
      p_gls     <- NA_real_
      if (abs(acf1) > 0.3) {
        fit_gls <- tryCatch({
          gls(area_km2 ~ xnum, data = df_sub,
              correlation = corAR1(form = ~ xnum))
        }, error = function(e) NULL)
        
        if (!is.null(fit_gls)) {
          slope_gls <- coef(fit_gls)["xnum"]
          p_gls     <- summary(fit_gls)$tTable["xnum", "p-value"]
        }
      }
      
      # 5d) Mann–Kendall test on area_km2
      mk <- MannKendall(df_sub$area_km2)
      
      # 5e) Append to yearly_tests
      yearly_tests <- bind_rows(yearly_tests, tibble(
        threshold   = thr,
        year        = yr,
        lm_slope    = slope_lm,
        lm_pvalue   = p_lm,
        MK_tau      = mk$tau,
        MK_pvalue   = mk$sl,
        acf1        = acf1,
        gls_slope   = slope_gls,
        gls_pvalue  = p_gls
      ))
    }
  }
  
  # ─── 6) BH‐adjust the per‐year p‐values (within each threshold) ───────────────
  yearly_tests <- yearly_tests %>%
    group_by(threshold) %>%
    mutate(
      lm_p_adj  = p.adjust(lm_pvalue,  method = "BH"),
      MK_p_adj  = p.adjust(MK_pvalue,  method = "BH"),
      gls_p_adj = p.adjust(gls_pvalue, method = "BH")
    ) %>%
    ungroup()
  
  # Save the per‐year test results for this ENM
  write.csv(
    yearly_tests,
    file      = file.path(diag_root, "yearly_trend_tests_area.csv"),
    row.names = FALSE
  )
  
  # ─── 7) Overall (2014–2022) diagnostics + tests (Area) ────────────────────────
  overall_tests <- tibble(
    threshold   = character(),
    lm_slope    = numeric(),
    lm_pvalue   = numeric(),
    MK_tau      = numeric(),
    MK_pvalue   = numeric(),
    acf1        = numeric(),
    gls_slope   = numeric(),
    gls_pvalue  = numeric()
  )
  
  for (thr in unique(results$threshold)) {
    df_thr <- results %>%
      filter(threshold == thr) %>%
      arrange(date)
    
    if (nrow(df_thr) < 10) next
    
    df_thr <- df_thr %>%
      mutate(xnum = as.numeric(date))
    
    # 7a) Simple LM across all years
    fit_all_lm <- lm(area_km2 ~ xnum, data = df_thr)
    slope_all  <- coef(fit_all_lm)["xnum"]
    p_all_lm   <- summary(fit_all_lm)$coefficients["xnum", "Pr(>|t|)"]
    
    # 7b) Overall diagnostics (scatter+LM, residual vs fitted, QQ, ACF)
    thr_all_dir <- file.path(diag_root, paste0(thr, "_overall"))
    dir.create(thr_all_dir, showWarnings = FALSE, recursive = TRUE)
    
    # Scatter + LM
    p_all_scatter <- ggplot(df_thr, aes(x = date, y = area_km2)) +
      geom_point(color = "darkgreen", size = 1.5) +
      geom_smooth(method = "lm", color = "blue", se = FALSE) +
      scale_y_continuous(labels = comma) +
      labs(
        title = paste0("Thresh=", thr, "  Overall 2014–2022\nArea (km²) vs Date + LM"),
        x     = "Date",
        y     = "Suitable Area (km²)"
      ) +
      scale_x_date(date_breaks = "12 month", date_labels = "%Y") +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line        = element_line(color = "black"),
        plot.title       = element_text(hjust = 0.5)
      )
    
    ggsave(
      filename = file.path(thr_all_dir, paste0("overall_scatter_lm_area_", thr, ".png")),
      plot     = p_all_scatter,
      width    = 7, height = 4, dpi = 300, units = "in"
    )
    
    # Residuals vs Fitted
    resid_all  <- residuals(fit_all_lm)
    fitvals_all <- fitted(fit_all_lm)
    df_res_all <- tibble(fitted = fitvals_all, residual = resid_all)
    p_all_resid_f <- ggplot(df_res_all, aes(x = fitted, y = residual)) +
      geom_hline(yintercept = 0, color = "grey50") +
      geom_point(color = "darkorange", size = 1.5) +
      scale_y_continuous(labels = comma) +
      labs(
        title = paste0("Thresh=", thr, "  Overall 2014–2022\nResiduals vs Fitted (Area LM)"),
        x     = "Fitted values",
        y     = "Residuals"
      ) +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line        = element_line(color = "black"),
        plot.title       = element_text(hjust = 0.5)
      )
    
    ggsave(
      filename = file.path(thr_all_dir, paste0("overall_residuals_vs_fitted_area_", thr, ".png")),
      plot     = p_all_resid_f,
      width    = 6, height = 4, dpi = 300, units = "in"
    )
    
    # QQ‐Plot
    p_all_qq <- ggplot(df_res_all, aes(sample = residual)) +
      stat_qq(color = "purple", size = 1.2) +
      stat_qq_line(color = "black") +
      scale_y_continuous(labels = comma) +
      labs(
        title = paste0("Thresh=", thr, "  Overall 2014–2022\nQQ‐Plot of Residuals (Area LM)"),
        x     = "Theoretical Quantiles",
        y     = "Sample Quantiles"
      ) +
      theme(
        panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line        = element_line(color = "black"),
        plot.title       = element_text(hjust = 0.5)
      )
    
    ggsave(
      filename = file.path(thr_all_dir, paste0("overall_qqplot_area_", thr, ".png")),
      plot     = p_all_qq,
      width    = 6, height = 4, dpi = 300, units = "in"
    )
    
    # ACF of residuals (300 dpi)
    acf_all_res <- acf(resid_all, plot = FALSE)
    acf1_all    <- acf_all_res$acf[2]
    
    acf_file_all <- file.path(thr_all_dir, paste0("overall_acf_residuals_area_", thr, ".png"))
    png(
      filename = acf_file_all,
      width    = 6,
      height   = 4,
      units    = "in",
      res      = 300
    )
    plot(
      acf(resid_all, lag.max = 20),
      main = paste0("Thresh=", thr, "  Overall 2014–2022\nACF of Residuals (Area LM)")
    )
    dev.off()
    
    # 7c) If |acf1_all| > 0.3, fit GLS(AR1)
    slope_all_gls <- NA_real_
    p_all_gls     <- NA_real_
    if (abs(acf1_all) > 0.3) {
      fit_all_gls <- tryCatch({
        gls(area_km2 ~ xnum, data = df_thr,
            correlation = corAR1(form = ~ xnum))
      }, error = function(e) NULL)
      
      if (!is.null(fit_all_gls)) {
        slope_all_gls <- coef(fit_all_gls)["xnum"]
        p_all_gls     <- summary(fit_all_gls)$tTable["xnum", "p-value"]
      }
    }
    
    # 7d) Mann–Kendall on the entire area_km2 series
    mk_all <- MannKendall(df_thr$area_km2)
    
    # 7e) Append to overall_tests
    overall_tests <- bind_rows(overall_tests, tibble(
      threshold   = thr,
      lm_slope    = slope_all,
      lm_pvalue   = p_all_lm,
      MK_tau      = mk_all$tau,
      MK_pvalue   = mk_all$sl,
      acf1        = acf1_all,
      gls_slope   = slope_all_gls,
      gls_pvalue  = p_all_gls
    ))
  }
  
  # ─── 8) BH‐adjust the per‐threshold “overall” p‐values (4 thresholds) ────────
  overall_tests <- overall_tests %>%
    mutate(
      lm_p_adj  = p.adjust(lm_pvalue,  method = "BH"),
      MK_p_adj  = p.adjust(MK_pvalue,  method = "BH"),
      gls_p_adj = p.adjust(gls_pvalue, method = "BH")
    )
  
  # Save the per‐threshold overall test results
  write.csv(
    overall_tests,
    file      = file.path(diag_root, "overall_trend_tests_area.csv"),
    row.names = FALSE
  )
  
  message("  Completed ENM folder: ", input_dir, "\n\n")
}


###############################################################################
# End of batch script.
#
# For each ENM folder in `root_dirs`, you will find in:
#   <ENM_folder>/trend_diagnostics_area/
#     • area_timeseries.csv              (all 8-day area_km2 rows)
#     • annual_area_summary.csv          (mean/min/max per threshold×year)
#     • yearly_trend_tests_area.csv      (per threshold×year: LM/MK/GLS tests + BH p‐adj)
#     • overall_trend_tests_area.csv     (per threshold across 2014–2022: LM/MK/GLS tests + BH p‐adj)
#     • “<threshold>/<year>/” subfolders containing:
#         – scatter_lm_area_<thr>_<year>.png
#         – residuals_vs_fitted_area_<thr>_<year>.png
#         – qqplot_residuals_area_<thr>_<year>.png
#         – acf_residuals_area_<thr>_<year>.png
#     • “<threshold>_overall/” subfolders containing:
#         – overall_scatter_lm_area_<thr>.png
#         – overall_residuals_vs_fitted_area_<thr>.png
#         – overall_qqplot_area_<thr>.png
#         – overall_acf_residuals_area_<thr>.png
#
# All PNGs are saved at 300 dpi, white background, no gridlines, y‐axes in regular (comma) format.
# The CSVs include BH‐adjusted p‐values to control false discovery (per‐threshold for yearly tests,
# across‐threshold for overall tests).
###############################################################################
