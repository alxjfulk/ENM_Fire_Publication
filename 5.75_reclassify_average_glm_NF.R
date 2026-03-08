library(terra)
library(ggplot2)
library(sf)
library(tigris)
options(tigris_use_cache = TRUE)
terraOptions(memfrac = 0.25)

# ---------------------------------------------------------------------------
# USER paths – adjust if needed
input_dir   <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/glmulti_NF/glmulti_NF/Amblyomma.americanum"      # root with year folders
thresh_root <- file.path(input_dir, "thresholds")   # parent of flat05/, mtp0/, …
out_tag     <- "yearly_avg_suitability"                             # new sub-folder for outputs
years       <- 2014:2022
# ---------------------------------------------------------------------------

# contiguous-U.S. polygons for the map overlay (built once)
contig_states <- states(cb = TRUE)
contig_states <- contig_states[!contig_states$STUSPS %in%
                                 c("AK","HI","PR","GU","VI","AS","MP"), ]

thresh_dirs <- list.dirs(thresh_root, recursive = FALSE, full.names = TRUE)

for (td in thresh_dirs) {                 # flat05 / mtp0 / …
  thr_name <- basename(td)
  cat("=== summarising threshold", thr_name, "===\n")
  
  out_dir <- file.path(td, out_tag)
  dir.create(out_dir, showWarnings = FALSE)
  
  for (yr in years) {
    
    in_stack <- file.path(td, paste0(yr, ".tif"))
    if (!file.exists(in_stack)) next            # year not built → skip
    
    mean_file <- file.path(out_dir, paste0(yr, "_mean.tif"))
    bin_file  <- file.path(out_dir, paste0(yr, "_mean_bin.tif"))
    png_file  <- file.path(out_dir, paste0(yr, "_mean_bin.png"))
    
    ## 1 ─ mean of the stack -------------------------------------------------
    if (!file.exists(mean_file)) {
      cat("  >", yr, "mean …\n")
      app(rast(in_stack), fun = mean,
          filename  = mean_file,
          overwrite = TRUE,
          wopt      = list(datatype = "FLT4S", gdal = "COMPRESS=LZW"))
      terra::tmpFiles(remove = TRUE, current = TRUE, orphan = TRUE)
    }
    
    ## 2 ─ classify mean ≥ 0.5 → 1 else 0 -----------------------------------
    if (!file.exists(bin_file)) {
      cat("  >", yr, "binary …\n")
      rcl <- matrix(c(0, 0.5,    0.5,    1, 0, 1), nrow = 2, ncol = 3)
      classify(rast(mean_file), rcl,
               filename  = bin_file,
               overwrite = TRUE,
               datatype  = "INT1U",
               gdal      = "COMPRESS=LZW")
      terra::tmpFiles(remove = TRUE, current = TRUE, orphan = TRUE)
    }
    
    ## 3 ─ quick PNG map -----------------------------------------------------
    if (!file.exists(png_file)) {
      cat("  >", yr, "png …\n")
      r_df <- as.data.frame(rast(bin_file), xy = TRUE, na.rm = FALSE)
      names(r_df)[3] <- "value"
      r_df$value <- factor(r_df$value, levels = c(0, 1))
      
      p <- ggplot() +
        geom_raster(data = r_df, aes(x = x, y = y, fill = value)) +
        scale_fill_manual(values = c("0" = "white", "1" = "green"),
                          labels  = c("0" = "Unsuitable", "1" = "Suitable"),
                          guide   = guide_legend(ncol = 1)) +
        geom_sf(data = contig_states, fill = NA,
                colour = "black", linewidth = 0.3) +
        coord_sf(xlim = c(-130, -60), ylim = c(20, 55), expand = FALSE) +
        ggtitle(paste(yr, thr_name, "≥ 50 % of days")) +
        theme_minimal() +
        theme(axis.title      = element_blank(),
              axis.text       = element_blank(),
              axis.ticks      = element_blank(),
              panel.grid      = element_blank(),
              legend.position = "right",
              legend.title    = element_blank(),
              legend.background = element_rect(fill = "grey95", colour = NA),
              legend.key        = element_rect(fill = "grey95"))
      
      ggsave(png_file, plot = p, width = 10, height = 6, dpi = 300)
      rm(r_df, p)
    }
    
    gc()
  }
}
cat("=== done ===\n")
