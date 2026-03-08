###############################################################################
##  Tick ENM | Resume‑safe reclassification & map production                 ##
##  ‑‑ skips files / years / thresholds that already exist                   ##
###############################################################################

## ---- libraries -------------------------------------------------------------
library(terra)     # raster i/o
library(gtools)    # mixedsort()
library(magick)    # animated GIFs
library(ggplot2)
library(biomod2)
library(sf)
library(tigris)    # state borders
options(tigris_use_cache = TRUE)
## ----------------------------------------------------------------------------

## ---- USER paths ------------------------------------------------------------
input_dir  <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/Amblyomma.americanum"
model_file <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/Amblyomma.americanum/Amblyomma.americanum.1746022458.models.out"

# --- behaviour flags ---------------------------------------------------------
skip_year_if_done <- TRUE   # set FALSE if you want to overwrite completed years
skip_layer_if_done <- TRUE   # re‑process individual layers if FALSE
## ----------------------------------------------------------------------------

## ---- 1 | derive omission‑rate thresholds ----------------------------------
## ---- 1 | derive the four threshold matrices -------------------------------
gam.bio1   <- get(load(model_file))
#set working directory to the folder containing Amblyomma.americanum that has model output folders within 
setwd("C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/")
results3   <- get_formal_data(gam.bio1)
results1   <- get_predictions(gam.bio1)
results12  <- get_predictions(gam.bio1, evaluation = TRUE)

train <- cbind(data.frame(results1$pred / 1000),
               data.frame(results3@data.species))
test  <- cbind(data.frame(results12$pred.eval / 1000),
               data.frame(results3@eval.data.species))
names(train) <- c("fitted", "pres_abs")
names(test)  <- c("fitted", "pres_abs")

train.Pres <- train[train$pres_abs == 1, ]

mtp5n  <- round(nrow(train.Pres) * 0.05)
mtp10n <- round(nrow(train.Pres) * 0.10)

train.Pres <- train.Pres[order(train.Pres$fitted), ]

mtp0.t  <- train.Pres[1,  "fitted"]
mtp5.t  <- train.Pres[mtp5n,  "fitted"]
mtp10.t <- train.Pres[mtp10n, "fitted"]

flat05  <- matrix(c(0,0.5,0.5,1,0,1),nrow = 2, ncol =3)
mo      <- matrix(c(0, mtp0.t,  mtp0.t, 1, 0, 1),nrow = 2, ncol =3)
mo5     <- matrix(c(0, mtp5.t,  mtp5.t, 1, 0, 1),nrow = 2, ncol =3)
mo10    <- matrix(c(0, mtp10.t, mtp10.t,1, 0, 1),nrow = 2, ncol =3)

thresholds <- list(
  flat05 = flat05,
  mtp0   = mo,
  mtp5   = mo5,
  mtp10  = mo10
)
## ----------------------------------------------------------------------------

## ---- 2 | contiguous‑U.S. border once --------------------------------------
contig_states <- states(cb = TRUE)
contig_states <- contig_states[!contig_states$STUSPS %in% c("AK","HI","PR","GU","VI","AS","MP"), ]
## ----------------------------------------------------------------------------

## ---- 3 | gather all 8‑day prediction TIFFs ---------------------------------
tif_files <- list.files(
  path       = input_dir,
  pattern    = "^proj_\\d{8}-\\d{8}_Amblyomma\\.americanum\\.tif$",
  full.names = TRUE,
  recursive  = TRUE
)
## ----------------------------------------------------------------------------

## ---- 4 | loop over thresholds & years -------------------------------------
for (thr_name in names(thresholds)) {
  
  cat("==== Threshold:", thr_name, "====\n")
  reclass_mat <- thresholds[[thr_name]]
  
  out_root <- file.path(input_dir, "thresholds", thr_name)
  gif_root <- file.path(out_root, "gifs")
  map_root <- file.path(out_root, "enhanced_png")
  dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(gif_root, recursive = TRUE, showWarnings = FALSE)
  dir.create(map_root, recursive = TRUE, showWarnings = FALSE)
  
  for (year in 2014:2022) {
    
    year_tif <- file.path(out_root, paste0(year, ".tif"))
    year_gif <- file.path(gif_root, year, paste0(year, ".gif"))
    if (skip_year_if_done && file.exists(year_tif) && file.exists(year_gif)) {
      cat("  >>", year, "already complete – skipping\n")
      next
    }
    
    yr_files <- tif_files[substr(basename(tif_files), 6, 9) == as.character(year)]
    yr_files <- mixedsort(yr_files)
    if (!length(yr_files)) next
    
    tmp_dir <- file.path(out_root, "_tmp", year)
    dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(gif_root, year), showWarnings = FALSE, recursive = TRUE)
    dir.create(file.path(map_root, year), showWarnings = FALSE, recursive = TRUE)
    
    tif_paths <- character(0)
    
    for (f in yr_files) {
      
      date_lbl <- sub("^proj_", "", sub("_Amblyomma\\.americanum\\.tif$", "", basename(f)))
      out_tif  <- file.path(tmp_dir, paste0(date_lbl, ".tif"))
      png_file <- file.path(map_root, year, paste0(date_lbl, ".png"))
      
      ## -- classify only if needed -----------------------------------------
      if (!file.exists(out_tif) || !skip_layer_if_done) {
        r <- rast(f) / 1000
        
        # Mask to contiguous U.S. to remove areas outside the country
        r <- terra::mask(r, vect(contig_states))
        
        # Reclassify
        r_bin <- classify(r, reclass_mat, include.lowest = TRUE)
        
        # Set any remaining NA (inside the U.S.) to 0 (unsuitable)
        r_bin[is.na(r_bin)] <- 0
        
        # Save with compression and explicit NA flag
        writeRaster(r_bin,
                    filename = out_tif,
                    overwrite = TRUE,
                    datatype = "INT1U",
                    gdal     = c("COMPRESS=LZW", "PIXELTYPE=BYTE"),
                    NAflag   = 255)
      }
      tif_paths <- c(tif_paths, out_tif)
      
      ## -- PNG only if needed ----------------------------------------------
      if (!file.exists(png_file) || !skip_layer_if_done) {
        r_df <- as.data.frame(rast(out_tif), xy = TRUE, na.rm = FALSE)
        names(r_df)[3] <- "value"
        r_df$value <- factor(r_df$value, levels = c(0, 1))
        
        p <- ggplot() +
          geom_raster(data = r_df, aes(x = x, y = y, fill = value)) +
          scale_fill_manual(values = c("0" = "white", "1" = "green"),
                            labels = c("0" = "Unsuitable", "1" = "Suitable"),
                            guide  = guide_legend(ncol = 1)) +
          geom_sf(data = contig_states, fill = NA, color = "black", linewidth = 0.3) +
          coord_sf(xlim = c(-130, -60), ylim = c(20, 55), expand = FALSE) +
          ggtitle(date_lbl) +
          theme_minimal() +
          theme(axis.title      = element_blank(),
                axis.text       = element_blank(),
                axis.ticks      = element_blank(),
                panel.grid      = element_blank(),
                legend.position = "right",
                legend.title    = element_blank(),
                legend.background = element_rect(fill = "grey95", colour = NA),
                legend.key        = element_rect(fill  = "grey95"))
        
        ggsave(png_file, plot = p, width = 10, height = 6, dpi = 300)
        rm(p, r_df)
      }
      tif_paths <- unique(tif_paths)  # avoid duplicates if loop re‑run
      gc()
    }
    
    ## -- rebuild annual stack if missing -----------------------------------
    if (!file.exists(year_tif) || !skip_year_if_done) {
      yr_stack <- rast(mixedsort(tif_paths))
      writeRaster(yr_stack, year_tif, overwrite = TRUE,
                  datatype = "INT1U", gdal = c("COMPRESS=LZW"))
      rm(yr_stack); gc()
    }
    
    ## -- rebuild GIF if missing --------------------------------------------
    if (!file.exists(year_gif) || !skip_year_if_done) {
      png_paths <- mixedsort(list.files(file.path(map_root, year), pattern = "\\.png$", full.names = TRUE))
      gif <- image_read(png_paths)
      image_write_gif(gif, path = year_gif, delay = 0.5)
    }
  }
  cat("==== Done threshold:", thr_name, "====\n\n")
}
