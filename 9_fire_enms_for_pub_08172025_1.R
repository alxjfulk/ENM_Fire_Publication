# ------------------------------#
# Packages
# ------------------------------#
library(terra)     # rast()
library(ggplot2)   # plotting
library(sf)        # st_transform(), st_crs()
library(tigris)    # states()
options(tigris_use_cache = TRUE)

# ------------------------------#
# USER INPUT
# ------------------------------#
# Input rasters (your 6 files)
enm_paths <- c(
  "C:/Users/bigfo/Downloads/glm_fire_tifs/20220501-20220509.tif",
  "C:/Users/bigfo/Downloads/glm_fire_tifs/20220704-20220712.tif",
  "C:/Users/bigfo/Downloads/glm_fire_tifs/20220829-20220906.tif",
  "C:/Users/bigfo/Downloads/gbm_fire_tifs/20220501-20220509.tif",
  "C:/Users/bigfo/Downloads/gbm_fire_tifs/20220704-20220712.tif",
  "C:/Users/bigfo/Downloads/gbm_fire_tifs/20220829-20220906.tif"
)

# Where to save images
out_dir <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/images"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: derive model prefix ("glm" / "gbm") from the input path
model_prefix_from_path <- function(p) {
  if (grepl("glm", p, ignore.case = TRUE)) return("glm")
  if (grepl("gbm", p, ignore.case = TRUE)) return("gbm")
  return("enm")
}

# Helper: build output PNG name from input path
out_png_from_in <- function(in_path) {
  base <- tools::file_path_sans_ext(basename(in_path)) # e.g., "20220501-20220509"
  prefix <- model_prefix_from_path(in_path)            # "glm" or "gbm"
  file.path(out_dir, paste0(prefix, "_", base, ".png"))
}

# ------------------------------#
# Pre-load contiguous state borders once
# (reprojected to each raster's CRS inside the loop if needed)
# ------------------------------#
contig_states_raw <- states(cb = TRUE)
contig_states_raw <- contig_states_raw[!contig_states_raw$STUSPS %in% c("AK","HI","PR","GU","VI","AS","MP"), ]

# ------------------------------#
# Loop over rasters
# ------------------------------#
for (enm_path in enm_paths) {
  message("\n--- Processing: ", enm_path, " ---")
  out_enm_only_png <- out_png_from_in(enm_path)
  message("Output: ", out_enm_only_png)
  
  # ---- LOAD RASTER ----
  enm <- rast(enm_path)
  
  # ---- REPROJECT STATE BORDERS TO MATCH RASTER CRS (if needed) ----
  if (is.na(st_crs(contig_states_raw)) || is.na(crs(enm))) {
    # If either CRS is missing, just try to plot without transform
    contig_states <- contig_states_raw
  } else {
    if (st_crs(contig_states_raw) != st_crs(enm)) {
      contig_states <- st_transform(contig_states_raw, crs(enm))
    } else {
      contig_states <- contig_states_raw
    }
  }
  
  # ---- CONVERT RASTER TO DATA.FRAME FOR ggplot ----
  # Note: if rasters are huge, consider tidyterra::geom_spatraster() to avoid this conversion.
  enm_df <- as.data.frame(enm, xy = TRUE)
  colnames(enm_df)[3] <- "enm"  # ensure column is named "enm"
  
  # ---- PLOT (ENM ONLY) ----
  p1 <- ggplot() +
    geom_raster(data = enm_df, aes(x = x, y = y, fill = factor(enm))) +
    scale_fill_manual(values = c("0" = "white", "1" = "green"), na.value = "transparent") +
    geom_sf(data = contig_states, fill = NA, color = "black", size = 0.4) +
    coord_sf(expand = FALSE) +
    theme_minimal() +
    theme(
      legend.position = "none",
      panel.border     = element_rect(color = "black", fill = NA, size = 0.5),
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank()
    ) +
    labs(x = NULL, y = NULL) +
    # Degree symbols; round to 0 decimals; avoid -0
    scale_x_continuous(labels = function(x) {
      xr <- round(x)
      xr[abs(xr) < .Machine$double.eps] <- 0
      paste0(xr, "°")
    }) +
    scale_y_continuous(labels = function(y) {
      yr <- round(y)
      yr[abs(yr) < .Machine$double.eps] <- 0
      paste0(yr, "°")
    })
  
  # ---- SAVE ----
  ggsave(out_enm_only_png, p1, width = 6, height = 5, dpi = 300)
  message("Saved: ", out_enm_only_png)
  
  # ---- CLEAN UP PER ITERATION ----
  rm(enm, enm_df, p1, contig_states)
  gc()
}

message("\nAll done.")
