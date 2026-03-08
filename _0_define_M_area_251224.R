###############################################################################
# _0_define_M_area_clean.R
#
# Purpose
#   Build an accessible area (M) polygon for Amblyomma americanum using:
#     1) GBIF occurrence download (pre-2016)
#     2) Filter to contiguous U.S. (CONUS)
#     3) Spatial thinning (e.g., 25 km)
#     4) 150 km buffers around thinned points
#     5) Union buffers into one M polygon
#     6) Save as GPKG/SHP and (optional) rasterize to a GeoTIFF mask
#
# Notes
#   - This script intentionally does NOT include any PRISM processing, PCA, kuenm,
#     MaxEnt calibration, etc. Those steps belong in later pipeline scripts.
#   - This script uses modern spatial packages: sf + terra.
###############################################################################

############################
# 0) LIBRARIES
############################

library(rgbif)   # GBIF download/search
library(dplyr)   # data wrangling
library(sf)      # vector spatial ops (buffer, union, intersect)
library(terra)   # rasterize + write GeoTIFF
library(tigris)  # CONUS states basemap polygon (optional, but handy)
library(ggplot2) # optional plotting
library(spThin)  # thinning by minimum distance (km)

options(tigris_use_cache = TRUE)

############################
# 1) USER SETTINGS
############################

# Target species name (GBIF uses scientificName)
species_name <- "Amblyomma americanum"

# Paper methods: use GBIF records BEFORE 2016
year_max <- 2015L

# Paper methods: thinning distance (km) and buffer distance (km)
thin_km   <- 25L
buffer_km <- 150L

# Output folder(s)
out_dir <- "M_area_outputs"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Outputs
out_occ_csv   <- file.path(out_dir, "GBIF_occ_pre2016_CONUS.csv")
out_m_gpkg    <- file.path(out_dir, "M_area_150km.gpkg")
out_m_shp     <- file.path(out_dir, "M_area_150km.shp")
out_mask_tif  <- file.path(out_dir, "M_area_mask_150km.tif")

# Rasterization settings (only used if rasterize_to_tif == TRUE)
rasterize_to_tif <- TRUE

# Option A: Use a template raster you already use (best for alignment)
# template_raster_path <- "path/to/your/template_raster.tif"
template_raster_path <- NULL

# Option B: If no template raster, create one at this resolution (meters)
# (EPSG:5070 is meters; 1000 = 1 km cells)
mask_resolution_m <- 1000

# Plot a quick CONUS map overlay?
make_quick_plot <- TRUE

############################
# 2) GET CONUS POLYGON (CONTIGUOUS US)
############################

# We use Census cartographic boundaries for states and union them.
# Then drop AK/HI/territories to build a CONUS polygon.
states_sf <- tigris::states(cb = TRUE, year = 2022, class = "sf") %>%
  filter(!STUSPS %in% c("AK", "HI", "PR", "GU", "VI", "AS", "MP"))

conus_sf <- states_sf %>%
  st_union() %>%
  st_as_sf() %>%
  st_make_valid()

# Ensure WGS84 for filtering points
conus_sf <- st_transform(conus_sf, 4326)

############################
# 3) DOWNLOAD GBIF OCCURRENCES (PRE-2016)
############################

# We page through GBIF results in chunks because occ_search has a limit per request.
# This avoids requiring a GBIF "download" job unless records are extremely large.
fetch_gbif_paged <- function(scientificName, year_max, page_limit = 300, max_pages = 2000) {
  out_list <- list()
  offset <- 0
  page <- 1
  
  repeat {
    cat("GBIF request page", page, "offset", offset, "...\n")
    
    res <- rgbif::occ_search(
      scientificName = scientificName,
      hasCoordinate  = TRUE,
      year           = paste0("*," , year_max),  # all years up to year_max
      limit          = page_limit,
      start          = offset
    )
    
    dat <- res$data
    if (nrow(dat) == 0) break
    
    out_list[[page]] <- dat
    
    offset <- offset + page_limit
    page <- page + 1
    
    # Stop if we’ve fetched everything GBIF reports
    if (!is.null(res$meta$endOfRecords) && isTRUE(res$meta$endOfRecords)) break
    
    # Safety stop to avoid infinite loops if GBIF behaves oddly
    if (page > max_pages) {
      warning("Hit max_pages; returning partial download. Consider GBIF occ_download for full pull.")
      break
    }
  }
  
  dplyr::bind_rows(out_list)
}

gbif_raw <- fetch_gbif_paged(
  scientificName = species_name,
  year_max       = year_max
)

# Keep only the columns we actually need downstream.
gbif_occ <- gbif_raw %>%
  transmute(
    lon  = decimalLongitude,
    lat  = decimalLatitude,
    year = as.integer(year),
    gbifID = gbifID,
    key    = key,
    basisOfRecord = basisOfRecord
  ) %>%
  filter(!is.na(lon), !is.na(lat), !is.na(year)) %>%
  distinct(lon, lat, year, .keep_all = TRUE)

cat("GBIF occurrences (pre-2016) downloaded:", nrow(gbif_occ), "\n")

############################
# 4) FILTER OCCURRENCES TO CONUS
############################

# Convert occurrences to sf points
pts_sf <- st_as_sf(gbif_occ, coords = c("lon", "lat"), crs = 4326)

# Keep only points within CONUS polygon
pts_conus <- st_join(pts_sf, conus_sf, join = st_within, left = FALSE)

# Back to a plain data.frame (spThin expects lon/lat columns)
gbif_conus <- pts_conus %>%
  st_drop_geometry() %>%
  mutate(
    lon = gbif_occ$lon[match(key, gbif_occ$key)],
    lat = gbif_occ$lat[match(key, gbif_occ$key)]
  )

# If the match-based lon/lat restore above ever annoys you, we can instead
# rebuild lon/lat from geometry; I kept it simple for readability.

cat("GBIF occurrences within CONUS:", nrow(gbif_conus), "\n")

# Save the filtered occurrences (useful for reproducibility/debugging)
write.csv(gbif_conus, out_occ_csv, row.names = FALSE)

############################
# 5) SPATIAL THINNING (KM)
############################

# spThin requires:
#   - lat column name
#   - long column name
#   - species column name (even if only one species)
thin_input <- gbif_conus %>%
  mutate(species = "americanum") %>%
  select(lon, lat, year, species)

thin_res <- spThin::thin(
  loc.data                 = thin_input,
  lat.col                  = "lat",
  long.col                 = "lon",
  spec.col                 = "species",
  thin.par                 = thin_km,
  reps                     = 1,
  locs.thinned.list.return = TRUE,
  write.files              = FALSE,
  verbose                  = TRUE
)

gbif_thin <- thin_res[[1]]
cat("Occurrences after thinning:", nrow(gbif_thin), "\n")

############################
# 6) BUILD M POLYGON (150 KM BUFFERS)
############################

# Buffering should be done in a projected CRS with meters.
# EPSG:5070 (US Albers Equal Area) is a good choice for CONUS.
pts_thin_sf <- st_as_sf(gbif_thin, coords = c("lon", "lat"), crs = 4326) %>%
  st_transform(5070)

buffer_m <- buffer_km * 1000

# Buffer each point; union into one polygon; clip to CONUS (optional but nice)
buf_each  <- st_buffer(pts_thin_sf, dist = buffer_m)
buf_union <- st_union(buf_each) %>% st_as_sf()

conus_5070 <- st_transform(conus_sf, 5070)

M_5070 <- st_intersection(buf_union, conus_5070) %>%
  st_make_valid()

# Save in WGS84 for easy mapping / sharing
M_wgs84 <- st_transform(M_5070, 4326)

############################
# 7) SAVE M POLYGON (GPKG + SHP)
############################

# GeoPackage (recommended)
st_write(M_wgs84, out_m_gpkg, delete_dsn = TRUE, quiet = TRUE)

# Shapefile (optional legacy format)
st_write(M_wgs84, out_m_shp, delete_dsn = TRUE, quiet = TRUE)

cat("Saved M polygon:\n  ", out_m_gpkg, "\n  ", out_m_shp, "\n", sep = "")

############################
# 8) OPTIONAL QUICK PLOT (CONUS + M)
############################

if (isTRUE(make_quick_plot)) {
  p <- ggplot() +
    geom_sf(data = states_sf, fill = NA) +
    geom_sf(data = M_wgs84, alpha = 0.35) +
    coord_sf(datum = NA) +
    theme_minimal()
  
  print(p)
}

############################
# 9) OPTIONAL: RASTERIZE M TO A GEOTIFF MASK
############################

if (isTRUE(rasterize_to_tif)) {
  
  # Convert to terra vector in EPSG:5070 (meters)
  M_vect <- terra::vect(M_5070)
  
  # Choose a raster template:
  #   - Best: match an existing raster grid (PRISM/MODIS/etc.)
  #   - Otherwise: create a new grid at chosen resolution over M’s extent
  if (!is.null(template_raster_path)) {
    template_r <- terra::rast(template_raster_path)
    # Project M to template CRS if needed
    if (!terra::same.crs(M_vect, template_r)) {
      M_vect <- terra::project(M_vect, terra::crs(template_r))
    }
  } else {
    template_r <- terra::rast(
      ext(M_vect),
      resolution = mask_resolution_m,
      crs = terra::crs(M_vect)
    )
  }
  
  # Rasterize: 1 inside M, 0 outside
  mask_r <- terra::rasterize(
    x = M_vect,
    y = template_r,
    field = 1,
    background = 0
  )
  
  terra::writeRaster(
    mask_r,
    out_mask_tif,
    overwrite = TRUE,
    wopt = list(gdal = "COMPRESS=LZW")
  )
  
  cat("Saved GeoTIFF mask:\n  ", out_mask_tif, "\n", sep = "")
}

###############################################################################
# END
###############################################################################
