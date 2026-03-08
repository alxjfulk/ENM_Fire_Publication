###############################################################################
##  Tick ENM | Mobility-Oriented Parity (MOP) using mop R package            ##
##  Updated 8_MOP_251224.R                                                  ##
##                                                                           ##
##  Changes in this version                                                 ##
##   1) Write each output type to its own subfolder                          ##
##   2) Create PNG plots for each saved raster output                        ##
##   3) Print + save the detailed interpretation table (CSV + RDS)           ##
##   4) Dedicated terra temp directory + aggressive cleanup each iteration   ##
###############################################################################

## ---- libraries -------------------------------------------------------------
library(terra)    # raster I/O, plotting, and temp file handling
library(mop)      # MOP implementation
library(gtools)   # mixedsort() for ordering filenames

###############################################################################
## 0) Temp directory + terra options                                          ##
###############################################################################

# Dedicated temp dir reduces "Permission denied" issues in Windows temp folders
terra_tmp_dir <- "E:/terra_tmp_mop"
if (!dir.exists(terra_tmp_dir)) dir.create(terra_tmp_dir, recursive = TRUE, showWarnings = FALSE)

# Keep terra from hoarding RAM; adjust memmax down if you want to reserve more RAM
terraOptions(
  tempdir = terra_tmp_dir,
  memfrac = 0.90,  # conservative fraction of RAM terra may use
  memmax  = 20      # GB cap for terra (adjust to your machine)
)
# terraOptions(todisk = TRUE)  # Uncomment for even lower RAM (slower)

###############################################################################
## 1) USER paths / settings                                                   ##
###############################################################################

# Projection (G) environmental stacks: directory with multi-layer TIFFs
proj_env_dir <- "E:/high_res_fire/"

# Output root for all MOP outputs
mop_output_root <- "E:/MOP_251224/"

# Which projection files to use?
proj_pattern <- "^PRISM_Fire_HighRes_\\d{8}-\\d{8}\\.tif$"

# MOP detail level
mop_type <- "detailed"   # "detailed", "basic", "simple"

# Resume-safety
skip_if_done      <- TRUE
overwrite_rasters <- TRUE

# OPTIONAL: save the per-variable detailed layers (towards_low_end / towards_high_end)?
# These are very helpful for interpretation but add some I/O + PNG plotting time.
save_detailed_layers <- TRUE

# PNG plot settings (bigger = easier to interpret)
png_width_px  <- 2200
png_height_px <- 1600
png_res_dpi   <- 300

# For faster plotting on huge rasters: downsample for the PNG preview
# (GeoTIFF rasters are still saved at full resolution.)
plot_maxcell <- 2e6

###############################################################################
## 1b) GIF settings (runs AFTER all MOP rasters/PNGs are created)             ##
###############################################################################

# Set TRUE to automatically build yearly GIFs once all MOP runs finish.
make_gifs_after_mop <- TRUE

# Animation speed: frames per second (higher = faster)
gif_fps  <- 2

# Loop behavior: 0 = loop forever; 1 = play once
gif_loop <- 0

# Overwrite existing GIFs?
gif_overwrite <- FALSE

# Include per-variable detailed layer folders (towards_low_end / towards_high_end)?
# WARNING: This can create a LOT of GIFs (one per variable per year).
gif_include_detailed_layers <- TRUE


###############################################################################
## 2) Calibration input                                                       ##
###############################################################################

# Option A: calibration variables saved as a matrix/data.frame in an RDS
use_calib_matrix <- TRUE
load_matrix_rds  <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/training_subset.rds"

# Option B: calibration variables as a multi-layer GeoTIFF stack
# (Only used if use_calib_matrix == FALSE)
calib_env_stack  <- NULL  # e.g., "C:/path/to/calibration_env_stack.tif"

# Optional: name mapping (calibration names -> raster layer names)
name_map <- c(
  "tdmean"    = "MDT",
  "vpdmin"    = "MinVPD",
  "vpdmax"    = "MaxVPD",
  "ppt"       = "Precip",
  "tmean"     = "MeanTemp",
  "tmin"      = "MinTemp",
  "tmax"      = "MaxTemp",
  "fire_pres" = "fire_pres"
)

###############################################################################
## 3) Output subfolders                                                       ##
###############################################################################

# Each output type gets its own subfolder for both .tif and .png previews
out_dirs <- list(
  distance              = file.path(mop_output_root, "distance"),
  basic                 = file.path(mop_output_root, "basic"),
  simple                = file.path(mop_output_root, "simple"),
  towards_low_combined  = file.path(mop_output_root, "towards_low_combined"),
  towards_high_combined = file.path(mop_output_root, "towards_high_combined"),
  detailed_low_end      = file.path(mop_output_root, "detailed", "towards_low_end"),
  detailed_high_end     = file.path(mop_output_root, "detailed", "towards_high_end"),
  interpretation        = file.path(mop_output_root, "interpretation")
)

for (d in out_dirs) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}


###############################################################################
## Helper: build year-by-year GIFs from the PNG previews                      ##
###############################################################################
# This is designed for your filename style, e.g.:
#   PRISM_Fire_HighRes_20140101-20140109_MOP_basic.png
#
# It will:
#   - scan each output folder for PNGs
#   - extract the start date (YYYYMMDD) from each filename
#   - group frames by year (YYYY)
#   - order frames by the start date
#   - write one GIF per year into a "gifs/" subfolder inside each output folder
#
# Required packages:
#   - magick (image read/animate/write)
#   - gtools (mixedsort for stable ordering)
#
# NOTE: We avoid install.packages() inside the script. If magick is missing,
#       this will stop with a clear message.
###############################################################################

extract_start_date_yyyymmdd <- function(filename) {
  # Extract the first date in a YYYYMMDD-YYYYMMDD range.
  # Returns NA if the pattern is not found.
  m <- regexpr("\\d{8}-\\d{8}", filename)
  if (m[1] == -1) return(NA_character_)
  rng <- regmatches(filename, m)
  substr(rng, 1, 8)
}

make_year_gif_from_files <- function(files,
                                     out_gif,
                                     fps = 3,
                                     loop = 0,
                                     overwrite = TRUE,
                                     verbose = TRUE) {
  if (!length(files)) return(invisible(NULL))
  
  if (!requireNamespace("magick", quietly = TRUE)) {
    stop("Package 'magick' is required to write GIFs. Install it with: install.packages('magick')")
  }
  
  out_dir <- dirname(out_gif)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (!overwrite && file.exists(out_gif)) {
    if (verbose) cat("GIF exists (skipping):", out_gif, "\n")
    return(invisible(out_gif))
  }
  
  img  <- magick::image_read(files)
  anim <- magick::image_animate(img, fps = fps, loop = loop)
  magick::image_write(anim, path = out_gif, format = "gif")
  
  if (verbose) cat("Wrote GIF:", out_gif, "\n")
  invisible(out_gif)
}

# --- NEW: extract detailed variable name (e.g., MaxTemp) ---
extract_detailed_var <- function(filename) {
  # Matches ..._towards_low_end_<VAR>.png OR ..._towards_high_end_<VAR>.png
  m <- regexpr("_(towards_low_end|towards_high_end)_(.+)\\.png$", filename)
  if (m[1] == -1) return(NA_character_)
  s <- regmatches(filename, m)
  sub("^_(towards_low_end|towards_high_end)_", "", sub("\\.png$", "", s))
}

make_yearly_gifs_for_dir <- function(png_dir,
                                     result_label,
                                     fps = 3,
                                     loop = 0,
                                     overwrite = TRUE,
                                     verbose = TRUE,
                                     detailed_by_variable = FALSE) {
  if (!dir.exists(png_dir)) return(invisible(NULL))
  
  png_files <- list.files(png_dir, pattern = "\\.png$", full.names = TRUE, recursive = FALSE)
  if (!length(png_files)) {
    if (verbose) cat("No PNGs found in:", png_dir, "\n")
    return(invisible(NULL))
  }
  
  starts <- vapply(basename(png_files), extract_start_date_yyyymmdd, character(1))
  keep   <- !is.na(starts)
  png_files <- png_files[keep]
  starts    <- starts[keep]
  if (!length(png_files)) {
    if (verbose) cat("PNGs found, but none matched YYYYMMDD-YYYYMMDD in:", png_dir, "\n")
    return(invisible(NULL))
  }
  
  years <- substr(starts, 1, 4)
  
  gif_dir <- file.path(png_dir, "gifs")
  if (!dir.exists(gif_dir)) dir.create(gif_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (isTRUE(detailed_by_variable)) {
    vars <- vapply(basename(png_files), extract_detailed_var, character(1))
    keep2 <- !is.na(vars)
    png_files <- png_files[keep2]
    starts    <- starts[keep2]
    years     <- years[keep2]
    vars      <- vars[keep2]
    
    if (!length(png_files)) {
      if (verbose) cat("No detailed-layer PNGs matched *_towards_*_end_<VAR>.png in:", png_dir, "\n")
      return(invisible(NULL))
    }
    
    for (yy in sort(unique(years))) {
      for (vv in sort(unique(vars[years == yy]))) {
        idx <- which(years == yy & vars == vv)
        ord <- order(as.integer(starts[idx]), gtools::mixedsort(basename(png_files[idx])))
        frames <- png_files[idx][ord]
        
        out_gif <- file.path(gif_dir, paste0("MOP_", result_label, "_", vv, "_", yy, ".gif"))
        
        if (verbose) {
          cat("\nGIF build |", result_label, "|", vv, "| year", yy, "| frames:", length(frames), "\n")
          cat("  first:", basename(frames[1]), "\n")
          cat("  last :", basename(frames[length(frames)]), "\n")
        }
        
        make_year_gif_from_files(frames, out_gif, fps, loop, overwrite, verbose)
      }
    }
    
    return(invisible(gif_dir))
  }
  
  # Non-detailed: one GIF per year
  for (yy in sort(unique(years))) {
    idx <- which(years == yy)
    ord <- order(as.integer(starts[idx]), gtools::mixedsort(basename(png_files[idx])))
    frames <- png_files[idx][ord]
    
    out_gif <- file.path(gif_dir, paste0("MOP_", result_label, "_", yy, ".gif"))
    
    if (verbose) {
      cat("\nGIF build |", result_label, "| year", yy, "| frames:", length(frames), "\n")
      cat("  first:", basename(frames[1]), "\n")
      cat("  last :", basename(frames[length(frames)]), "\n")
    }
    
    make_year_gif_from_files(frames, out_gif, fps, loop, overwrite, verbose)
  }
  
  invisible(gif_dir)
}

make_all_mop_gifs <- function(out_dirs,
                              fps = 3,
                              loop = 0,
                              overwrite = TRUE,
                              include_detailed_layers = FALSE,
                              verbose = TRUE) {
  keep_keys <- c("distance", "basic", "simple",
                 "towards_low_combined", "towards_high_combined")
  
  if (isTRUE(include_detailed_layers)) {
    keep_keys <- c(keep_keys, "detailed_low_end", "detailed_high_end")
  }
  keep_keys <- intersect(keep_keys, names(out_dirs))
  
  for (k in keep_keys) {
    detailed_flag <- k %in% c("detailed_low_end", "detailed_high_end")
    
    make_yearly_gifs_for_dir(
      png_dir              = out_dirs[[k]],
      result_label         = k,
      fps                  = fps,
      loop                 = loop,
      overwrite            = overwrite,
      verbose              = verbose,
      detailed_by_variable = detailed_flag
    )
  }
  
  invisible(TRUE)
}



###############################################################################
## Helper: write a raster + a PNG preview                                     ##
###############################################################################
write_raster_and_png <- function(r,
                                 tif_path,
                                 png_path,
                                 overwrite = TRUE,
                                 datatype = NULL,
                                 main_title = NULL,
                                 maxcell = 2e6,
                                 width = 2200,
                                 height = 1600,
                                 res = 200) {
  if (is.null(r) || !inherits(r, "SpatRaster")) return(invisible(FALSE))

  # Write GeoTIFF
  wopt_list <- list(gdal = "COMPRESS=LZW")
  if (!is.null(datatype)) wopt_list$datatype <- datatype

  writeRaster(r, tif_path, overwrite = overwrite, wopt = wopt_list)

  # Write PNG preview (downsample for speed if raster is huge)
  png(filename = png_path, width = width, height = height, res = res)
  on.exit(dev.off(), add = TRUE)

  if (is.null(main_title)) main_title <- basename(tif_path)
  try(terra::plot(r, main = main_title, maxcell = maxcell), silent = TRUE)

  invisible(TRUE)
}

###############################################################################
## Helper: load calibration set (M) once                                      ##
###############################################################################
load_calibration_M <- function(use_matrix,
                               matrix_rds = NULL,
                               raster_path = NULL) {
  if (use_matrix) {
    if (is.null(matrix_rds) || !file.exists(matrix_rds)) {
      stop("Calibration matrix RDS not found at:\n  ", matrix_rds)
    }

    M1 <- readRDS(matrix_rds)

    # Keep only the variables you actually use for MOP
    vars <- c("fire_pres", "tmean", "tmin", "tmax", "vpdmin", "vpdmax", "ppt", "tdmean")
    M <- M1[, vars, drop = FALSE]

    # Coerce data.frame -> matrix safely
    if (is.data.frame(M)) M <- as.matrix(M)
    if (!is.matrix(M)) stop("Loaded calibration object is not a matrix/data.frame. Got: ", class(M)[1])

    # Force numeric (mop expects numeric variables)
    suppressWarnings({ M <- apply(M, 2, as.numeric) })
    M <- as.matrix(M)

    cat("Loaded calibration matrix with dimensions: ",
        nrow(M), " x ", ncol(M), "\n", sep = "")
    return(M)

  } else {
    if (is.null(raster_path) || !file.exists(raster_path)) {
      stop("Calibration raster stack not found at:\n  ", raster_path)
    }
    M <- rast(raster_path)
    cat("Loaded calibration raster stack with ", nlyr(M), " layers.\n", sep = "")
    return(M)
  }
}

###############################################################################
## Helper: align variable names between M and G                               ##
###############################################################################
align_names_M_to_G <- function(M, G, name_map = NULL) {
  # Apply optional mapping to M names/colnames
  if (!is.null(name_map)) {
    if (is.matrix(M)) {
      old <- colnames(M)
      new <- old
      idx <- which(old %in% names(name_map))
      new[idx] <- unname(name_map[old[idx]])
      colnames(M) <- new
    } else {
      old <- names(M)
      new <- old
      idx <- which(old %in% names(name_map))
      new[idx] <- unname(name_map[old[idx]])
      names(M) <- new
    }
  }

  # Enforce that M and G have matching variable names
  g_names <- names(G)

  if (is.matrix(M)) {
    m_names <- colnames(M)
    if (is.null(m_names)) stop("Calibration matrix has no colnames(). Please set colnames(M) to match raster layer names.")

    missing_in_M <- setdiff(g_names, m_names)
    extra_in_M   <- setdiff(m_names, g_names)

    if (length(missing_in_M) > 0) stop("Calibration matrix is missing variables found in projection raster:\n  ", paste(missing_in_M, collapse = ", "))

    # Subset/reorder matrix columns to match G
    M <- M[, g_names, drop = FALSE]

    if (length(extra_in_M) > 0) {
      cat("Note: calibration matrix had extra variables not in G; ignored:\n  ",
          paste(extra_in_M, collapse = ", "), "\n", sep = "")
    }
    return(M)

  } else {
    m_names <- names(M)
    missing_in_M <- setdiff(g_names, m_names)
    extra_in_M   <- setdiff(m_names, g_names)

    if (length(missing_in_M) > 0) stop("Calibration raster is missing layers found in projection raster:\n  ", paste(missing_in_M, collapse = ", "))

    M <- M[[g_names]]

    if (length(extra_in_M) > 0) {
      cat("Note: calibration raster had extra layers not in G; ignored:\n  ",
          paste(extra_in_M, collapse = ", "), "\n", sep = "")
    }
    return(M)
  }
}

###############################################################################
## Helper: single-file MOP runner                                             ##
###############################################################################
run_mop_single <- function(
    M_obj,
    proj_path,
    output_prefix = NULL,
    mop_type = c("detailed", "basic", "simple"),
    overwrite = FALSE,
    name_map = NULL
) {
  mop_type <- match.arg(mop_type)
  if (is.null(output_prefix)) output_prefix <- tools::file_path_sans_ext(basename(proj_path))

  cat("\n--------------------------------------------------\n")
  cat("MOP for projection:", basename(proj_path), "\n")
  cat("  Output prefix:", output_prefix, "\n")

  # Load projection raster (G)
  G <- rast(proj_path)

  # Align names (and reorder) between M and G
  M <- align_names_M_to_G(M_obj, G, name_map = name_map)

  # If M is a raster, check CRS alignment + (optional) resampling
  if (!is.matrix(M)) {
    if (!identical(crs(M), crs(G))) {
      stop("CRS differs between calibration raster and projection env stack.\nUse project()/resample() beforehand so they match.")
    }
    if (!all.equal(ext(M), ext(G)) || !all.equal(res(M), res(G))) {
      warning("Extent/resolution differ between M and G; resampling G to M.")
      G <- terra::resample(G, M, method = "bilinear")
    }
  }

  # Run mop::mop
  mop_res <- mop::mop(
    m = M,
    g = G,
    type = mop_type,
    calculate_distance = TRUE,
    where_distance     = "out_range",
    distance           = "euclidean",
    scale              = TRUE,
    center             = TRUE,
    fix_NA             = TRUE,
    progress_bar       = TRUE,
    parallel           = FALSE
  )

  cat("  MOP summary:\n")
  print(summary(mop_res))

  # Extract outputs
  r_dist   <- mop_res$mop_distances
  r_basic  <- mop_res$mop_basic
  r_simple <- mop_res$mop_simple
  r_det    <- mop_res$mop_detailed

  # Distance
  write_raster_and_png(
    r_dist,
    tif_path   = file.path(out_dirs$distance, paste0(output_prefix, "_MOP_distance.tif")),
    png_path   = file.path(out_dirs$distance, paste0(output_prefix, "_MOP_distance.png")),
    overwrite  = overwrite,
    datatype   = "FLT4S",
    main_title = paste0(output_prefix, " | MOP distance"),
    maxcell    = plot_maxcell,
    width      = png_width_px,
    height     = png_height_px,
    res        = png_res_dpi
  )

  # Basic
  basic_tif <- file.path(out_dirs$basic, paste0(output_prefix, "_MOP_basic.tif"))
  write_raster_and_png(
    r_basic,
    tif_path   = basic_tif,
    png_path   = file.path(out_dirs$basic, paste0(output_prefix, "_MOP_basic.png")),
    overwrite  = overwrite,
    datatype   = "INT1U",
    main_title = paste0(output_prefix, " | MOP basic (strict extrapolation)"),
    maxcell    = plot_maxcell,
    width      = png_width_px,
    height     = png_height_px,
    res        = png_res_dpi
  )

  # Simple
  write_raster_and_png(
    r_simple,
    tif_path   = file.path(out_dirs$simple, paste0(output_prefix, "_MOP_simple.tif")),
    png_path   = file.path(out_dirs$simple, paste0(output_prefix, "_MOP_simple.png")),
    overwrite  = overwrite,
    datatype   = "INT2S",
    main_title = paste0(output_prefix, " | MOP simple (# vars out of range)"),
    maxcell    = plot_maxcell,
    width      = png_width_px,
    height     = png_height_px,
    res        = png_res_dpi
  )

  # Detailed outputs
  if (!is.null(r_det) && is.list(r_det)) {

    # interpretation_combined (lookup for the combined code rasters)
    if ("interpretation_combined" %in% names(r_det) && !is.null(r_det$interpretation_combined)) {
      interp <- r_det$interpretation_combined

      # cat("\n  interpretation_combined (preview):\n")
      # print(utils::head(interp, 25))

      interp_csv <- file.path(out_dirs$interpretation, paste0(output_prefix, "_interpretation_combined.csv"))
      interp_rds <- file.path(out_dirs$interpretation, paste0(output_prefix, "_interpretation_combined.rds"))

      utils::write.csv(interp, interp_csv, row.names = FALSE)
      saveRDS(interp, interp_rds)
    }

    # towards_low_combined
    if ("towards_low_combined" %in% names(r_det) && inherits(r_det$towards_low_combined, "SpatRaster")) {
      write_raster_and_png(
        r_det$towards_low_combined,
        tif_path   = file.path(out_dirs$towards_low_combined, paste0(output_prefix, "_MOP_towards_low_combined.tif")),
        png_path   = file.path(out_dirs$towards_low_combined, paste0(output_prefix, "_MOP_towards_low_combined.png")),
        overwrite  = overwrite,
        datatype   = "INT4S",
        main_title = paste0(output_prefix, " | MOP detailed (towards LOW combined)"),
        maxcell    = plot_maxcell,
        width      = png_width_px,
        height     = png_height_px,
        res        = png_res_dpi
      )
    }

    # towards_high_combined
    if ("towards_high_combined" %in% names(r_det) && inherits(r_det$towards_high_combined, "SpatRaster")) {
      write_raster_and_png(
        r_det$towards_high_combined,
        tif_path   = file.path(out_dirs$towards_high_combined, paste0(output_prefix, "_MOP_towards_high_combined.tif")),
        png_path   = file.path(out_dirs$towards_high_combined, paste0(output_prefix, "_MOP_towards_high_combined.png")),
        overwrite  = overwrite,
        datatype   = "INT4S",
        main_title = paste0(output_prefix, " | MOP detailed (towards HIGH combined)"),
        maxcell    = plot_maxcell,
        width      = png_width_px,
        height     = png_height_px,
        res        = png_res_dpi
      )
    }

    # Optional: per-variable detailed layers
    if (isTRUE(save_detailed_layers)) {

      # towards_low_end (one layer per variable)
      if ("towards_low_end" %in% names(r_det) && inherits(r_det$towards_low_end, "SpatRaster")) {
        low_end <- r_det$towards_low_end

        for (nm in names(low_end)) {
          r1 <- low_end[[nm]]
          write_raster_and_png(
            r1,
            tif_path   = file.path(out_dirs$detailed_low_end, paste0(output_prefix, "_towards_low_end_", nm, ".tif")),
            png_path   = file.path(out_dirs$detailed_low_end, paste0(output_prefix, "_towards_low_end_", nm, ".png")),
            overwrite  = overwrite,
            datatype   = "INT1U",
            main_title = paste0(output_prefix, " | LOW end | ", nm),
            maxcell    = plot_maxcell,
            width      = png_width_px,
            height     = png_height_px,
            res        = png_res_dpi
          )
          rm(r1); gc()
        }
      }

      # towards_high_end (one layer per variable)
      if ("towards_high_end" %in% names(r_det) && inherits(r_det$towards_high_end, "SpatRaster")) {
        high_end <- r_det$towards_high_end

        for (nm in names(high_end)) {
          r1 <- high_end[[nm]]
          write_raster_and_png(
            r1,
            tif_path   = file.path(out_dirs$detailed_high_end, paste0(output_prefix, "_towards_high_end_", nm, ".tif")),
            png_path   = file.path(out_dirs$detailed_high_end, paste0(output_prefix, "_towards_high_end_", nm, ".png")),
            overwrite  = overwrite,
            datatype   = "INT1U",
            main_title = paste0(output_prefix, " | HIGH end | ", nm),
            maxcell    = plot_maxcell,
            width      = png_width_px,
            height     = png_height_px,
            res        = png_res_dpi
          )
          rm(r1); gc()
        }
      }
    }
  }

  # Aggressive cleanup to release file handles / RAM
  rm(r_dist, r_basic, r_simple, r_det, mop_res, G)
  gc()
  terra::tmpFiles(remove = TRUE, current = TRUE, orphan = TRUE)

  invisible(NULL)
}

###############################################################################
## Batch MOP over all projection stacks                                       ##
###############################################################################
run_mop_batch <- function(
    M_obj,
    proj_env_dir,
    proj_pattern = "\\.tif$",
    mop_type = c("detailed", "basic", "simple"),
    skip_if_done = TRUE,
    overwrite = TRUE,
    name_map = NULL
) {
  mop_type <- match.arg(mop_type)

  if (!dir.exists(proj_env_dir)) stop("Projection env directory not found at:\n  ", proj_env_dir)

  proj_files <- list.files(
    path       = proj_env_dir,
    pattern    = proj_pattern,
    full.names = TRUE,
    recursive  = FALSE
  )

  if (!length(proj_files)) stop("No projection env files found in:\n  ", proj_env_dir,
                                "\nwith pattern: ", proj_pattern)

  proj_files <- mixedsort(proj_files)
  cat("Found", length(proj_files), "projection env stacks.\n")

  for (proj_path in proj_files) {
    prefix <- tools::file_path_sans_ext(basename(proj_path))

    # Skip check now looks in the "basic" subfolder
    basic_file <- file.path(out_dirs$basic, paste0(prefix, "_MOP_basic.tif"))
    if (skip_if_done && file.exists(basic_file)) {
      cat("\n>>> Skipping", basename(proj_path), "because MOP_basic already exists.\n")
      next
    }

    run_mop_single(
      M_obj         = M_obj,
      proj_path     = proj_path,
      output_prefix = prefix,
      mop_type      = mop_type,
      overwrite     = overwrite,
      name_map      = name_map
    )

    # Extra safety cleanup at end of each loop iteration
    gc()
    terra::tmpFiles(remove = TRUE, current = TRUE, orphan = TRUE)
  }

  cat("\nAll MOP runs complete.\n")
}

###############################################################################
## Run batch MOP                                                              ##
###############################################################################

M_loaded <- load_calibration_M(
  use_matrix  = use_calib_matrix,
  matrix_rds  = load_matrix_rds,
  raster_path = calib_env_stack
)

run_mop_batch(
  M_obj        = M_loaded,
  proj_env_dir = proj_env_dir,
  proj_pattern = proj_pattern,
  mop_type     = mop_type,
  skip_if_done = skip_if_done,
  overwrite    = overwrite_rasters,
  name_map     = name_map
)


###############################################################################
## 4) Build GIFs after ALL MOP runs are complete                              ##
###############################################################################
# This will scan the output folders (basic/simple/distance/etc.) for the PNG
# previews created during the run, then write one GIF per year per output type.

if (isTRUE(make_gifs_after_mop)) {
  cat("\n--------------------------------------------------\n")
  cat("Building yearly GIFs from PNG previews...\n")

  make_all_mop_gifs(
    out_dirs                = out_dirs,
    fps                     = gif_fps,
    loop                    = gif_loop,
    overwrite               = gif_overwrite,
    include_detailed_layers = gif_include_detailed_layers,
    verbose                 = TRUE
  )

  cat("\nGIF creation step complete.\n")
}
