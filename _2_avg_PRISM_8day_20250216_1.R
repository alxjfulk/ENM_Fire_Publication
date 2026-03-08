library(terra)
library(lubridate)

# Define the variadic function.
process_prism_dirs <- function(modis_dir, output_base_dir, ...) {
  # Combine all provided PRISM directories into a vector.
  prism_dirs <- unlist(list(...))
  
  for (prism_dir in prism_dirs) {
    
    # Dynamically extract the last folder name (e.g., "MaxTemp")
    current_prism_folder <- basename(prism_dir)
    cat("Processing PRISM directory:", prism_dir, "\n")
    
    # Dynamically set the download directory using the current folder name.
    # (Assuming prism_set_dl_dir is defined in your environment.)
    prism_set_dl_dir(file.path("C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM", current_prism_folder))
    
    # List all subfolders within the current PRISM directory.
    prism_folders <- list.dirs(prism_dir, full.names = FALSE, recursive = FALSE)
    
    # Extract 8-digit dates from the folder names.
    prism_doy_list <- sapply(prism_folders, function(folder) {
      match <- regmatches(folder, regexpr("\\d{8}", folder))
      if (length(match) > 0) {
        return(match)
      } else {
        return(NA)
      }
    })
    
    # Convert the extracted strings into Date objects.
    prism_doy_list <- ymd(parse_date_time(prism_doy_list, "Ymd"))
    
    # Remove entries that could not be parsed.
    valid_indices <- !is.na(prism_doy_list)
    prism_folders <- prism_folders[valid_indices]
    prism_doy_list <- prism_doy_list[valid_indices]
    
    # Process MODIS files (assumed common for all PRISM dirs).
    modis_files <- list.files(modis_dir, pattern = "MOD14A2.*doy\\d{7}", full.names = FALSE)
    
    modis_doy_list <- na.omit(sapply(modis_files, function(file) {
      match <- regmatches(file, regexpr("\\d{7}", file))
      if (length(match) > 0) {
        year_doy <- gsub("doy", "", match)
        return(year_doy)
      } else {
        return(NA)
      }
    }))
    
    # Prepend a base date ("2014001") to help with parsing and convert to Date objects.
    modis_doy_list <- ymd(parse_date_time(c("2014001", modis_doy_list), "Yj"))
    
    # Create a data frame with consecutive date ranges from the MODIS data.
    doy_ranges <- data.frame(doy_min = head(modis_doy_list, -1),
                             doy_max = tail(modis_doy_list, -1))
    
    # Optionally, set the working directory to the current PRISM directory.
    prism_set_dl_dir(prism_dir)
    
    # Loop through each DOY range.
    for (i in seq_len(nrow(doy_ranges))) {
      doy_min <- doy_ranges$doy_min[i]
      doy_max <- doy_ranges$doy_max[i]
      
      # Filter PRISM folders whose dates fall within the current range.
      selected_folders <- prism_folders[prism_doy_list >= doy_min & prism_doy_list < doy_max]
      
      # Clear previous rasters by reinitializing the list.
      rasters <- list()
      
      if (length(selected_folders) > 0) {
        # Loop through the selected folders and load the corresponding raster.
        for (j in seq_along(selected_folders)) {
          # Assume pd_stack() is your custom function that returns a file path or a SpatRaster.
          rasters[[j]] <- rast(pd_stack(selected_folders[[j]]))
        }
        
        # Combine the list of SpatRaster objects into a single SpatRaster.
        # do.call() expands the list into individual arguments for c().
        spat_raster_stack <- do.call(c, rasters)
        
        # Compute the mean raster (pixel-wise across the stacked layers).
        mean_raster <- mean(spat_raster_stack)
        
        # Construct an output filename that includes the date range.
        output_filename <- sprintf("PRISM_Average_DOY%s-%s.tif", 
                                   format(doy_min, "%Y%m%d"), 
                                   format(doy_max, "%Y%m%d"))
        
        # Construct the output path dynamically using the current PRISM folder.
        output_path <- file.path(output_base_dir, "8 day averages", current_prism_folder, output_filename)
        
        # Write the mean raster to disk.
        writeRaster(mean_raster, filename = output_path, overwrite = TRUE)
        
        print(paste("Processed", prism_dir, "PRISM data for DOY", 
                    format(doy_min, "%Y%m%d"), "to", format(doy_max, "%Y%m%d")))
      } else {
        print(paste("No PRISM data found in", prism_dir, "for DOY", 
                    format(doy_min, "%Y%m%d"), "to", format(doy_max, "%Y%m%d")))
      }
    }
  }
}

# Example call to the function:
process_prism_dirs(
  modis_dir = "C:\\Users\\a426f262\\OneDrive - University of Kansas\\Desktop\\Tick ENM MS 2025\\MODIS Fire data raw\\MODIS Fire data raw",
  output_base_dir = "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MaxTemp",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MinTemp",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MeanTemp",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MDT",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MaxVPD",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\MinVPD",
  "C:\\Users\\a426f262\\Dropbox\\Tick_ENM_PRISM\\Precip"
)
