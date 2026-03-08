# master_script.R
library(callr)
library(terra)
library(lubridate)

terraOptions(tempdir = "C:/Users/a426f262/Dropbox/temp")
# Define base directories (update these paths accordingly)
prism_base_dir   <- "C:/Users/a426f262/Dropbox/Tick_ENM_PRISM/8 day averages"
fire_data_dir    <- "C:/Users/a426f262/OneDrive - University of Kansas/Desktop/Tick ENM MS 2025/MODIS Fire data raw/MODIS Fire data raw"
output_dir       <- "C:/Users/a426f262/Dropbox/Tick_ENM_PRISM/8 day averages/High_res"
output_dir_fire  <- "C:/Users/a426f262/Dropbox/Tick_ENM_PRISM/8 day averages/High_res_fire"

# List the variable folders for PRISM (ensure these names match your folder structure)
variable_folders <- c("MeanTemp", "MinTemp", "MaxTemp", "MinVPD", "MaxVPD", "Precip", "MDT")

# Use one folder to list 8-day files
example_folder <- file.path(prism_base_dir, variable_folders[1])
files_list <- list.files(example_folder, pattern = "PRISM_Average_DOY.*\\.tif$", full.names = FALSE)

if(length(files_list) == 0){
  stop("No PRISM files found in ", example_folder)
}

# Define batch size (adjust as needed)
batch_size <- 5
n_files <- length(files_list)

# Loop over batches and process each batch in a new R process
for(batch_start in seq(1, n_files, by = batch_size)) {
  batch_end <- min(batch_start + batch_size - 1, n_files)
  current_batch <- files_list[batch_start:batch_end]
  
  cat("Processing batch", batch_start, "to", batch_end, "\n")
  
  # Use callr to run the batch_processing function in a new R session.
  callr::r(function(batch_files, prism_base_dir, fire_data_dir, output_dir,
                    output_dir_fire, variable_folders) {
    library(terra)
    library(lubridate)
    
    for(file_name in batch_files) {
      # Extract dates from file name (assumed format: PRISM_Average_DOYyyyymmdd-yyyyMMdd.tif)
      date_range <- unlist(regmatches(file_name, gregexpr("\\d{8}", file_name)))
      if(length(date_range) != 2) {
        cat("Skipping file (date not parsed):", file_name, "\n")
        next
      }
      start_date <- ymd(date_range[1])
      end_date   <- ymd(date_range[2])
      
      # Build fire file name using the end_date
      fire_doy <- sprintf("%4d%03d", year(end_date), yday(end_date))
      fire_file_name <- sprintf("MOD14A2.061_FireMask_doy%s_aid0001.tif", fire_doy)
      fire_file <- file.path(fire_data_dir, fire_file_name)
      
      if(!file.exists(fire_file)) {
        cat("Fire raster file not found for", fire_file, "\n")
        next
      }
      firerast <- rast(fire_file)
      
      # Load PRISM files for each variable
      raster_list <- list()
      for(var in variable_folders) {
        file_path <- file.path(prism_base_dir, var, file_name)
        if(file.exists(file_path)) {
          raster_list[[var]] <- rast(file_path)
        } else {
          cat("File not found for", var, ":", file_path, "\n")
        }
      }
      
      # Resample each PRISM raster to match the fire raster resolution
      for(var in names(raster_list)) {
        raster_list[[var]] <- terra::resample(raster_list[[var]], firerast)
      }
      
      # Combine the PRISM rasters and the fire raster into stacks
      PRISMDataStack <- rast(raster_list)
      PRISMFireDataStack <- c(firerast, rast(raster_list))
      names(PRISMDataStack) <- names(raster_list)
      names(PRISMFireDataStack) <- c("fire_pres", names(raster_list))
      
      # Create output file names that include the 8-day period dates
      output_file <- file.path(output_dir, sprintf("PRISM_HighRes_%s-%s.tif", 
                                                   format(start_date, "%Y%m%d"), 
                                                   format(end_date, "%Y%m%d")))
      output_fire_file <- file.path(output_dir_fire, sprintf("PRISM_Fire_HighRes_%s-%s.tif", 
                                                             format(start_date, "%Y%m%d"), 
                                                             format(end_date, "%Y%m%d")))
      
      # Write the raster stacks to disk
      writeRaster(PRISMDataStack, filename = output_file, overwrite = TRUE)
      writeRaster(PRISMFireDataStack, filename = output_fire_file, overwrite = TRUE)
      
      cat("Processed 8-day period", format(start_date, "%Y%m%d"), "to",
          format(end_date, "%Y%m%d"), "\n")
      
      # Remove objects and run garbage collection
      rm(PRISMDataStack, PRISMFireDataStack, raster_list, firerast)
      gc()
    }
    
  }, args = list(batch_files = current_batch,
                 prism_base_dir = prism_base_dir,
                 fire_data_dir = fire_data_dir,
                 output_dir = output_dir,
                 output_dir_fire = output_dir_fire,
                 variable_folders = variable_folders))
  
  # Optionally, print a message after each batch has finished.
  cat("Finished batch", batch_start, "to", batch_end, "\n")
}
