library(terra)
library(magick)
library(gifski)
library(glmulti)

# Directories
prism_dir <- "D:/Dropbox/Tick_ENM_PRISM/8 day averages/high_res_fire/"
output_dir <- "D:/Dropbox/glmulti/Amblyomma.americanum/"
gif_dir <- file.path(output_dir, "gifs")

bestmodel1 <- glm(pres_abs ~ 1 + ppt + vpdmax + tmin + vpdmin:tmean + tmax:ppt + 
                    tmax:tmean + tdmean:vpdmin + vpdmax:ppt + fire_pres, data = trainingsubset, family = binomial(link = "logit"))
summary(bestmodel1)
#save model for calculating omission thresholds
saveRDS(bestmodel1,"C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/glmulti/glmulti/Amblyomma.americanum/fire_glm.rds")

# List only valid 8-day PRISM raster files and sort chronologically
prism_files <- list.files(prism_dir, pattern = "^PRISM_Fire_HighRes_\\d{8}-\\d{8}\\.tif$", full.names = TRUE)
prism_files <- prism_files[order(sub(".*_(\\d{8})-\\d{8}\\.tif$", "\\1", basename(prism_files)))]
years <- unique(sub(".*_(\\d{4}).*", "\\1", basename(prism_files)))

for (year in years) {
  message("Processing year: ", year)
  year_files <- prism_files[grepl(year, prism_files)]
  png_paths <- c()
  
  for (file_path in year_files) {
    file_name <- basename(file_path)
    date_range <- sub("PRISM_Fire_HighRes_(\\d{8}-\\d{8})\\.tif", "\\1", file_name)
    
    # Load and rename layers
    r_stack <- rast(file_path)
    names(r_stack) <- c("fire_pres", "tmean", "tmin", "tmax", "vpdmin", "vpdmax", "ppt", "tdmean")
    r_stack$fire_pres <- 
      ifel(r_stack$fire_pres %in% c(7,8,9), 1, 0)
    # Predict
    prediction <- predict(r_stack, model = bestmodel1, type = "response")
    
    # Output paths
    year_out_dir <- file.path(output_dir, year)
    year_gif_dir <- file.path(gif_dir, year)
    dir.create(year_out_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(year_gif_dir, recursive = TRUE, showWarnings = FALSE)
    
    tif_out <- file.path(year_out_dir, paste0(date_range, ".tif"))
    png_out <- file.path(year_gif_dir, paste0(date_range, ".png"))
    
    # Save outputs
    writeRaster(prediction, tif_out, overwrite = TRUE)
    png(png_out, width = 1600, height = 1400, res = 120)
    plot(prediction, main = paste("Prediction", date_range), range = c(0, 1))
    dev.off()
    
    png_paths <- c(png_paths, png_out)
  }
  
  # Generate GIF
  gif_path <- file.path(gif_dir, year, paste0(year, ".gif"))
  image_write_gif(image_read(png_paths), path = gif_path, delay = 0.5)
}




#glmulti no fire

prism_dir <- "D:/Dropbox/Tick_ENM_PRISM/8 day averages/high_res/"
output_dir <- "D:/Dropbox/glmulti_NF/Amblyomma.americanum/"
gif_dir <- file.path(output_dir, "gifs")

bestmodel1 <- glm(pres_abs ~ 1 + ppt + vpdmax + tmin + vpdmin:tmean + tmax:ppt + 
                    tmax:tmean + tdmean:vpdmin + vpdmax:ppt, data = trainingsubset, family = binomial(link = "logit"))
summary(bestmodel1)
#save model for calculating omission thresholds
saveRDS(bestmodel1,"C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/glmulti_NF/glmulti_NF/Amblyomma.americanum/NF_glm.rds")

# List only valid 8-day PRISM raster files and sort chronologically
prism_files <- list.files(prism_dir, pattern = "^PRISM_HighRes_\\d{8}-\\d{8}\\.tif$", full.names = TRUE)
prism_files <- prism_files[order(sub(".*_(\\d{8})-\\d{8}\\.tif$", "\\1", basename(prism_files)))]
years <- unique(sub(".*_(\\d{4}).*", "\\1", basename(prism_files)))

for (year in years) {
  message("Processing year: ", year)
  year_files <- prism_files[grepl(year, prism_files)]
  png_paths <- c()
  
  for (file_path in year_files) {
    file_name <- basename(file_path)
    date_range <- sub("PRISM_HighRes_(\\d{8}-\\d{8})\\.tif", "\\1", file_name)
    
    # Load and rename layers
    r_stack <- rast(file_path)
    names(r_stack) <- c("tmean", "tmin", "tmax", "vpdmin", "vpdmax", "ppt", "tdmean")
    
    # Predict
    prediction <- predict(r_stack, model = bestmodel1, type = "response")
    
    # Output paths
    year_out_dir <- file.path(output_dir, year)
    year_gif_dir <- file.path(gif_dir, year)
    dir.create(year_out_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(year_gif_dir, recursive = TRUE, showWarnings = FALSE)
    
    tif_out <- file.path(year_out_dir, paste0(date_range, ".tif"))
    png_out <- file.path(year_gif_dir, paste0(date_range, ".png"))
    
    # Save outputs
    writeRaster(prediction, tif_out, overwrite = TRUE)
    png(png_out, width = 1600, height = 1400, res = 120)
    plot(prediction, main = paste("Prediction", date_range), range = c(0, 1))
    dev.off()
    
    png_paths <- c(png_paths, png_out)
  }
  
  # Generate GIF
  gif_path <- file.path(gif_dir, year, paste0(year, ".gif"))
  image_write_gif(image_read(png_paths), path = gif_path, delay = 0.5)
}

