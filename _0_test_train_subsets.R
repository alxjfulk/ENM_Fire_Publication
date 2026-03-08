library(glmulti) #for model creation
library(dplyr)
#library(effects)
library(prism)# for laoding prism data
#library(sp)
#library(reshape2)
library(terra)
library(magick) # this is call to animate/read pngs
library(gifski) # to save the gif
#library(raster)
#library(rJava)
#library(rgdal)
#library(tictoc)
#library(sf)
#library(rgeos)
#library(geoNEON)
#install_github('NEONScience/NEON-geolocation/geoNEON', dependencies=TRUE)
# combinedraster <- rasterFromXYZ(test1)
# test1 <- data.frame(cbind(as.numeric(combineddata13$decimalLatitude),as.numeric(combineddata13$decimalLongitude),combineddata13$fireSeverity))
# combinedraster <- raster(test1)
# combinedraster <- raster(combineddata13)
# tickshape <- st_read(file.path("C:/Users/bigfo/Downloads/tickPlots/tickPlots/tickPlot.shp"))
# 
# 
# WGS84 <- sp::CRS("+proj=longlat +datum=WGS84 +ellps=WGS84 +towgs84=0,0,0")
# tickshape1 <- sp::spTransform(tickshape,"+proj=longlat +datum=NAD83 +no_defs")
# prism_tickshape <- mask(RStmean,tickshape)
# prism_tickshape <- crop(RStmean,tickshape)
# writeRaster(prism_tickshape, filename=names(prism_tickshape), bylayer = TRUE)
# plot(prism_tickshape)
# 
# tickshape <- readOGR("C:/Users/bigfo/Downloads/tickPlots/tickPlots/tickPlot.shp")
# tickshape1 <- sp::spTransform(tickshape,CRS("+proj=longlat +datum=NAD83 +no_defs"))
# tickshape$id <- "1"
# nwd <- gUnaryUnion(tickshape, id = NULL, checkValidity = NULL)
# cells_nona <- cellFromPolygon(RStmean,nwd)
# cellsids <- 1: ncell(RStmean)
# cell_na <- cellsids[-cells_nona[[1]]]
# RStmean[cell_na] <- NA
#"nlcdClass","elevation","totalSampledArea","fireSeverity","ppt","tmean","vpdmin","daysSinceLastBurn",
#"mean_slopeAspect","mean_slopeGradient","NDVI","countMammalSite","countBirdSite","soilMoisture","soilTemp","soilInCaClpH","organicCPercent"
####GLMULTI####
combineddata13 <- read.csv("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/NEONdata (1).csv")
# combineddata131 <- read.csv("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/NEONdata.csv")

#order by site, then date
combineddata13_ordered <- combineddata13[order(combineddata13$plotID,combineddata13$collectDate),]
#add column for fire presence
combineddata13_ordered$fire_pres <- combineddata13_ordered$daysSinceLastBurn
combineddata13_ordered$fire_pres[combineddata13_ordered$daysSinceLastBurn <= 30] <- 1 
combineddata13_ordered$fire_pres[combineddata13_ordered$daysSinceLastBurn > 30] <- 0
combineddata13_ordered["fire_pres"][is.na(combineddata13_ordered["fire_pres"])] <- 0
length(combineddata13_ordered$fire_pres[combineddata13_ordered$fire_pres == 1])
fire_obs <- combineddata13_ordered[combineddata13_ordered$fire_pres == 1,]
combineddata13_fireabs <- combineddata13_ordered[combineddata13_ordered$fire_pres == 0,]
#combineddata13_ordered$domain <- combineddata131$domain
# write.csv(combineddata13_ordered,"C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/NEONdata.csv")
#First, remove NAs in variables of interest and subset data to include only one observation per time point per location
#removedNAcombineddata <- combineddata13[!is.na(combineddata13$NDVI) & !is.na(combineddata13$ppt) & !is.na(combineddata13$tmean) & !is.na(combineddata13$vpdmin) & !is.na(combineddata13$soilMoisture),]
fire_obs1 <- fire_obs[!is.na(fire_obs$tdmean) & !is.na(fire_obs$ppt) & !is.na(fire_obs$tmean) & !is.na(fire_obs$vpdmin) & !is.na(fire_obs$tmax) & !is.na(fire_obs$tmin) & !is.na(fire_obs$vpdmax),]

removedNAcombineddata <- combineddata13_fireabs[!is.na(combineddata13_fireabs$tdmean) & !is.na(combineddata13_fireabs$ppt) & !is.na(combineddata13_fireabs$tmean) & !is.na(combineddata13_fireabs$vpdmin) & !is.na(combineddata13_fireabs$tmax) & !is.na(combineddata13_fireabs$tmin) & !is.na(combineddata13_fireabs$vpdmax),]

#pres_obs <- removedNAcombineddata[removedNAcombineddata$individualCount > 0,]
#create year column for easy distinct
library(lubridate)

yearfunction<-function(dataframe, datecolumn) {
  year(dataframe[,datecolumn])
}
monthfunction<-function(dataframe, datecolumn) {
  month(dataframe[,datecolumn])
}
#removedNAcombineddata$Year <- yearfunction(removedNAcombineddata, "collectDate")
fire_obs1$Month <- monthfunction(fire_obs1,"collectDate")
removedNAcombineddata$Month <- monthfunction(removedNAcombineddata, "collectDate")

#pres_obs_rm <- distinct(pres_obs, collectDate, plotID, .keep_all = TRUE)
#oneObsPerTimePerLoc <- distinct(removedNAcombineddata, collectDate, plotID, .keep_all = TRUE)
#convert to presence/absence data
fire_obs1$pres_abs <- ifelse(fire_obs1$individualCount > 0, 1, 0)
removedNAcombineddata$pres_abs <-  ifelse(removedNAcombineddata$individualCount > 0, 1, 0)

#remove all extra rows (will still contain pres and abs if occur at same plot during same year)
fireOneObsPerTimePerLoc <- distinct(fire_obs1, Month, plotID, pres_abs, .keep_all = TRUE)

oneObsPerTimePerLoc <- distinct(removedNAcombineddata, Month, plotID, pres_abs, .keep_all = TRUE)
#remove those absences that occur during the same year at the same plot as a presence
fireOneObsPerTimePerLoc <- data.frame(fireOneObsPerTimePerLoc %>% 
                                        group_by(plotID, Month) %>% 
                                        filter(pres_abs==max(pres_abs)))

oneObsPerTimePerLoc <- data.frame(oneObsPerTimePerLoc %>% 
                                    group_by(plotID, Month) %>% 
                                    filter(pres_abs==max(pres_abs)))
#write.csv(oneObsPerTimePerLoc,"C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/glmulti results/oneObs.csv")
#combine the two
oneObsPerTimePerLoc1 <- rbind(fireOneObsPerTimePerLoc,oneObsPerTimePerLoc)
#oneObsPerTimePerLocFire <- read.csv("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/NEON data (combined data)/oneobspertimeperloc_fire.csv")
# #convert to presence/absence data
# oneObsPerTimePerLoc$pres_abs <-  ifelse(oneObsPerTimePerLoc$individualCount > 0, 1, 0)
# Randomly select n observations from the dataset
trainingsubset <- oneObsPerTimePerLoc1 %>% sample_n(nrow(oneObsPerTimePerLoc1)/2)
#take those observations not included in teh training subset for testing
testingsubset <- anti_join(oneObsPerTimePerLoc,trainingsubset)