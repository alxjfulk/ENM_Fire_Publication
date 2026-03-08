library(biomod2)
library(terra)
library('tidyterra')
library(magick) # this is call to animate/read pngs
library(gifski) # to save the gif
library(ggtext)
#### Number of training & testing points (FOR TESTING CODE) ####
n_train <- 100
n_test  <-  50

# Helper to generate one data‐frame
make_dummy <- function(n){
  data.frame(
    decimalLongitude = runif(n, -100, -90),
    decimalLatitude  = runif(n,  30,  40),
    pres_abs         = sample(c(0,1), n, replace = TRUE),
    ppt              = runif(n,   0, 500),
    tmin             = runif(n, -10,  20),
    tmean            = runif(n,  -5,  25),
    tmax             = runif(n,   0,  35),
    tdmean           = runif(n, -10,  20),
    vpdmin           = runif(n,   0,   5),
    vpdmax           = runif(n,   0,  10),
    fire_pres        = factor(sample(c(0,1), n, replace = TRUE))
  )
}

trainingsubset  <- make_dummy(n_train)
testingsubset   <- make_dummy(n_test)

# Inspect
str(trainingsubset)
str(testingsubset)

#GBM WITH FIRE####
#BIOMOD_FormatingData requires several modifications to combineddata before use
resp.name <- "Amblyomma americanum" #species name
resp.var <- data.frame(cbind(trainingsubset$decimalLongitude,trainingsubset$decimalLatitude,trainingsubset$pres_abs)) #lon, lat, and pres/abs dataframe
names(resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
resp.var <- vect(resp.var, geom = c("decimalLongitude", "decimalLatitude")) #convert to spatial vector
expl.var <- data.frame(cbind(trainingsubset$ppt,trainingsubset$tmin,trainingsubset$tmean,trainingsubset$tmax,
                  trainingsubset$tdmean,trainingsubset$vpdmin,trainingsubset$vpdmax,trainingsubset$fire_pres)) #include explanatory variables in second dataframe
names(expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax","fire_pres")
expl.var$fire_pres <- as.factor(expl.var$fire_pres)

eval.resp.var <- data.frame(cbind(testingsubset$decimalLongitude,testingsubset$decimalLatitude,testingsubset$pres_abs)) #do the same for testing data
names(eval.resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
eval.resp.var <- vect(eval.resp.var, geom = c("decimalLongitude", "decimalLatitude"))
eval.expl.var <- data.frame(cbind(testingsubset$ppt,testingsubset$tmin,testingsubset$tmean,testingsubset$tmax,
                                  testingsubset$tdmean,testingsubset$vpdmin,testingsubset$vpdmax,testingsubset$fire_pres))
names(eval.expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax","fire_pres")
eval.expl.var$fire_pres <- as.factor(eval.expl.var$fire_pres)

biomod_data <- BIOMOD_FormatingData(resp.name = resp.name, resp.var = resp.var, 
                                    expl.var = expl.var, eval.resp.var = eval.resp.var,
                                    eval.expl.var = eval.expl.var) #format data for modeling
plot(biomod_data)

####SUBSECTION 2: models####
#make sure biomod data has fire as a factor for both training and testing data!!!!!!!
gbm.bio <- BIOMOD_Modeling(biomod_data, models = c("GBM"), CV.perc = 1)# CV.perc = 1 allows all data in the training and testing subsets to be used for calibration. 
gbm.bio1 <- BIOMOD_LoadModels(gbm.bio)
var_import_gbm <- get_variables_importance(gbm.bio)
check <- get_evaluations(gbm.bio)


# Paths
input_dir <- "D:/Dropbox/Tick_ENM_PRISM/8 day averages/high_res_fire/"
output_dir <- "D:/Dropbox/biomd_gbm/Amblyomma.americanum/"
gif_dir <- file.path(output_dir, "gifs")

# List PRISM+fire raster files
tif_files <- list.files(input_dir, pattern = "^PRISM_Fire_HighRes_\\d{8}-\\d{8}\\.tif$", full.names = TRUE)

# Function to extract YYYY from start date in filename
get_year <- function(fname) {
  dates <- gsub("^PRISM_Fire_HighRes_|\\.tif$", "", basename(fname))
  substr(dates, 1, 4)
}

# Function to get label like "20140101-20140109"
get_date_label <- function(fname) {
  gsub("^PRISM_Fire_HighRes_|\\.tif$", "", basename(fname))
}

# ==== Projection Loop ====
for (tif_file in tif_files) {
  date_label <- get_date_label(tif_file)
  
  # Load 8-day stack
  PRISMDataStack <- rast(tif_file)
  names(PRISMDataStack) <- c("fire_pres", "tmean", "tmin", "tmax", "vpdmin", "vpdmax", "ppt", "tdmean")
  PRISMDataStack$fire_pres <- 
    ifel(PRISMDataStack$fire_pres %in% c(7,8,9), 1, 0)
  # Run model projection
  BIOMOD_Projection(
    gbm.bio,
    proj.name = date_label,
    new.env = PRISMDataStack,
    metric.binary = "ROC"
  )
}

# ==== Plotting + GIF Loop ====
for (year in 2014:2022) {
  year_dir <- file.path(gif_dir, as.character(year))
  dir.create(year_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Match projected rasters for this year
  pattern <- paste0("proj_", year, "[0-9]{4}-[0-9]{8}_Amblyomma\\.americanum\\.tif$")
  proj_files <- list.files(
    path = file.path(output_dir, "Amblyomma.americanum"),
    pattern = pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  
  png_paths <- c()
  
  for (proj_file in proj_files) {
    date_label <- get_date_label(proj_file)
    modelprediction <- rast(proj_file) / 1000  # Scale values
    
    # Save PNG
    png_path <- file.path(year_dir, paste0(date_label, ".png"))
    png(png_path, width = 1600, height = 1400, res = 120)
    plot(modelprediction, main = date_label, range = c(0,1))
    dev.off()
    
    png_paths <- c(png_paths, png_path)
  }
  
  # Create animated GIF
  if (length(png_paths) > 0) {
    gif <- image_read(png_paths)
    image_write_gif(gif, path = file.path(year_dir, paste0(year, ".gif")), delay = 0.5)
  }
}


#GBM WO FIRE####
#BIOMOD_FormatingData requires several modifications to combineddata before use
resp.name <- "Amblyomma americanum" #species name
resp.var <- data.frame(cbind(trainingsubset$decimalLongitude,trainingsubset$decimalLatitude,trainingsubset$pres_abs)) #lon, lat, and pres/abs dataframe
names(resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
resp.var <- vect(resp.var, geom = c("decimalLongitude", "decimalLatitude")) #convert to spatial vector
expl.var <- data.frame(cbind(trainingsubset$ppt,trainingsubset$tmin,trainingsubset$tmean,trainingsubset$tmax,
                             trainingsubset$tdmean,trainingsubset$vpdmin,trainingsubset$vpdmax)) #include explanatory variables in second dataframe
names(expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax")

eval.resp.var <- data.frame(cbind(testingsubset$decimalLongitude,testingsubset$decimalLatitude,testingsubset$pres_abs)) #do the same for testing data
names(eval.resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
eval.resp.var <- vect(eval.resp.var, geom = c("decimalLongitude", "decimalLatitude"))
eval.expl.var <- data.frame(cbind(testingsubset$ppt,testingsubset$tmin,testingsubset$tmean,testingsubset$tmax,
                                  testingsubset$tdmean,testingsubset$vpdmin,testingsubset$vpdmax))
names(eval.expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax")

biomod_data <- BIOMOD_FormatingData(resp.name = resp.name, resp.var = resp.var, 
                                    expl.var = expl.var, eval.resp.var = eval.resp.var,
                                    eval.expl.var = eval.expl.var) #format data for modeling
gbm.bio <- BIOMOD_Modeling(biomod_data, models = c("GBM"), CV.perc = 1)# CV.perc = 1 allows all data in the training and testing subsets to be used for calibration. 
gbm.bio1 <- BIOMOD_LoadModels(gbm.bio)
var_import_gbm <- get_variables_importance(gbm.bio)
check <- get_evaluations(gbm.bio)


# Paths
input_dir <- "D:/Dropbox/Tick_ENM_PRISM/8 day averages/high_res/"
output_dir <- "D:/Dropbox/biomd_gbm/Amblyomma.americanum_NF/"
gif_dir <- file.path(output_dir, "gifs")

# List PRISM+fire raster files
tif_files <- list.files(input_dir, pattern = "^PRISM_HighRes_\\d{8}-\\d{8}\\.tif$", full.names = TRUE)

# Function to extract YYYY from start date in filename
get_year <- function(fname) {
  dates <- gsub("^PRISM_HighRes_|\\.tif$", "", basename(fname))
  substr(dates, 1, 4)
}

# Function to get label like "20140101-20140109"
get_date_label <- function(fname) {
  gsub("^PRISM_HighRes_|\\.tif$", "", basename(fname))
}

# ==== Projection Loop ====
for (tif_file in tif_files) {
  date_label <- get_date_label(tif_file)
  
  # Load 8-day stack
  PRISMDataStack <- rast(tif_file)
  names(PRISMDataStack) <- c("tmean", "tmin", "tmax", "vpdmin", "vpdmax", "ppt", "tdmean")
  
  # Run model projection
  BIOMOD_Projection(
    gbm.bio,
    proj.name = date_label,
    new.env = PRISMDataStack,
    metric.binary = "ROC"
  )
}

# ==== Plotting + GIF Loop ====
for (year in 2014:2022) {
  year_dir <- file.path(gif_dir, as.character(year))
  dir.create(year_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Match projected rasters for this year
  pattern <- paste0("proj_", year, "[0-9]{4}-[0-9]{8}_Amblyomma\\.americanum\\.tif$")
  proj_files <- list.files(
    path = file.path(output_dir, "Amblyomma.americanum"),
    pattern = pattern,
    full.names = TRUE
  )
  
  png_paths <- c()
  
  for (proj_file in proj_files) {
    date_label <- get_date_label(proj_file)
    modelprediction <- rast(proj_file) / 1000  # Scale values
    
    # Save PNG
    png_path <- file.path(year_dir, paste0(date_label, ".png"))
    png(png_path, width = 1600, height = 1400, res = 120)
    plot(modelprediction, main = date_label, range = c(0,1))
    dev.off()
    
    png_paths <- c(png_paths, png_path)
  }
  
  # Create animated GIF
  if (length(png_paths) > 0) {
    gif <- image_read(png_paths)
    image_write_gif(gif, path = file.path(year_dir, paste0(year, ".gif")), delay = 0.5)
  }
}































































































































# #load data for projecting
# PRISMDataStack <- rast(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM and Fire high res/",
#                               years14_22[[i]],"/",monthIndex[[06]],".tif"))
# BIOMOD_Projection(gam.bio,proj.name = "Jun2014",new.env = PRISMDataStack, metric.binary = "ROC")#provide the model, a name, and new data for projections
  
yearIndex <- c(01,02,03,04,05,06,07,08,09)
yearIndex0 <- c(00,01,02,03,04,05,06,07,08)
monthIndex <- c("01","02","03","04","05","06","07","08","09","10","11","12")
years14_22 <- c("2014","2015","2016","2017","2018","2019","2020","2021","2022")
monthsjan_dec <- c("jan","feb","mar","apr","may","jun","jul","aug","sep","oct","nov","dec")
titles <- c("January, ", "February, ", "March, ",
            "April, ", "May, ", "June, ", "July, ",
            "August, ", "September, ", "October, ",
            "November, ", "December, ")


for (i in yearIndex) {
  for (j in as.numeric(monthIndex)){
    PRISMDataStack <- rast(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM and Fire high res/",
                                  years14_22[[i]],"/",monthIndex[[j]],".tif"))
    BIOMOD_Projection(gam.bio,proj.name = paste0(monthIndex[[j]],years14_22[[i]]),new.env = PRISMDataStack, metric.binary = "ROC")#provide the model, a name, and new data for projections
  }
}


for (i in yearIndex) {
  for (j in as.numeric(monthIndex)){
    #set wd to location where files should be saved    
    setwd(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]]))  
    #load raster
    modelprediction <- rast(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/Amblyomma.americanum/","proj_",monthIndex[[j]],years14_22[[i]],"/",
                                   "proj_",monthIndex[[j]],years14_22[[i]],"_Amblyomma.americanum.tif"))
    #divide by 1000 to convert to percentage
    modelprediction <- modelprediction/1000
    #construct title for png plot
    titles1 <- c(paste0(titles[[j]], years14_22[[i]]))
    #create png and save to working directory
    png(paste(monthIndex[[j]], ".png", sep = ""), width=1600, height=1400, res=120)
    plot(modelprediction, main = titles1[[1]], range = c(0,1))
    dev.off()
  }
  #read pngs for one year after all pngs have been created for that year
  tats.Fl <- image_read(list.files(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]]),
                                   pattern = ".png",
                                   full.names = TRUE)); 
  #save gif to working directory
  image_write_gif(image = tats.Fl, 
                  path = paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]],"/",years14_22[[i]],".gif"), delay = 2); # write and save GIF of appended
}







#GBM WO FIRE####
#BIOMOD_FormatingData requires several modifications to combineddata before use
resp.name <- "Amblyomma americanum" #species name
resp.var <- data.frame(cbind(trainingsubset$decimalLongitude,trainingsubset$decimalLatitude,trainingsubset$pres_abs)) #lon, lat, and pres/abs dataframe
names(resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
resp.var <- vect(resp.var, geom = c("decimalLongitude", "decimalLatitude")) #convert to spatial vector
expl.var <- data.frame(cbind(trainingsubset$ppt,trainingsubset$tmin,trainingsubset$tmean,trainingsubset$tmax,
                             trainingsubset$tdmean,trainingsubset$vpdmin,trainingsubset$vpdmax)) #include explanatory variables in second dataframe
names(expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax")

eval.resp.var <- data.frame(cbind(testingsubset$decimalLongitude,testingsubset$decimalLatitude,testingsubset$pres_abs)) #do the same for testing data
names(eval.resp.var) <- c("decimalLongitude", "decimalLatitude", "pres_abs")
eval.resp.var <- vect(eval.resp.var, geom = c("decimalLongitude", "decimalLatitude"))
eval.expl.var <- data.frame(cbind(testingsubset$ppt,testingsubset$tmin,testingsubset$tmean,testingsubset$tmax,
                                  testingsubset$tdmean,testingsubset$vpdmin,testingsubset$vpdmax))
names(eval.expl.var) <- c("ppt","tmin","tmean","tmax","tdmean","vpdmin","vpdmax")

biomod_data <- BIOMOD_FormatingData(resp.name = resp.name, resp.var = resp.var, 
                                    expl.var = expl.var, eval.resp.var = eval.resp.var,
                                    eval.expl.var = eval.expl.var) #format data for modeling
plot(biomod_data)
####SUBSECTION 1: modeling options####
#here is an example of all of the options available for GAM via the mgcv package
list( algo = 'GAM_mgcv',
      type = 's_smoother',#you have several options for the type of smooth used. The usual is s_smoother, but tensor products (useful for interactions) and others can be sued as well
      k = -1, #number of basis dimensions to use, -1 means default (25 I think). Note that increasing the basis dimension and dramatically increase computation time, especially if interactions are included
      interaction.level = 0, #I'm not sure what interaction level you need to include full intereactions, but note that this can greatly expand the number of models explored (and thus computation time)
      myFormula = NULL,#this will be generated automatically, but can be included here if you have a specific model in mind
      family = binomial(link = 'logit'), #the default family is good for binary classification (pres/abs)
      method = 'GCV.Cp', #generalized cross validation
      optimizer = c('outer','newton'),
      select = TRUE, #essentailly allows for term selection in the model (non sig terms are almost zero)
      knots = NULL, #you can set where/how often knots appear
      paraPen = NULL, #I have never touched any of the subsequent controls, change them at your own risk!
      control = list(nthreads = 1, ncv.threads = 1, irls.reg = 0, epsilon = 1e-07
                     , maxit = 200, trace = FALSE, mgcv.tol = 1e-07, mgcv.half = 15, rank.tol = 1.49011611938477e-08
                     , nlm = list(ndigit=7, gradtol=1e-06, stepmax=2, steptol=1e-04, iterlim=200, check.analyticals=0)
                     , optim = list(factr=1e+07)
                     , newton = list(conv.tol=1e-06, maxNstep=5, maxSstep=2, maxHalf=30, use.svd=0)
                     , idLinksBases = TRUE, scalePenalty = TRUE, efs.lspmax = 15, efs.tol = 0.1, keepData = FALSE
                     , scale.est = fletcher, edge.correct = FALSE) )
#here is where you can edit options for each type of model that you are able to include in this package
#note that I removed a few that I wasnt using that also caused some trouble
#use bm_DefaultModelingOptions() to see all default model options
BIOMOD_ModelingOptions(GLM = list( type = 'quadratic',
                                   interaction.level = 0,
                                   myFormula = NULL,
                                   test = 'AIC',
                                   family = binomial(link = 'logit'),
                                   mustart = 0.5,
                                   control = glm.control(epsilon = 1e-08, maxit = 50, trace = FALSE) ),
                       
                       
                       GBM = list( distribution = 'bernoulli',
                                   n.trees = 2500,
                                   interaction.depth = 7,
                                   n.minobsinnode = 5,
                                   shrinkage = 0.001,
                                   bag.fraction = 0.5,
                                   train.fraction = 1,
                                   cv.folds = 3,
                                   keep.data = FALSE,
                                   verbose = FALSE,
                                   perf.method = 'cv',
                                   n.cores = 1),
                       
                       GAM = list( algo = 'GAM_mgcv',
                                   type = 's_smoother', 
                                   k = -1,
                                   interaction.level = 2, #changed from 0 to 2
                                   myFormula = NULL,
                                   family = binomial(link = 'logit'),
                                   method = 'GCV.Cp', 
                                   optimizer = c('outer','newton'),
                                   select = TRUE, #changed from F to T
                                   knots = NULL,
                                   paraPen = NULL,
                                   control = list(nthreads = 1, ncv.threads = 1, irls.reg = 0, epsilon = 1e-07
                                                  , maxit = 15000, trace = FALSE, mgcv.tol = 1e-07, mgcv.half = 15, rank.tol = 1.49011611938477e-08
                                                  , nlm = list(ndigit=7, gradtol=1e-06, stepmax=2, steptol=1e-04, iterlim=15000, check.analyticals=0)
                                                  , optim = list(factr=1e+07)
                                                  , newton = list(conv.tol=1e-06, maxNstep=5, maxSstep=2, maxHalf=30, use.svd=0)
                                                  , idLinksBases = TRUE, scalePenalty = TRUE, efs.lspmax = 15, efs.tol = 0.1, keepData = FALSE
                                                  ,edge.correct = FALSE) ),
                       
                       
                       CTA = list( method = 'class',
                                   parms = 'default',
                                   cost = NULL,
                                   control = list(xval = 5, minbucket = 5, minsplit = 5, cp = 0.001, maxdepth = 25) ),
                       
                       
                       ANN = list( NbCV = 5,
                                   size = NULL,
                                   decay = NULL,
                                   rang = 0.1,
                                   maxit = 200),
                       
                       SRE = list( quant = 0.025),
                       
                       FDA = list( method = 'mars',
                                   add_args = NULL),
                       
                       MARS = list( type = 'simple',
                                    interaction.level = 0,
                                    myFormula = NULL,
                                    nk = NULL,
                                    penalty = 2,
                                    thresh = 0.001,
                                    nprune = NULL,
                                    pmethod = 'backward'),
                       
                       RF = list( do.classif = TRUE,
                                  ntree = 500,
                                  mtry = 'default',
                                  sampsize = NULL,
                                  nodesize = 5,
                                  maxnodes = NULL),
                       
                       MAXENT = list( path_to_maxent.jar = 'C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/gam results/gifs/2014', 
                                      memory_allocated = 512,
                                      initial_heap_size = NULL,
                                      maximum_heap_size = NULL,
                                      background_data_dir = 'default',
                                      maximumbackground = 'default',
                                      maximumiterations = 200,
                                      visible = FALSE,
                                      linear = TRUE,
                                      quadratic = TRUE,
                                      product = TRUE,
                                      threshold = TRUE,
                                      hinge = TRUE,
                                      lq2lqptthreshold = 80,
                                      l2lqthreshold = 10,
                                      hingethreshold = 15,
                                      beta_threshold = -1,
                                      beta_categorical = -1,
                                      beta_lqp = -1,
                                      beta_hinge = -1,
                                      betamultiplier = 1,
                                      defaultprevalence = 0.5))

####SUBSECTION 2: models####
#make sure biomod data has fire as a factor for both training and testing data!!!!!!!
gam.bio <- BIOMOD_Modeling(biomod_data, models = c("GBM"), CV.perc = 1)
results1 <- get_predictions(gam.bio)#get predicted values for training data
results12 <- get_predictions(gam.bio, evaluation = T)#get predicted values for testing data
results2 <- get_evaluations(gam.bio)#get formal evaluation metrics (e.g. ROC)
results3 <- get_formal_data(gam.bio)#get data that was used for model training
predictions <- cbind(data.frame(results3@data.species),data.frame(results1$pred))
predictions_pres <- predictions[predictions$results3.data.species==1,]
# #load data for projecting
# PRISMDataStack <- rast(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM and Fire high res/",
#                               years14_22[[i]],"/",monthIndex[[06]],".tif"))
# BIOMOD_Projection(gam.bio,proj.name = "Jun2014",new.env = PRISMDataStack, metric.binary = "ROC")#provide the model, a name, and new data for projections

yearIndex <- c(01,02,03,04,05,06,07,08,09)
yearIndex0 <- c(00,01,02,03,04,05,06,07,08)
monthIndex <- c("01","02","03","04","05","06","07","08","09","10","11","12")
years14_22 <- c("2014","2015","2016","2017","2018","2019","2020","2021","2022")
monthsjan_dec <- c("jan","feb","mar","apr","may","jun","jul","aug","sep","oct","nov","dec")
titles <- c("January, ", "February, ", "March, ",
            "April, ", "May, ", "June, ", "July, ",
            "August, ", "September, ", "October, ",
            "November, ", "December, ")
library(prism)

for (i in yearIndex) {
  for (j in as.numeric(monthIndex)){
    #load prism data for the months/years of interest  
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MeanTemperature")
    RStmean <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MinTemperature")
    RStmin <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MaxTemperature")
    RStmax <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MinVPD")
    RSvpdmin <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MaxVPD")
    RSvpdmax <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/Precipitation")
    RSppt <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    prism_set_dl_dir("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/PRISM Data/monthly/MeanDewpointTemp")
    RStdmean <- pd_stack(prism_archive_ls()[[(06 + as.numeric(monthIndex[[j]]) + yearIndex0[[i]]*12)]])
    #stack raster data into one object
    RStmin <- rast(RStmin)
    RStmean <- rast(RStmean)
    RStmax <- rast(RStmax)
    RSvpdmin <- rast(RSvpdmin)
    RSvpdmax <- rast(RSvpdmax)
    RSppt <- rast(RSppt)
    RStdmean <- rast(RStdmean)
    PRISMDataStack <- c(RStmin,RStmean,RStmax,RSvpdmin,RSvpdmax,RSppt,RStdmean)
    names(PRISMDataStack) <- c("tmin","tmean","tmax","vpdmin","vpdmax","ppt","tdmean")
    
    BIOMOD_Projection(gam.bio,proj.name = paste0(monthIndex[[j]],years14_22[[i]]),new.env = PRISMDataStack, metric.binary = "ROC")#provide the model, a name, and new data for projections
  }
}


for (i in yearIndex) {
  for (j in as.numeric(monthIndex)){
    #set wd to location where files should be saved    
    setwd(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]]))  
    #load raster
    modelprediction <- rast(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/Amblyomma.americanum/","proj_",monthIndex[[j]],years14_22[[i]],"/",
                                   "proj_",monthIndex[[j]],years14_22[[i]],"_Amblyomma.americanum.tif"))
    #divide by 1000 to convert to percentage
    modelprediction <- modelprediction/1000
    #construct title for png plot
    titles1 <- c(paste0(titles[[j]], years14_22[[i]]))
    #create png and save to working directory
    png(paste(monthIndex[[j]], ".png", sep = ""), width=1600, height=1400, res=120)
    plot(modelprediction, main = titles1[[1]], range = c(0,1))
    dev.off()
  }
  #read pngs for one year after all pngs have been created for that year
  tats.Fl <- image_read(list.files(paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]]),
                                   pattern = ".png",
                                   full.names = TRUE)); 
  #save gif to working directory
  image_write_gif(image = tats.Fl, 
                  path = paste0("C:/Users/bigfo/OneDrive/Desktop/ENM Tutorial/ENM A Americanum NEON/TimeSpecific/biomod_gbm/gifs/",years14_22[[i]],"/",years14_22[[i]],".gif"), delay = 2); # write and save GIF of appended
}
