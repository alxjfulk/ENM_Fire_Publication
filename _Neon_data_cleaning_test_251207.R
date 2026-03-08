###############################################################################
# 1_NEON_ticks_minimal.R
#
# Purpose:
#   - Download and clean NEON tick data (DP1.10093.001) for 2014–2022
#   - Build presence/absence data for Amblyomma americanum
#   - Attach NEON site management & event reporting (DP1.10111.001) fire data
#   - Compute daysSinceLastBurn and a binary "recent fire" variable (30-day window)
#   - Produce a final dataset ready for ENM:
#       * one row per (plotID, collectDate)
#       * columns: coordinates, sampling area, NLCD, presence/absence, fire vars
#       * optional train/test split flag
#
# References:
#   - NEON tick data product: DP1.10093.001 (Ticks sampled using drag cloths) 
#   - NEON site management & event reporting: DP1.10111.001 
#   - Methods described in Section 2.1 of your manuscript (NEON ticks, fire, PA) 
###############################################################################

############################
# 0) LOAD PACKAGES
############################

# neonUtilities: download and stack NEON data via loadByProduct()
library(neonUtilities)

# dplyr: data manipulation (filter, mutate, group_by, summarize, joins)
library(dplyr)

# tidyr: separate_rows for NEON fire locationID (may list multiple plots)
library(tidyr)

# lubridate: robust date parsing and manipulation
library(lubridate)

# sf: spatial features (optional; used here only if you want quick maps later)
library(sf)

# terra: for eventual raster operations or saving vector geometries if desired
library(terra)

# ggplot2: optional quick plots/checks
library(ggplot2)

############################
# 1) USER SETTINGS
############################

# Species of interest
target_species <- "Amblyomma americanum"

# NEON time window for tick data (matches manuscript: 2014–2022)
start_year <- 2014L
end_year   <- 2022L

# Fire window for defining "recent fire" in daysSinceLastBurn
fire_window_days <- 30L

# Output paths (adjust base_dir as needed)
base_dir      <- "C:/path/to/your/project"  # <-- EDIT ME
output_dir    <- file.path(base_dir, "NEON_outputs")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# Final minimal dataset for ENM
final_csv     <- file.path(output_dir, "NEON_ticks_AA_PA_fire_minimal.csv")

# Whether to create a train/test split column (not required for ENM itself,
# but convenient if you want to reconstruct the NEON-only split)
add_train_test <- TRUE
train_fraction <- 0.5    # proportion of *non-fire* observations sent to training set

############################
# 2) DOWNLOAD NEON TICK DATA (DP1.10093.001)
############################

# Use neonUtilities::loadByProduct to download and stack tick data
#   dpID      = "DP1.10093.001" (ticks sampled using drag cloths) 
#   startdate = "YYYY-MM"
#   enddate   = "YYYY-MM"
# We use package = "basic" (default) to avoid huge extra tables.
tick_list <- loadByProduct(
  dpID       = "DP1.10093.001",
  site       = "all",                # all NEON sites (we'll filter later)
  startdate  = paste0(start_year, "-01"),
  enddate    = paste0(end_year, "-12"),
  package    = "basic",
  check.size = FALSE                 # you may set TRUE if you want an interactive size check
)

# The returned object is a named list of tables; we need taxonomy + field data.
# Table names typically include:
#   tck_taxonomyProcessed: species-level ID, counts, life stage, etc.
#   tck_fielddata        : sampling events (plot, area, coordinates, etc.)
tax   <- tick_list$tck_taxonomyProcessed
field <- tick_list$tck_fielddata

############################
# 3) JOIN TAXONOMY + FIELD DATA
############################

# In NEON ticks, sampleID is the key linking taxonomy and field tables.
# We use left_join to keep all rows from taxonomy (where the species info lives)
# and pull in matching field info.
tick_full <- tax %>%
  # Keep only columns we care about from taxonomy first
  select(sampleID,
         scientificName,
         taxonRank,
         sexOrAge,
         individualCount) %>%
  left_join(
    field %>%
      select(sampleID,
             plotID,
             namedLocation,
             collectDate,
             totalSampledArea,
             nlcdClass,
             elevation,
             decimalLatitude,
             decimalLongitude),
    by = "sampleID"
  )

# Parse collectDate into a proper date-time (may include time-of-day)
tick_full <- tick_full %>%
  mutate(
    collectDate = ymd_hms(collectDate, quiet = TRUE)
  )

############################
# 4) STANDARDIZE ADULTS & FILTER TO SPECIES LEVEL
############################

# NEON splits adult ticks into "Male" / "Female"; we want a unified "Adult" category
# to match the description in the manuscript.
tick_full <- tick_full %>%
  mutate(
    sexOrAge = recode(
      sexOrAge,
      "Male"   = "Adult",
      "Female" = "Adult",
      .default = sexOrAge
    )
  )

# Keep only species-level identifications (we don't want genus-only or higher ranks)
tick_full <- tick_full %>%
  filter(taxonRank == "species")

############################
# 5) AGGREGATE COUNTS BY SPECIES × PLOT × DATE × LIFE STAGE
############################

# We aggregate individualCount by:
#   - plotID
#   - namedLocation
#   - collectDate
#   - scientificName
#   - sexOrAge (Larva, Nymph, Adult)
# plus keep NLCD, elevation, coords, and totalSampledArea.
tick_agg <- tick_full %>%
  group_by(
    plotID, namedLocation, collectDate,
    scientificName, sexOrAge,
    nlcdClass, elevation, decimalLatitude, decimalLongitude,
    totalSampledArea
  ) %>%
  summarize(
    individualCount = sum(individualCount, na.rm = TRUE),
    .groups = "drop"
  )

############################
# 6) BUILD PRESENCE/ABSENCE FOR A. americanum
############################

# First, define "events" as unique combinations of:
#   plotID × collectDate × location env info
# These are sampling events where *any* ticks were recorded (including "0" for target).
events <- tick_agg %>%
  group_by(
    plotID, namedLocation, collectDate,
    nlcdClass, elevation, decimalLatitude, decimalLongitude,
    totalSampledArea
  ) %>%
  summarize(
    any_ticks = any(individualCount > 0),
    .groups   = "drop"
  )

# Next, identify which events have at least one A. americanum tick
aa_events <- tick_agg %>%
  filter(scientificName == target_species, individualCount > 0) %>%
  distinct(plotID, collectDate)

# Now create presence/absence:
#   aa_presence = 1 if that (plotID, collectDate) is in aa_events,
#                = 0 otherwise.
tick_pa <- events %>%
  mutate(
    # Build an interaction key for easier matching
    key_event = interaction(plotID, collectDate, drop = TRUE),
    # Build a key for the AA events
    key_aa    = key_event %in% interaction(aa_events$plotID,
                                           aa_events$collectDate,
                                           drop = TRUE),
    aa_presence = if_else(key_aa, 1L, 0L)
  ) %>%
  select(-key_event, -key_aa)

# tick_pa now has:
#   plotID, namedLocation, collectDate, nlcdClass, elevation,
#   decimalLatitude, decimalLongitude, totalSampledArea,
#   any_ticks, aa_presence

############################
# 7) DOWNLOAD & CLEAN NEON FIRE DATA (DP1.10111.001)
############################

# Site management & event reporting data (DP1.10111.001) include controlled burns,
# wildfires, and other events. We want controlled burns only, and only events
# that affect tick plots.
fire_list <- loadByProduct(
  dpID       = "DP1.10111.001",
  site       = "all",
  startdate  = paste0(start_year, "-01"),
  enddate    = paste0(end_year, "-12"),
  package    = "basic",
  check.size = FALSE
)

# Main table is usually sim_eventData; adjust if NEON changes naming.
fire_raw <- fire_list$sim_eventData

# We keep:
#   - eventID: unique ID per management/disturbance event
#   - siteID: NEON site
#   - startDate, endDate: when the event took place
#   - methodTypeChoice: type of management/disturbance
#   - locationID: comma-separated list of affected locations (plots, tickPlots, etc.)
fire <- fire_raw %>%
  select(
    eventID,
    siteID,
    startDate,
    endDate,
    methodTypeChoice,
    locationID
  ) %>%
  mutate(
    startDate = ymd(startDate),
    endDate   = ymd(endDate)
  )

# Filter to *controlled burns only*, as per manuscript (wildfires discarded or deemed unreliable)
fire_ctrl <- fire %>%
  filter(methodTypeChoice == "fire-controlledBurn")

# locationID may contain multiple comma-separated locations; we want one row per location.
fire_ctrl_long <- fire_ctrl %>%
  separate_rows(locationID, sep = ",") %>%
  mutate(
    locationID = gsub(" ", "", locationID, fixed = TRUE)  # remove spaces
  )

#matched only locations that contained "tickPlot".
#these events affect tick plots specifically.
fire_tickplots <- fire_ctrl_long %>%
  filter(grepl("tickPlot", locationID))

############################
# 8) MATCH FIRE EVENTS TO TICK EVENTS BY PLOT & DATE
############################

# The tricky bit: tying a "tickPlot" locationID in fire data to a plotID/namedLocation in tick data.
# tick plots are often encoded in namedLocation (e.g., "ABBY_001.ticks"
# or similar); here we use a simple pattern match on namedLocation.
#
# If your naming convention is:
#   - namedLocation like "SITE_000.ticks"
#   - locationID like "SITE_000.tickPlot"
# then replacing ".ticks" with ".tickPlot" (or vice versa) produces a join key.
#
# We'll create a helper "fire_key" and "tick_key" to join on.
tick_pa <- tick_pa %>%
  mutate(
    # Make sure collectDate is Date (strip time of day)
    collectDate = as_date(collectDate),
    tick_key    = gsub("\\.ticks$", ".tickPlot", namedLocation)
  )

fire_tickplots <- fire_tickplots %>%
  mutate(
    fire_key = locationID
  )

# Now build a table of fire events per tick plot (fire_key) with endDate.
# There may be multiple burn events per plot; we will later compute days
# since *most recent burn* for each tick observation.
fire_tickplots <- fire_tickplots %>%
  select(eventID, siteID, fire_key, startDate, endDate)

############################
# 9) FUNCTION: NEAREST PAST BURN FOR EACH TICK EVENT
############################

# We want, for each NEON tick observation (tick_pa row), the most recent controlled burn
# that ended *on or before* the sampling date for that same tick plot.
#
# We'll write a small helper that:
#   - groups fire events by fire_key
#   - for each tick row:
#       * subset to burns with matching fire_key
#       * choose the one with endDate <= collectDate and max(endDate)
#       * compute daysSinceLastBurn = collectDate - endDate
#
nearest_past_burn <- function(df_tick, df_fire) {
  # Ensure inputs have the expected columns:
  #   df_tick: collectDate (Date), tick_key
  #   df_fire: fire_key, endDate (Date)
  
  # Pre-split fire data by fire_key for speed
  fire_split <- split(df_fire, df_fire$fire_key)
  
  # Initialize vector of NA daysSinceLastBurn
  days_out <- rep(NA_real_, nrow(df_tick))
  
  # Loop over rows of tick data
  for (i in seq_len(nrow(df_tick))) {
    key_i   <- df_tick$tick_key[i]
    date_i  <- df_tick$collectDate[i]
    
    # If no fire data for this key, skip
    if (!key_i %in% names(fire_split)) next
    
    df_f <- fire_split[[key_i]]
    
    # Filter to burns that ended on or before the sampling date
    df_f_past <- df_f[df_f$endDate <= date_i, , drop = FALSE]
    
    if (nrow(df_f_past) == 0L) next
    
    # Most recent burn: max endDate
    last_burn_date <- max(df_f_past$endDate, na.rm = TRUE)
    
    # Days since last burn: difference in days
    days_out[i] <- as.numeric(date_i - last_burn_date)
  }
  
  days_out
}

# Compute daysSinceLastBurn for each tick observation
tick_pa <- tick_pa %>%
  mutate(
    daysSinceLastBurn = nearest_past_burn(
      df_tick = cur_data(),     # the current data frame in dplyr pipeline
      df_fire = fire_tickplots
    )
  )

############################
# 10) DERIVE BINARY FIRE VARIABLE (RECENT FIRE)
############################

# As in the manuscript:
#   - If daysSinceLastBurn < 30, treat as "recent fire" (fire = 1)
#   - Otherwise, fire = 0
#   - If no burn history for that plot, daysSinceLastBurn = NA, fire = 0
tick_pa <- tick_pa %>%
  mutate(
    fire_recent = case_when(
      !is.na(daysSinceLastBurn) & daysSinceLastBurn < fire_window_days ~ 1L,
      TRUE ~ 0L
    )
  )

############################
# 11) FILTER TO ONE OBS PER PLOT × DATE (ALREADY TRUE) AND CLEAN UP
############################

# By construction, tick_pa is already one row per (plotID, namedLocation, collectDate),
# so we just make sure columns are in a nice order and drop any obviously bad rows.
tick_pa_clean <- tick_pa %>%
  filter(!is.na(decimalLatitude), !is.na(decimalLongitude)) %>%
  arrange(namedLocation, collectDate) %>%
  select(
    plotID,
    namedLocation,
    collectDate,
    decimalLatitude,
    decimalLongitude,
    elevation,
    nlcdClass,
    totalSampledArea,
    any_ticks,
    aa_presence,
    daysSinceLastBurn,
    fire_recent
  )

############################
# 12) OPTIONAL: TRAIN/TEST SPLIT
############################

if (add_train_test) {
  set.seed(42)  # for reproducibility
  
  # We want:
  #   - All fire_recent == 1 rows in the training set (to ensure representation)
  #   - Among the rest, a random split with about train_fraction in training
  
  idx_fire    <- which(tick_pa_clean$fire_recent == 1L)
  idx_no_fire <- which(tick_pa_clean$fire_recent == 0L)
  
  n_no_fire <- length(idx_no_fire)
  n_train_no_fire <- floor(train_fraction * n_no_fire)
  
  train_no_fire <- sample(idx_no_fire, size = n_train_no_fire, replace = FALSE)
  
  # Training indices: all fire + sample of non-fire
  idx_train <- sort(c(idx_fire, train_no_fire))
  
  # Mark train/test
  tick_pa_clean <- tick_pa_clean %>%
    mutate(
      set = if_else(row_number() %in% idx_train, "train", "test")
    )
}

############################
# 13) SAVE FINAL MINIMAL DATASET
############################

write.csv(tick_pa_clean, final_csv, row.names = FALSE)

cat("NEON minimal tick + fire dataset written to:\n  ", final_csv, "\n", sep = "")
