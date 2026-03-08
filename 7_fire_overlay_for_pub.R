library(terra)
library(ggplot2)
library(sf)
library(tigris)    # state borders
options(tigris_use_cache = TRUE)
# ---- USER INPUT ----
enm_path  <- "C:/Users/bigfo/OneDrive/Desktop/Tick ENM 2025/current/Tick ENM MS 2025/Tick ENM MS 2025/Amblyomma.americanum/thresholds/mtp5/_tmp/2022/20220314-20220322.tif"
fire_path <- "C:/Users/bigfo/Downloads/high_res_fire_for_overlay/PRISM_Fire_HighRes_20220314-20220322.tif"
zoom_bbox <- ext(c(-105, -80,25,40))  # Define region of interest, (xmin, xmax, ymin, ymax)

out_enm_only_png  <- "output/zoomed_ENM_only.png"
out_overlay_png   <- "output/zoomed_ENM_fire_overlay.png"

# ---- LOAD RASTERS ----
enm  <- rast(enm_path)
fire_full <- rast(fire_path)
fire <- fire_full[[1]]  # change index if a different layer represents fire
print(crs(enm))
print(crs(fire_full))
fire <- ifel(fire %in% c(7,8,9), 1, 0)
# ---- ZOOM TO REGION ----
#enm_zoom  <- crop(enm, zoom_bbox)
#fire_zoom <- crop(fire, zoom_bbox)

# ---- CONVERT TO DATA.FRAME ----
enm_df  <- as.data.frame(enm, xy = TRUE)
fire_df <- as.data.frame(fire, xy = TRUE)

colnames(enm_df)[3]  <- "enm"
colnames(fire_df)[3] <- "fire"

fire_overlay <- fire_df[fire_df$fire == 1, ]

freq_tbl   <- terra::freq(fire, value=1)
message("Number of fire cells: ", freq_tbl)

# ---- LOAD STATE SHAPES (no cropping) ----
contig_states <- states(cb = TRUE) %>%
  subset(!STUSPS %in% c("AK","HI","PR","GU","VI","AS","MP")) %>%
  st_transform(crs(enm))

# ---- PLOT 1: ENM ONLY ----
p1 <- ggplot() +
  geom_raster(data=enm_df, aes(x=x, y=y, fill=factor(enm))) +
  scale_fill_manual(values=c("0"="white","1"="green"), na.value="transparent") +
  geom_sf(data=contig_states, fill=NA, color="black", size=0.4) +
  coord_sf(xlim=c(zoom_bbox[1], zoom_bbox[2]),
           ylim=c(zoom_bbox[3], zoom_bbox[4])) +
  theme_minimal() +
  theme(legend.position="none") +
  labs(title="Zoomed ENM Only")

ggsave(out_enm_png, p1, width=6, height=5, dpi=300)

# ---- PLOT 2: ENM + FIRE OVERLAY ----
p2 <- ggplot() +
  geom_raster(data=enm_df, aes(x=x, y=y, fill=factor(enm))) +
  scale_fill_manual(values=c("0"="white","1"="green"), na.value="transparent") +
  geom_raster(data=fire_overlay, aes(x=x, y=y),
              fill="red", alpha=0.4) +
  geom_sf(data=contig_states, fill=NA, color="black", size=0.4) +
  coord_sf(xlim=c(zoom_bbox[1], zoom_bbox[2]),
           ylim=c(zoom_bbox[3], zoom_bbox[4])) +
  theme_minimal() +
  theme(legend.position="none") +
  labs(title="Zoomed ENM + Fire Overlay")

ggsave(out_overlay_png, p2, width=6, height=5, dpi=300)

# ---- PLOT 3: FIRE ONLY ----
p3 <- ggplot() +
  geom_raster(data = fire_df, aes(x = x, y = y, fill = factor(fire))) +
  scale_fill_manual(values = c("0" = "white", "1" = "red"),
                    na.value = "transparent") +
  geom_sf(data = contig_states, fill = NA, color = "black", size = 0.4) +
  #coord_sf(xlim = c(zoom_bbox[1], zoom_bbox[2]),
           #ylim = c(zoom_bbox[3], zoom_bbox[4])) +
  theme_minimal() +
  theme(legend.position = "none") +
  labs(title = "Zoomed Fire Only")

ggsave(out_fire_png, p3, width = 6, height = 5, dpi = 300)