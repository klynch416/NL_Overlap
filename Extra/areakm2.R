library(tidyverse)
library(sf)
library(fmesher)
library(raster)
library(terra)

data <- read.csv("./Data/BT_VAST_data.csv")


## Load shapefile
JKLenclosed <- read_sf("./Data/NAFO_Divisions_SHP/NAFO_Divisions_2021_poly_clipped.shp") %>% filter(Division == "2J"|Division == "3K"|Division == "3L") 
## Have areas split into multiple polygons, transform into one polygon
JKLenclosed_poly <- st_cast(JKLenclosed, "POLYGON")
jkl_all_conv <- st_transform(st_union(JKLenclosed_poly), crs = "EPSG:4269")

sf_grid <- st_make_grid( jkl_all_conv, cellsize = c(0.5,0.5) )
sf_grid <- st_make_valid(st_intersection( sf_grid, jkl_all_conv ))


r <- rast("./Data/gebco_2025_n56.0_s45.0_w-65.0_e-45.0.nc", subds = "elevation")
r_subset <- r
r_subset[r_subset > -(min(data$set.depth.max))+10 | r_subset < (-(max(data$set.depth.max))-10)] <- NA  # mask everything outside survey depth range, plus buffer range

r_crop <- crop(r_subset, sf_grid) # crop bathymetry raster to 2J3KL region
r_poly <- as.polygons(!is.na(r_crop), dissolve = TRUE) # Should internal boundaries be dissolved? <- creates unified polygon around NA holes
r_poly_sf <- subset(st_as_sf(r_poly), elevation==1) # subset out land
r_poly_sf <- st_transform(r_poly_sf, st_crs(sf_grid))

land_subset <- r
land_subset[land_subset <= -(min(data$set.depth.max))+10] <- NA 
land_geom <- st_make_valid(st_geometry(st_transform(subset(st_as_sf(as.polygons(!is.na(crop(land_subset, sf_grid)), dissolve = TRUE)), elevation==1), st_crs(sf_grid))))


# get rid of Flammish cap in SE corner
clip_box <- st_bbox(c(xmin = -58.5625, # restrict east (xmax) length
                      xmax = -46.8,
                      ymin = 46, 
                      ymax = 55.33333), 
                    crs = st_crs(sf_grid)) 

poly_geom <- st_geometry(r_poly_sf)
cropped_poly <- st_make_valid(st_crop(poly_geom, clip_box))
sf_crop_new <- st_make_valid(st_intersection(sf_grid, cropped_poly))


# Extract coordinates for grid
grid_coords = st_coordinates( st_centroid(sf_crop_new) )
areas_km2 = st_area( sf_crop_new ) / 1e6
