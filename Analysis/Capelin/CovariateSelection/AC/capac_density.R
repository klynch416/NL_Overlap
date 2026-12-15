library(sf)
library(tinyVAST)
library(raster)
library(terra)
library(tidyverse)

##########################
### Set up spatial env ###
##########################

source(file = "./Extra/areakm2.R")

#########################
### Index calculation ###
#########################

## Load data
load(file = "./Analysis/Capelin/CovariateSelection/AC/bottemp.depth.lcat_capac_out.RData")
obs_sf <- st_as_sf(capac_data, coords = c("Lon", "Lat"), crs = "EPSG:4269")
grid_sf_df <- st_as_sf(as.data.frame(grid_coords), coords = c("X", "Y"), crs = "EPSG:4269")

# Calcualte log-density for each year and grid-cell
capac_index = capac_plot_grid = NULL
  for ( year in sort(unique(capac_data$year)) ) {
    
    year_obs <- obs_sf[obs_sf$year == year, ]
    nearest_indices <- st_nearest_feature(grid_sf_df, year_obs)
    
    # compile predictive data frame
    newdata = data.frame( "Lat" = grid_coords[,'Y'], 
                          "Lon" = grid_coords[,'X'],
                          "year" = year,
                          "Data_type" = "Encounter",
                          "bot.temp" = year_obs$bot.temp[nearest_indices],
                          "set.depth.max" = year_obs$set.depth.max[nearest_indices],
                          "lcat" = "Medium",
                          "var" = "response" )
    
    # predict
    log_dens = predict( capac_out,
                        newdata = newdata,
                        what = "p1_g")

    # Compile densities
    capac_plot_grid = cbind( capac_plot_grid, log_dens )
    
    
  }


colnames(capac_plot_grid) = sort(unique(capac_data$year))


capac_plot_grid = st_sf( sf_crop_new, capac_plot_grid )

########################
### Save information ###
########################

saveRDS(capac_plot_grid, file = "./Analysis/Capelin/CovariateSelection/AC/capac_plot_grid.rds")

# capac_plot_grid <- readRDS("./Analysis/Capelin/CovariateSelection/AC/capac_plot_grid.rds")

#######################
### Plot timeseries ###
#######################

# Plot distribution
capac_long <- capac_plot_grid %>%
  pivot_longer(
    cols = -sf_crop_new, # Select all columns except the geometry
    names_to = "year",
    values_to = "density") %>%
  mutate(year = as.numeric(year)) # Ensure year is numeric for proper ordering


capac_timeseries <- ggplot(data = capac_long) + # will not plot "MULTILINESTRING", take them out
  geom_sf(data = land_geom, fill = "grey") +
  geom_sf(aes(fill = density), color = NA) + 
  scale_x_continuous(name = "Longitude", breaks = c(-57, -53, -49), limits = c(-59, -47)) +
  scale_y_continuous(name = "Latitude", breaks = c(54, 50, 46)) + 
  scale_fill_gradient2(name = "logit\nencounter frequency", low = "#0002A1", mid = "white", high = "#FF1E1E", midpoint = median(capac_long$density)) +
  facet_wrap(~ year) +
  theme_minimal() +
  theme(axis.title.y = element_text(size = 16), axis.title.x = element_text(size = 16),
        axis.text.y = element_text(size = 12), axis.text.x = element_text(size = 12),
        strip.text.x.top = element_text(size = 14),
        legend.title = element_text(size = 14), legend.text = element_text(size = 14))

ggsave("Figures/SI/capac_all.png", plot = capac_timeseries, width = 16, height = 15, unit = "in", dpi = 400)


# Plot consumption frequency
trans_capac_plot_grid <- LaplacesDemon::invlogit(as.data.frame(capac_plot_grid)[-38])

p_capac <- data.frame()
capac_yearly <- data.frame(year = as.numeric(colnames(trans_capac_plot_grid)))
for(year in 1:(length(trans_capac_plot_grid))){
  for(knot in 1:(nrow(trans_capac_plot_grid))){
    p_capac[knot, year] <- ( (trans_capac_plot_grid[knot, year])*areas_km2[knot]/(sum(areas_km2)) )
  }
  capac_yearly[year, 'index'] <- sum(p_capac[, year])
}

capac_time <- ggplot(data = capac_yearly)+
  geom_point(aes(x = year, y = index)) +
  geom_line(aes(x = year, y = index)) +
  scale_x_continuous(name = "Year", limits = c(1984, 2021), breaks = seq(1985,2020,5), expand = c(0.01,0)) +
  scale_y_continuous(name = "Capelin consumption frequceny by Atlantic cod", limits = c(0, 0.3), expand = c(0.03,0)) +
  theme_bw() +
  theme(axis.title = element_text(size = 12), axis.text = element_text(size = 12))

ggsave("Figures/SI/capac_freq.png", plot = capac_time, width = 6.5, height = 4.5, unit = "in", dpi = 400)

#########################
### Filtered out area ###
#########################

# capac_plot_grid <- readRDS("./Analysis/Capelin/CovariateSelection/AC/filtered_capac_plot_grid.rds")


# Plot consumption frequency
trans_capac_plot_grid <- LaplacesDemon::invlogit(as.data.frame(capac_plot_grid)[-38]) %>% 
  mutate(areas_km2 = as.numeric(areas_km2)) %>% filter(areas_km2 > min_area_allowed) %>% select(-c(areas_km2))

p_capac <- data.frame()
capac_yearly <- data.frame(year = as.numeric(colnames(trans_capac_plot_grid)))
for(year in 1:(length(trans_capac_plot_grid))){
  for(knot in 1:(nrow(trans_capac_plot_grid))){
    p_capac[knot, year] <- ( (trans_capac_plot_grid[knot, year])*areas_km2_filtered[knot]/(sum(areas_km2_filtered)) )
  }
  capac_yearly[year, 'index'] <- sum(p_capac[, year])
}

capac_time <- ggplot(data = capac_yearly)+
  geom_point(aes(x = year, y = index)) +
  geom_line(aes(x = year, y = index)) +
  scale_x_continuous(name = "Year", limits = c(1984, 2021), breaks = seq(1985,2020,5), expand = c(0.01,0)) +
  scale_y_continuous(name = "Capelin consumption frequceny by Atlantic cod", limits = c(0, 0.3), expand = c(0.03,0)) +
  theme_bw() +
  theme(axis.title = element_text(size = 12), axis.text = element_text(size = 12))

ggsave("Figures/filtered/filtered_capac_freq.png", plot = capac_time, width = 6.5, height = 4.5, unit = "in", dpi = 400)
