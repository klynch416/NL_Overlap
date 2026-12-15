library(sf)
library(tinyVAST)
library(raster)
library(terra)
library(tidyverse)

##########################
### Set up spatial env ###
##########################

source(file = "./Extra/areakm2.R")
grid_sf_df <- st_as_sf(as.data.frame(grid_coords), coords = c("X", "Y"), crs = "EPSG:4269")

min_area_allowed <- quantile(as.numeric(areas_km2), probs = c(.05))

areas_km2_filtered <- as.numeric(areas_km2[as.numeric(areas_km2) > min_area_allowed])

#########################
### Index calculation ###
#########################

## Load data
load(file = "./Analysis/Predators/CovariateSelection/GH/bottemp.depth_gh_out.RData")
obs_sf <- st_as_sf(gh_data, coords = c("Lon", "Lat"), crs = "EPSG:4269")

# Calcualte log-density for each year and grid-cell
gh_index = gh_plot_grid = gh_real_plot = NULL
for( year in sort(unique(gh_data$year)) ){
  
  year_obs <- obs_sf[obs_sf$year == year, ]
  nearest_indices <- st_nearest_feature(grid_sf_df, year_obs)
  
  # compile predictive data frame
  newdata = data.frame( "Lat" = grid_coords[,'Y'], 
                        "Lon" = grid_coords[,'X'],
                        "year" = year,
                        "Data_type" = "Biomass_KG",
                        "var" = "weight",
                        "sst" = year_obs$sst[nearest_indices],
                        "bot.temp" = year_obs$bot.temp[nearest_indices],
                        "set.depth.max" = year_obs$set.depth.max[nearest_indices],
                        "area_swept_km2" = 1,
                        "data.series" = factor("Campelen", levels = levels(as.factor(gh_data$data.series))))


  # predict
  log_dens = predict( gh_out,
                      newdata = newdata,
                      what = "p_g")

  # Compile densities
  gh_plot_grid = cbind( gh_plot_grid, log_dens )


  real_dens = predict( gh_out,
                       newdata = newdata,
                       what = "mu_g" )
  # Compile log-linked densities
  gh_real_plot = cbind( gh_real_plot, real_dens )


  # Estimate and compile total
  total = integrate_output( gh_out,
                            newdata = newdata,
                            area = areas_km2_filtered ) # remove small, highly influential areas
  gh_index = cbind( gh_index, total[c('Est. (bias.correct)','Std. Error')] )

}

colnames(gh_plot_grid) = colnames(gh_real_plot) = colnames(gh_index) = sort(unique(gh_data$year))


# Convert to sf and plot
gh_plot_grid = st_sf( sf_crop_new, gh_plot_grid )
gh_real_plot = st_sf( sf_crop_new, gh_real_plot )

########################
### Save information ###
########################

saveRDS(gh_index, file = "./Analysis/Predators/CovariateSelection/GH/filtered_gh_index.rds")
saveRDS(gh_plot_grid, file = "./Analysis/Predators/CovariateSelection/GH/filtered_gh_plot_grid.rds")
saveRDS(gh_real_plot, file = "./Analysis/Predators/CovariateSelection/GH/filtered_gh_real_plot.rds")


# gh_index <- readRDS(file = "./Analysis/Predators/CovariateSelection/GH/gh_index.rds")
# gh_plot_grid <- readRDS(file = "./Analysis/Predators/CovariateSelection/GH/gh_plot_grid.rds")
# gh_real_plot <- readRDS(file = "./Analysis/Predators/CovariateSelection/GH/gh_real_plot.rds")

#######################
### Plot timeseries ###
#######################

# Plot distribution timeseries
gh_long <- gh_plot_grid %>%
  pivot_longer(
    cols = -sf_crop_new, # Select all columns except the geometry
    names_to = "year",
    values_to = "density") %>%
  mutate(year = as.numeric(year)) # Ensure year is numeric for proper ordering


gh_timeseries <- ggplot(data = gh_long) + 
  geom_sf(data = land_geom, fill = "grey") +
  geom_sf(aes(fill = density), color = NA) + 
  scale_x_continuous(name = "Longitude", breaks = c(-57, -53, -49), limits = c(-59, -47)) +
  scale_y_continuous(name = "Latitude", breaks = c(54, 50, 46)) + 
  scale_fill_gradient2(name = "log\nbiomass", low = "#0002A1", mid = "white", high = "#FF1E1E", midpoint = median(gh_long$density)) +
  facet_wrap(~ year) +
  theme_minimal() +
  theme(axis.title.y = element_text(size = 16), axis.title.x = element_text(size = 16),
        axis.text.y = element_text(size = 12), axis.text.x = element_text(size = 12),
        strip.text.x.top = element_text(size = 14),
        legend.title = element_text(size = 14), legend.text = element_text(size = 14))

ggsave("Figures/SI/predgh_all.png", plot = gh_timeseries, width = 16, height = 16, unit = "in", dpi = 400)







# Plot index
gh_index_df <- data.frame('year' = sort(unique(gh_data$year)), 'Est...bias.correct.' = gh_index[1,], 'Std..Error' = gh_index[2,])

gh_index_df$low <- gh_index_df[,'Est...bias.correct.'] - 1.96 * gh_index_df[,'Std..Error']
gh_index_df$high <- gh_index_df[,'Est...bias.correct.'] + 1.96 * gh_index_df[,'Std..Error']


gh_index_plot <- ggplot(data = gh_index_df, aes(x = year, y = ((Est...bias.correct.)/1000000))) +
  geom_ribbon(aes(x = year, ymin = (low/1000000), ymax = (high/1000000)), fill = "grey", alpha = 0.7) +
  geom_line(linewidth = 0.7) +
  scale_x_continuous(name = "Year", limits = c(1984, 2021), breaks = seq(1985,2020,5), expand = c(0.01,0)) +
  scale_y_continuous(name = "Biomass (kt)", limits = c(0, 4900), expand = c(0.01,0)) +
  theme_bw() +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12))

ggsave("Figures/SI/predgh_index.png", plot = gh_index_plot, width = 6.5, height = 4.5, unit = "in", dpi = 400)



