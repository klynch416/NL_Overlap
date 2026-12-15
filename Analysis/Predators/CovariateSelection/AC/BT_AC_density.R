library(sf)
library(raster)
library(terra)
library(tidyverse)
library(tinyVAST)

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
load(file = "./Analysis/Predators/CovariateSelection/AC/bottemp.depth_ac_out.RData")
obs_sf <- st_as_sf(ac_data, coords = c("Lon", "Lat"), crs = "EPSG:4269")

# Calculate log-density for each year and grid-cell
ac_index = ac_plot_grid = ac_real_plot = NULL
for ( year in sort(unique(ac_data$year)) ) {
  
  year_obs <- obs_sf[obs_sf$year == year, ]
  nearest_indices <- st_nearest_feature(grid_sf_df, year_obs)
  
  # compile predictive data frame
  newdata = data.frame( "Lat" = grid_coords[,'Y'], 
                        "Lon" = grid_coords[,'X'],
                        "year" = year,
                        "Data_type" = "Biomass_KG",
                        "var" = "weight",
                        "bot.temp" = year_obs$bot.temp[nearest_indices],
                        "set.depth.max" = year_obs$set.depth.max[nearest_indices],
                        "area_swept_km2" = 1,
                        "data.series" = factor("Campelen", levels = levels(as.factor(ac_data$data.series))))
                        
  # predict
  log_dens = predict( ac_out,
                      newdata = newdata,
                      what = "p_g" )
  # Compile log densities
  ac_plot_grid = cbind( ac_plot_grid, log_dens )


  real_dens = predict( ac_out,
                       newdata = newdata,
                       what = "mu_g" )
  # Compile log-linked densities
  ac_real_plot = cbind( ac_real_plot, real_dens )



  # Estimate and compile total
  total = integrate_output( ac_out, 
                            newdata = newdata,
                            area = areas_km2_filtered )
  ac_index = cbind( ac_index, total[c('Est. (bias.correct)','Std. Error')] )
  
  
}


colnames(ac_plot_grid) = colnames(ac_real_plot) = colnames(ac_index) = sort(unique(ac_data$year))

# Convert to sf and plot
ac_plot_grid = st_sf( sf_crop_new, ac_plot_grid )
ac_real_plot = st_sf( sf_crop_new, ac_real_plot )

########################
### Save information ###
########################

saveRDS(ac_index, file = "./Analysis/Predators/CovariateSelection/AC/filtered_ac_index.rds")
saveRDS(ac_plot_grid, file = "./Analysis/Predators/CovariateSelection/AC/filtered_ac_plot_grid.rds")
saveRDS(ac_real_plot, file = "./Analysis/Predators/CovariateSelection/AC/filtered_ac_real_plot.rds")

# ac_index <- readRDS(file = "./Analysis/Predators/CovariateSelection/AC/ac_index.rds")
# ac_plot_grid <- readRDS(file = "./Analysis/Predators/CovariateSelection/AC/ac_plot_grid.rds")
# ac_real_plot <- readRDS(file = "./Analysis/Predators/CovariateSelection/AC/ac_real_plot.rds")


#######################
### Plot timeseries ###
#######################

# Plot timeseries distribution 
ac_long <- ac_plot_grid %>%
  pivot_longer(
    cols = -sf_crop_new, # Select all columns except the geometry
    names_to = "year",
    values_to = "density") %>%
  mutate(year = as.numeric(year)) # Ensure year is numeric for proper ordering


ac_timeseries <- ggplot(data = ac_long) + # will not plot "MULTILINESTRING", take them out
  geom_sf(data = land_geom, fill = "grey") +
  geom_sf(aes(fill = density), color = NA) + 
  scale_x_continuous(name = "Longitude", breaks = c(-57, -53, -49), limits = c(-59, -47)) +
  scale_y_continuous(name = "Latitude", breaks = c(54, 50, 46)) + 
  scale_fill_gradient2(name = "log\nbiomass", low = "darkblue", mid = "white", high = "#FF1E1E", midpoint = median(ac_long$density)) +
  facet_wrap(~ year) +
  theme_minimal() +
  theme(axis.title.y = element_text(size = 16), axis.title.x = element_text(size = 16),
        axis.text.y = element_text(size = 12), axis.text.x = element_text(size = 12),
        strip.text.x.top = element_text(size = 14),
        legend.title = element_text(size = 14), legend.text = element_text(size = 14))

ggsave("Figures/SI/predac_all.png", plot = ac_timeseries, width = 16, height = 16, unit = "in", dpi = 400)




# Plot index
ac_index_df <- data.frame('year' = sort(unique(ac_data$year)), 'Est...bias.correct.' = ac_index[1,], 'Std..Error' = ac_index[2,])

ac_index_df$low <- ac_index_df[,'Est...bias.correct.'] - 1.96 * ac_index_df[,'Std..Error']
ac_index_df$high <- ac_index_df[,'Est...bias.correct.'] + 1.96 * ac_index_df[,'Std..Error']


ac_index_plot <- ggplot(data = ac_index_df, aes(x = year, y = ((Est...bias.correct.)/1000000))) +
  geom_ribbon(aes(x = year, ymin = (low/1000000), ymax = (high/1000000)), fill = "grey", alpha = 0.7) +
  geom_point(size = 0.5) +
  geom_line(linewidth = 0.7) +
  scale_x_continuous(name = "Year", limits = c(1984, 2021), breaks = seq(1985,2020,5), expand = c(0.01,0)) +
  scale_y_continuous(name = "Biomass (kt)", limits = c(0, 4200), expand = c(0.01,0)) +
  theme_bw() +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12))
  

ggsave("Figures/SI/predac_index.png", plot = ac_index_plot, width = 6.5, height = 4.5, unit = "in", dpi = 400)






################################
### Filtered plot timeseries ###
################################

filtered_ac_index <- readRDS(file = "./Analysis/Predators/CovariateSelection/AC/filtered_ac_index.rds")

# Plot index
filtered_ac_index_df <- data.frame('year' = sort(unique(ac_data$year)), 'Est...bias.correct.' = filtered_ac_index[1,], 'Std..Error' = filtered_ac_index[2,])

filtered_ac_index_df$low <- filtered_ac_index_df[,'Est...bias.correct.'] - 1.96 * filtered_ac_index_df[,'Std..Error']
filtered_ac_index_df$high <- filtered_ac_index_df[,'Est...bias.correct.'] + 1.96 * filtered_ac_index_df[,'Std..Error']


filtered_ac_index_plot <- ggplot(data = filtered_ac_index_df, aes(x = year, y = ((Est...bias.correct.)/1000000))) +
  geom_ribbon(aes(x = year, ymin = (low/1000000), ymax = (high/1000000)), fill = "grey", alpha = 0.7) +
  geom_point(size = 0.5) +
  geom_line(linewidth = 0.7) +
  scale_x_continuous(name = "Year", limits = c(1984, 2021), breaks = seq(1985,2020,5), expand = c(0.01,0)) +
  scale_y_continuous(name = "Biomass (kt)", limits = c(0, 4200), expand = c(0.01,0)) +
  theme_bw() +
  theme(axis.title = element_text(size = 14), axis.text = element_text(size = 12))
  

ggsave("Figures/filtered/filtered_predac_index.png", plot = filtered_ac_index_plot, width = 6.5, height = 4.5, unit = "in", dpi = 400)







