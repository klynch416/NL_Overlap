library(tidyverse)
library(tinyVAST)
library(fmesher)
library(sf)

data <- read.csv("./Data/BT_VAST_data.csv") %>% 
  mutate(wing_spread_m = ifelse(data.series == "Engel", 21, 16), # simplifying wing spread assumption from Mccallum & walsh
         area_swept_km2 = dist.towed * (wing_spread_m / 1000))    #Calculate area swept in km^2
gh_data <- data %>% filter(alt.name == "Greenland halibut" & bot.temp < 4.1 & set.depth.max < 1095 & sst < 7.207) 


# Define mesh
mesh = fm_mesh_2d( data[,c('Lon','Lat')], cutoff = 0.5 )




# Define what variable grouping by (name of response variable)
gh_data$var <- "weight"

# Define SEM
sem = "
weight <-> weight, sd_space
"

# Define DSEM
dsem = "
weight -> weight, 1, arPA
weight <-> weight, 0, sd_spacetime
"

# Define delta options (for 2nd linear predictor)
delta_options = list(
  formula = ~ 1,
  space_term = sem,
  spatetime_term = dsem 
)


formula <- list()
# Define covariates (formulas) to be tested
formula[[1]] <- weight ~ 1+data.series+offset(log(area_swept_km2))

formula[[2]] <- weight ~ s(sst, k = 7)+data.series+offset(log(area_swept_km2))
formula[[3]] <- weight ~ s(bot.temp, k = 7)+data.series+offset(log(area_swept_km2))
formula[[4]] <- weight ~ s(set.depth.max, k = 7)+data.series+offset(log(area_swept_km2))

formula[[5]] <- weight ~ s(sst, k = 7)+s(bot.temp, k = 7)+data.series+offset(log(area_swept_km2))
formula[[6]] <- weight ~ s(sst, k = 7)+s(set.depth.max, k = 7)+data.series+offset(log(area_swept_km2))
formula[[7]] <- weight ~ s(bot.temp, k = 7)+s(set.depth.max, k = 7)+data.series+offset(log(area_swept_km2))

formula[[8]] <- weight ~  s(sst, k = 7)+s(bot.temp, k = 7)+s(set.depth.max, k = 7)+data.series+offset(log(area_swept_km2))


names(formula) <- c('base',
                    'sst','bottemp','depth',
                    'sst.bottemp','sst.depth','bottemp.depth',
                    'sst.bottemp.depth')

gh_AIC <- data.frame(formula = names(formula), values = NA)
gh_pars <- data.frame(formula = names(formula), values = NA)

# Fit model
for (name in 2) {
  
  gh_out = tinyVAST( data = gh_data,
                     space_columns = c("Lon",'Lat'),
                     time_column = "year",
                     variable_column = "var",
                     
                     space_term = sem,
                     spacetime_term = dsem,
                     
                     formula = formula[[name]],
                     
                     delta_options = delta_options,
                     
                     family = delta_gamma(type = "poisson-link"),
                     spatial_domain = mesh )
  
  
  print(AIC(gh_out))
  
  gh_AIC[name, 2] <- AIC(gh_out)   
  gh_pars[name, 2] <- length(gh_out$opt$par)
  save.image(file = paste0("./Analysis/Predators/CovariateSelection/GH/", names(formula)[name], "_gh_out.RData"))
}

gh_AIC 
gh_pars

gh_AIC[,'delta'] <- round(gh_AIC[,2] - min(gh_AIC[,2]), digits = 2)


# Check for convergence, 
for (name in 1:length(formula)) {
    load(paste0("./Analysis/Predators/CovariateSelection/GH/", names(formula)[name], "_gh_out.RData"))
  
  print(paste(names(formula)[name], format(AIC(gh_out), trim = T, digits = 7), sep = ": "))
  print(paste(names(formula)[name], length(gh_out$opt$par), sep = ": "))
  
  print(paste(names(formula)[name], gh_out$opt$message, sep = ": "))
}


