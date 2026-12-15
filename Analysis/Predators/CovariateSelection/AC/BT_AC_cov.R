library(tidyverse)
library(tinyVAST)
library(fmesher)
library(sf)

data <- read.csv("./Data/BT_VAST_data.csv") %>% 
  mutate(wing_spread_m = ifelse(data.series == "Engel", 21, 16), # simplifying wing spread assumption from Mccallum & walsh
         area_swept_km2 = dist.towed * (wing_spread_m / 1000))    #Calculate area swept in km^2
ac_data <- data %>% filter(alt.name == "Atlantic cod" & bot.temp < 3.9 & set.depth.max < 454 & sst < 9.24) 


# Define mesh
mesh = fm_mesh_2d( data[,c('Lon','Lat')], cutoff = 0.5 )





# Define what variable grouping by (name of response variable)
ac_data$var <- "weight"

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

ac_AIC <- data.frame(formula = names(formula), values = NA)
ac_pars <- data.frame(formula = names(formula), values = NA)

# Fit model
for (name in 1:length(formula)) {
  
  ac_out = tinyVAST( data = ac_data,
                     space_columns = c("Lon",'Lat'),
                     time_column = "year",
                     variable_column = "var",
                     
                     space_term = sem,
                     spacetime_term = dsem,
                     
                     formula = formula[[name]],
                     
                     delta_options = delta_options,
                     
                     family = delta_gamma(type = "poisson-link"),
                     spatial_domain = mesh )
  
  
  print(AIC(ac_out))
  
  ac_AIC[name, 2] <- AIC(ac_out)   
  ac_pars[name, 2] <- length(ac_out$opt$par)
  save.image(file = paste0("./Analysis/Predators/CovariateSelection/AC/", names(formula)[name], "_ac_out.RData"))
}

ac_AIC
ac_pars

ac_AIC[,'delta'] <- round(ac_AIC[,2] - min(ac_AIC[,2]), digits = 2)





# Check for convergence
for (name in 1:length(formula)) {
  load(paste0("./Analysis/Predators/CovariateSelection/AC/", names(formula)[name], "_ac_out.RData"))
  
  print(names(formula)[name])
  print(ac_out$opt$message)
  print(format(AIC(ac_out), trim = T, digits = 7))
  print(length(ac_out$opt$par))
  print('\n')
  
}


