library(tidyverse)
library(tinyVAST)
library(fmesher)
library(sf)



data <- read.csv("./Data/Stom_VAST_data.csv")
capgh_data <- filter(data, alt.name == "Greenland halibut" & length > 19 & bot.temp > 0.1 & set.depth.max < 1144 & sst < 6.0835) %>% 
  mutate(lcat = as.factor(ifelse(length < 41, "Medium", "Large")))


# Define mesh
mesh = fm_mesh_2d( data[,c('Lon','Lat')], cutoff = 0.5 )





# Define what variable grouping by (name of response variable)
capgh_data$var <- "response"

# Define SEM
sem = "
response <-> response, sd_space
"

# Define DSEM
dsem = "
response -> response, 1, arPA
response <-> response, 0, sd_spacetime
"



formula <- list()
# Define covariates (formulas) to be tested
formula[[1]] <- response ~ 1

formula[[2]] <- response ~ sst
formula[[3]] <- response ~ s(bot.temp, k = 7)
formula[[4]] <- response ~ s(set.depth.max, k = 7)

formula[[5]] <- response ~ sst+s(bot.temp, k = 7)
formula[[6]] <- response ~ sst+s(set.depth.max, k = 7)
formula[[7]] <- response ~ s(bot.temp, k = 7)+s(set.depth.max, k = 7)

formula[[8]] <- response ~ sst+s(bot.temp, k = 7)+s(set.depth.max, k = 7)


names(formula) <- c('base',
                    'sst','bottemp','depth',
                    'sst.bottemp','sst.depth','bottemp.depth',
                    'sst.bottemp.depth')

capgh_AIC <- data.frame(formula = names(formula), values = NA)
capgh_pars <- data.frame(formula = names(formula), values = NA)

# Fit model
for(name in 1:length(formula)){
  
  capgh_out = tinyVAST( data = capgh_data,
                        space_columns = c("Lon",'Lat'),
                        time_column = "year",
                        variable_column = "var",
                        
                        space_term = sem,
                        spacetime_term = dsem,
                        
                        formula = formula[[name]],
                        
                        family = binomial(link = "logit"), 
                        spatial_domain = mesh )
  
  
  print(AIC(capgh_out))
  capgh_AIC[name, 2] <- AIC(capgh_out)   
  capgh_pars[name, 2] <- length(capgh_out$opt$par)
  save.image(file = paste0("./Analysis/Capelin/CovariateSelection/GH/", names(formula)[name], "_capgh_out.RData"))
}

capgh_AIC 
capgh_pars



############## 
### Add length to best model



capgh_out = tinyVAST( data = capgh_data,
                      space_columns = c("Lon",'Lat'),
                      time_column = "year",
                      variable_column = "var",
                      
                      space_term = sem,
                      spacetime_term = dsem,
                      
                      formula = response ~ s(bot.temp, k = 7)+s(set.depth.max, k = 7)+lcat,
                      
                      family = binomial(link = "logit"), 
                      spatial_domain = mesh )



capgh_AIC[9, 2] <- AIC(capgh_out)   
print(paste('bottemp.depth.lcat', capac_out$opt$message, sep = ": "))
length(capgh_out$opt$par)

save.image(file = paste0("./Analysis/Capelin/CovariateSelection/GH/bottemp.depth.lcat_capgh_out.RData"))




# Check for convergence
for (name in 1:length(formula)) {
  load(paste0("./Analysis/Capelin/CovariateSelection/GH/", names(formula)[name], "_capgh_out.RData"))
  
  print(paste(names(formula)[name], capgh_out$opt$message, sep = ": "))
}


load("./Analysis/Capelin/CovariateSelection/GH/bottemp.depth.lcat_capgh_out.RData")
print(paste('bottemp.depth.lcat', capgh_out$opt$message, sep = ": "))

capgh_AIC[,'delta'] <- format(capgh_AIC[,2] - capgh_AIC[9,2], digits = 4)
capgh_AIC[9,1] <- 'bottemp.depth.lcat'




