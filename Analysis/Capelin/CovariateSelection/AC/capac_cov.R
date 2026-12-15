library(tidyverse)
library(tinyVAST)
library(fmesher)
library(sf)



data <- read.csv("./Data/Stom_VAST_data.csv")

capac_data <- filter(data, alt.name == "Atlantic cod" & length > 17 & bot.temp < 3.9 & set.depth.max < 416 & sst < 9.86) %>% 
  mutate(lcat = as.factor(ifelse(length < 46, "Medium", "Large")))

# Define mesh
mesh = fm_mesh_2d( read.csv("./Data/BT_VAST_data.csv")[,c('Lon','Lat')], cutoff = 0.5 )





# Define what variable grouping by (name of response variable)
capac_data$var <- "response"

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

formula[[8]] <- response ~  sst+s(bot.temp, k = 7)+s(set.depth.max, k = 7)


names(formula) <- c('base',
                    'sst','bottemp','depth', 
                    'sst.bottemp','sst.depth','bottemp.depth',
                    'sst.bottemp.depth')

capac_AIC <- data.frame(formula = names(formula), values = NA)
capac_pars <- data.frame(formula = names(formula), values = NA)

# Fit model
for(name in 1:length(formula)){
  
  capac_out = tinyVAST( data = capac_data,
                        space_columns = c("Lon",'Lat'),
                        time_column = "year",
                        variable_column = "var",
                        
                        space_term = sem,
                        spacetime_term = dsem,
                        
                        formula = formula[[name]],
                        
                        family = binomial(link = "logit"), 
                        spatial_domain = mesh )
  
  
  print(AIC(capac_out))
  capac_AIC[name, 2] <- AIC(capac_out)   
  capac_pars[name, 2] <- length(capac_out$opt$par)
  save.image(file = paste0("./Analysis/Capelin/CovariateSelection/AC/", names(formula)[name], "_capac_out.RData"))
}

capac_AIC 
capac_pars


############## 
### Add length to best model



capac_out = tinyVAST( data = capac_data,
                      space_columns = c("Lon",'Lat'),
                      time_column = "year",
                      variable_column = "var",
                      
                      space_term = sem,
                      spacetime_term = dsem,
                      
                      formula = response ~ s(bot.temp, k = 7)+s(set.depth.max, k = 7)+lcat,
                      
                      family = binomial(link = "logit"), 
                      spatial_domain = mesh )



capac_AIC[9, 2] <- AIC(capac_out)   
length(capac_out$opt$par)

save.image(file = "./Analysis/Capelin/CovariateSelection/AC/bottemp.depth.lcat_capac_out.RData")




# Check for convergence
for (name in 1:length(formula)) {
  load(paste0("./Analysis/Capelin/CovariateSelection/AC/", names(formula)[name], "_capac_out.RData"))
  
  print(paste(names(formula)[name], capac_out$opt$message, sep = ": "))
}


load("./Analysis/Capelin/CovariateSelection/AC/bottemp.depth.lcat_capac_out.RData")
print(paste('bottemp.depth.lcat', capac_out$opt$message, sep = ": "))

capac_AIC[,'delta'] <- format(capac_AIC[,2] - capac_AIC[9,2], digits = 5)
capac_AIC[9,1] <- 'bottemp.depth.lcat'


