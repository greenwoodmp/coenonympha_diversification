rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(corrplot)

#-----------------#
#### Load Data ####
#-----------------#

# Load occurrence dataframe
occ <- read.csv(here("./occurrence_data/outputs/all_occ_data.csv"))

# Remove unwanted species, and samples from the "corra" dataset which seem to have inverted coordinates
unwanted <- c("Coenonympha inornata","Coenonympha symphita")
`%ni%` <- Negate(`%in%`)
occ <- occ[occ$species %ni% unwanted, ]
occ <- occ[occ$origin!="Corra",]

# Load in climate data
current <- terra::rast(list.files("~/PhD/coenonympha_distributions/Data wrangling/Raw data/Bioclim/wc2-5", pattern="*.bil$", full.names=T))

# Subsample climate data the variables that are most likely to influence butterfly distribution and biology (Pitteloud et al., 2017 - Climatic niche evolution...)
wanted_clim <- c("bio1","bio5","bio6","bio10","bio11","bio12","bio18","bio19")
current <- current[[wanted_clim]]

#---------------------------------------------#
#### Associate occurrence and climate data ####
#---------------------------------------------#

# Associate occurrence and climate raster data
occ_clim <- cbind(occ[,8:9], raster::extract(current, occ[,8:9]), rep(1, nrow(occ)))

# Remove ID column but add species column
occ_clim$species <- occ$species


#------------------------#
#### Correlation test ####
#------------------------#

# Calculate the correlation between each bioclim variable across all occurrences
cor_mat <- cor(occ_clim[complete.cases(occ_clim),4:11])

# Plot the correlation
corrplot(cor_mat, type="lower", diag=F, method="number")

#--------------#
#### Export ####
#--------------#

cairo_pdf(filename=here("./Climate/outputs/bioclim_correlations.pdf"),height=4,width=4)
corrplot(cor_mat, type="lower", diag=F, method="number")
dev.off()
