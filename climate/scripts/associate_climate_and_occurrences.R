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
occ_clim <- cbind(occ[,8:9], raster::extract(current, occ[,8:9]))

# Remove ID column but add species column
occ_clim$species <- occ$species

#--------------#
#### Export ####
#--------------#

write.table(occ_clim[complete.cases(occ_clim),], file=here("./Climate/outputs/occurrences_and_climate.csv"),row.names = F, quote = F,sep=",")
