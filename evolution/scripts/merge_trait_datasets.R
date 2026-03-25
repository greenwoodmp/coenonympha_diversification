rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(phytools)

#-----------------#
#### Load Data ####
#-----------------#

## Load in the climate data for each species, removing Oressinoma accessions
clim <- read.csv(here("./climate/outputs/species_clim.csv"))
clim <- clim[,-2]

clim_pca <- read.csv(here("./climate/outputs/climate_pca.csv"))
clim_pca <- clim_pca[,-2]
names(clim_pca) <- c("species","cX1_mean","cX2_mean","cX1_sd","cX2_sd","cX1_se","cX2_se")
  
## Load in the wing length data for each species
wingl <- read.csv(here("./morphology/outputs/wing_lengths.csv"))
wingl <- wingl[,-2]

## Load in the pattern data
patt <- read.csv(here("./morphology/outputs/pattern_species.csv"))
patt <- patt[,-2]

#------------------#
#### Merge Data ####
#------------------#

# Pull all datasets together
all <- full_join(clim,clim_pca, by="species")
all <- full_join(all,wingl, by="species")
all <- full_join(all,patt, by="species")

# Remove outgroups
all <- all[-c(grep("Oressinoma",all$species)),]

#--------------#
#### Export ####
#--------------#

write.table(all, file=here("./evolution/outputs/all_traits.csv"),row.names = F, quote = F,sep=",")
