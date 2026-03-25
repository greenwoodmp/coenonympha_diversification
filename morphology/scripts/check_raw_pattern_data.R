rm(list=ls())

#----------------#
#### Preamble ####
#----------------#

# In this script, I take cleaned occurrence data for Coenonympha and plot species richness in large grid-cells across the globe
# Much of this work parallels the tutorial at https://rspatial.org/raster/cases/3-speciesdistribution.html

#------------------------#
#### Loading Packages ####
#------------------------#

library(here) # relative directory pointing
library(dplyr) # piping and table manipulation functions


#------------------------------------------#
#### Loading and preparing pattern data ####
#------------------------------------------#

# Load data and keep only the species and coordinate columns
patt <- read.csv(here("./morphology/wing_pattern_sampling.csv"))

#------------------------------------------------------#
#### Check species variability for  wing spot count ####
#------------------------------------------------------#

spot_counts <- patt %>%
  group_by(species,wing_surface,wing) %>%
  summarise(spot_count = mean(max_number_submarginal_ocelli),
            spot_var = var(max_number_submarginal_ocelli),
            spot_sd = sd(max_number_submarginal_ocelli))

spot_counts_hind <- spot_counts[spot_counts$wing=="hindwing",]


#---------------------------------------------------------#
#### Check species variability for  white band pattern ####
#---------------------------------------------------------#

band_cont_counts <- patt %>%
  group_by(species,wing_surface,wing) %>%
  summarise(spot_count = mean(postdiscal_white_band_continuous),
            spot_var = var(postdiscal_white_band_continuous),
            spot_sd = sd(postdiscal_white_band_continuous))

band_cont_counts_hind <- band_cont_counts[band_cont_counts$wing=="hindwing",]
