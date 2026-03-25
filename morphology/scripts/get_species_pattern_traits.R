rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here) # automatic file pointing
library(dplyr) # advanced dataset manipulation
library(ggplot2) # plotting
library(reshape2) # for melt function
library(ape) # for phylogeny reading and manipulation
library(ggtree) # for phylogeny plotting
library(grid) # for viewport function
library(geomorph) # Read in tps
library(data.table) # for rbind.fill

#-----------------#
#### Load Data ####
#-----------------#

# use geomorph package to read in tps files, do it in a loop so that a dataframe can be constructed
# Note that the landmarks are automatically multiplied by their associated scale value, and that reach row in the output is a different landmark point

# Spot TPS file
spot_tps <- readland.tps(here("./morphology/ventral_subsample_spots/ventral_randomized_spots.TPS"), specID="imageID")

# Coded pattern traits
patt <- read.csv(here("./morphology/wing_pattern_sampling.csv"))

# Read in the phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

#-------------------------#
#### Process Spot Data ####
#-------------------------#

# Calculate the distance between landmarks on the wings to return a wing length
# Write a function for this, which automatically assumes only four landmarks are present and the distance between them is a desired output
# Note the first two landmarks measure the length across the largest forewing spot, while the second pair measure the distance across the largest hindwing spot

spot_landmark_distance <- function(tps, wingsurface){
  
  # Find coordinate of the first landmark using array methods (because the tps object is an array); it is accessed using [ROW, COLUMN, INDEX], where each row is a landmark with x and y coordinates over 2 columns, and the matrix contains an index for every marked specimen
    
  # We'll loop over the specimens; checking the 3rd value in a dims() call will tell us how many samples (separate arrays) there are in the multiarray tps file
  samples <- dim(tps)[3]
  
  # Make a null object to hold the sample names and output lengths
  specimen <- NULL
  wing_length <- NULL
  
  for(i in 1:samples){
    # The sample name can be extracted from the list of 3rd element array names at the current index
    sample_name <- dimnames(tps)[[3]][i]
    
    # Push the name into the dataframe
    specimen[i] <- sample_name
    
    # Calculate wing length as the distance between the two points

    # Point 1; forewing spot
    x11 <- tps[1, 1, i]
    y11 <- tps[1, 2, i]
    
    # Point 2; forewing spot
    x12 <- tps[2, 1, i]
    y12 <- tps[2, 2, i]
    
    # Distance; forewing
    dist_fore <- sqrt((x11-x12)^2+(y11-y12)^2)
    
    # Point 1; hindwing spot
    x21 <- tps[3, 1, i]
    y21 <- tps[3, 2, i]
    
    # Point 2; hindwing spot
    x22 <- tps[4, 1, i]
    y22 <- tps[4, 2, i]
    
    # Distance; hindwing spot
    dist_hind <- sqrt((x21-x22)^2+(y21-y22)^2)
    
    # Push distances into the wing length object
    wing_length[[i]] <- data.frame("forewing_spot"=dist_fore,
                                   "hindwing_spot"=dist_hind)
  }
  
  names(wing_length) <- dimnames(tps)[[3]]
  
  print(wing_length)
  # Reconstitute the dataframe using rbindlist
  dat <- rbind.fill(wing_length)
  dat$label <- dimnames(tps)[[3]]
  return(dat)
}

## Recover dataframes, also reconstiting important columbs from the name of each array

# Spot length
spot_dat <- spot_landmark_distance(spot_tps)

# When spots are absent, markers are placed extremely far apart (>5cm), and should be filtered out or replaced with zeros; the longest total wing length is ca. 2.2 cm, so we can be certain the spot size never actually exceeds 5cm
spot_dat$forewing_spot[spot_dat$forewing_spot>=5] <- 0
spot_dat$hindwing_spot[spot_dat$hindwing_spot>=5] <- 0


# Rename any instance of macromma to cephalidarwiniana
spot_dat$species <- gsub("macromma","cephalidarwiniana",spot_dat$species)
patt$species <- gsub("macromma","cephalidarwiniana",patt$species)
#----------------------------#
#### Process Pattern Data ####
#----------------------------#

## Reconstitute the data frame into a wide format where each wing surface (dorsal/ventral) and wing (fore/hind) has its own set of measurements for postdiscal white band presence (wbp), white band continuous (wbc), sliver line presence (slp), max ocelli (mo), and max blind ocelli (bo) 
colnames(patt) <- c("ID","genus","species","wing_surface","wing","wbp","wbc","slp","mo","bo")

# Pivot wider over the wing column
wide_patt <- patt %>% pivot_wider(names_from=c("wing"), values_from=c("wbp","wbc","slp","mo","bo"))

#----------------------#
#### Summarize data ####
#----------------------#

# Can only do this now for the spot data, as the pattern data must first be computed via PCoA before a multivariate value can be extracted

# Get the number of entries (n), mean, and SD per species
spot_summary_counts <- spot_dat %>%
  group_by(species)%>% 
  tally()
spot_summary_vars <- spot_dat[,c(4,1,2)] %>%
  group_by(species)%>%
  summarise_all(list(mean = ~mean(.,na.rm=TRUE), sd = ~sd(.,na.rm=TRUE)))


# Merge the dataframes and calculate standard error from the standard deviation and count
spot_summary <- left_join(spot_summary_counts, spot_summary_vars)%>%   group_by(species)%>%
  mutate(across(ends_with("_sd"),list(se=~./sqrt(n))))

# Rename the standard error columns to drop "sd"
names(spot_summary) <- gsub("_sd_se","_se",names(spot_summary))

#-------------------#
#### Export Data ####
#-------------------#

# Replace PAL and NEA string patterns to match other datasets
spot_summary$species <- gsub("-nea","_NEA",spot_summary$species)
spot_summary$species <- gsub("-pal","_PAL",spot_summary$species)
spot_summary$species <- gsub("^","Coenonympha ",spot_summary$species)

write.table(spot_summary,file=here("./morphology/outputs/spot_lengths.csv"),row.names = F, quote = F,sep=",")

# Then combine the spot data and the pattern data to be exported for PCoA

# Leading zeros are absent from ID labels in wide_patt for some reason; drop them in spot_dat as well and drop the label column of spot_dat
spot_dat_int <- spot_dat[,-3]
spot_dat_int$ID <- gsub("_0*","_",spot_dat_int$ID)
comb <- left_join(wide_patt,spot_dat_int, by=c("ID","species"))

write.table(comb,file=here("./morphology/outputs/patterns_together.csv"),row.names = F, quote = F,sep=",")
