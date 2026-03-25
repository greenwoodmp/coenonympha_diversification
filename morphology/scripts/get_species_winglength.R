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

#-----------------#
#### Load Data ####
#-----------------#

# use geomorph package to read in tps files, do it in a loop so that a dataframe can be constructed
# Note that the landmarks are automatically multiplied by their associated scale value, and that reach row in the output is a different landmark point

# Hindwing (hw) length data
hw_tps <- readland.tps(here("./morphology/ventral_subsample/ventral_sub_length_randomized.TPS"), specID="imageID")

# Forewing (fw) length data; has been edited to exclude 2 dud samples
fw_tps <- readland.tps(here("./morphology/dorsal_subsample/dorsal_sub_length_randomized_edit.TPS"), specID="imageID")

# Read in the phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

#--------------------#
#### Process Data ####
#--------------------#

# Calculate the distance between landmarks on the wings to return a wing length
# Write a function for this, which automatically assumes only two landmarks are present and the distance between them is a desired output

landmark_distance <- function(tps, wingsurface){
  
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

    # Point 1
    x1 <- tps[1, 1, i]
    y1 <- tps[1, 2, i]
    
    # Point 2
    x2 <- tps[2, 1, i]
    y2 <- tps[2, 2, i]
    
    # Distance
    dist <- sqrt((x1-x2)^2+(y1-y2)^2)
    
    # Push distance into the wing length object
    wing_length[i] <- dist
  }
  
  # Turn the output into a dataframe, naming the wing length column depending on the current wing surface
  # I actually ma
  if(wingsurface=="forewing"){
    dat <- data.frame(specimen_label=specimen,
                      fwl=wing_length)
    return(dat)
  }else if(wingsurface=="hindwing"){
    dat <- data.frame(specimen_label=specimen,
                      hwl=wing_length)
    return(dat)
  }
}

## Recover dataframes, also reconstiting important columbs from the name of each array

# Forewing
fwl_dat <- landmark_distance(fw_tps,"forewing")
fwl_dat$ID <-gsub(".*_dorsal_","",fwl_dat$specimen_label)


# Hindwing

hwl_dat <- landmark_distance(hw_tps,"hindwing")
hwl_dat$ID <-gsub(".*_ventral_","",hwl_dat$specimen_label)

## Let join using the bigger database as a start (if there are any missing values one dataset will be smaller than the other)

wingset <- left_join(hwl_dat,fwl_dat[,c("ID","fwl")], by="ID")

wingset$species <- gsub("_ventral_.*","",wingset$specimen_label)

# Rename any instance of macromma to cephalidarwiniana
wingset$species <- gsub("macromma","cephalidarwiniana",wingset$species)

#----------------------#
#### Summarize data ####
#----------------------#

# Get the number of entries (n), mean, and SD per species
wingset_summary_counts <- wingset %>%
  group_by(species)%>% 
  tally()
wingset_summary_vars <- wingset[,c(2,4,5)] %>%
  group_by(species)%>%
  summarise_all(list(mean = ~mean(.,na.rm=TRUE), sd = ~sd(.,na.rm=TRUE)))


# Merge the dataframes and calculate standard error from the standard deviation and count
wingset_summary <- left_join(wingset_summary_counts, wingset_summary_vars)%>%   group_by(species)%>%
  mutate(across(ends_with("_sd"),list(se=~./sqrt(n))))

# Rename the standard error columns to drop "sd"
names(wingset_summary) <- gsub("_sd_se","_se",names(wingset_summary))


# Assess the mean difference amongst species
hwl_dist <- dist(wingset_summary$hwl_mean)
hwl_dist_mean <- mean(dist(wingset_summary$hwl_mean), na.omit=T)
fwl_dist <- dist(wingset_summary$fwl_mean)
fwl_dist_mean <- mean(dist(wingset_summary$fwl_mean), na.omit=T)

heatmap(hwl_dist, Rowv = as.dendrogram(row_clust), Colv = as.dendrogram(col_clust), labRow = FALSE, labCol = FALSE)

#-------------------#
#### Export Data ####
#-------------------#

# Replace PAL and NEA string patterns to match other datasets
wingset_summary$species <- gsub("-nea","_NEA",wingset_summary$species)
wingset_summary$species <- gsub("-pal","_PAL",wingset_summary$species)
wingset_summary$species <- gsub("^","Coenonympha ",wingset_summary$species)

write.table(wingset_summary,file=here("./morphology/outputs/wing_lengths.csv"),row.names = F, quote = F,sep=",")
