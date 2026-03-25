rm(list=ls())

#---------------#
#### Preface ####
#---------------#

# I want to prepare the MCC and posterior probability trees once and keep them for future scripts. This includes trimming away the outgroup Oressinoma taxa, and renaming the tips in all trees to match consistent species labels in the trait data

#------------------------#
#### Loading Packages ####
#------------------------#

library(here)
library(dplyr)
library(ape)
library(ggtree)
library(ggplot2)
library(aplot) # for aligning ggtree and adjacent plot labels

#-----------------#
#### Load Data ####
#-----------------#

## Load in the MCC phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

## Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))

## Load trait data
trait_data <- read.csv(here("./climate/outputs/climate_pca_all_pos.csv"))

#--------------------------#
#### Prepare trait data ####
#--------------------------#

# Get the interquartile range for each variable by species
bio1_uiqr <- aggregate(bio1 ~ species, trait_data, function(x) quantile(x,0.75))
bio1_liqr <- aggregate(bio1 ~ species, trait_data, function(x) quantile(x,0.25))

#--------------------------#
#### Rename phylogenies ####
#--------------------------#

# Using a function from another script for ease
rename_tips <- function(tree){
  tips_fit <- data.frame(tree$tip.label)
  colnames(tips_fit) <- "Accession"
  tips_fit <- left_join(tips_fit,
                        accession_data,
                        by="Accession")
  tree$tip.label <- tips_fit$Name_full
  return(tree)
}

mcc <- rename_tips(mcc)


#----------------------------------------------#
#### Trim outgroups and species not in data ####
#----------------------------------------------#

# Make a subset of just the PC1 and PC2 axes for traits
trait_clim <- trait_data[complete.cases(trait_data),]

# Get species in trait data and tree
overlaps <- intersect(mcc$tip.label,trait_clim$species)

# Subset the MCC tree to only keep species with data
sub_mcc <- keep.tip(mcc,overlaps)
trait_clim <- trait_clim[trait_clim$species%in%overlaps,]

#----------------------------------------#
#### Plot tree with data alongside it ####
#----------------------------------------#

# Tree plot 
p <- ggtree(sub_mcc) + geom_tiplab(align=TRUE) + hexpand(.01)

# Data plots
temp <- ggplot(data=trait_clim)+
  theme(panel.border = element_rect(colour="black",fill=NA))+
  geom_point(aes(y=species,x=bio1_mean))+
  geom_segment(aes(y=species,yend=species,x=bio1_mean-2*bio1_sd,xend=bio1_mean+2*bio1_sd),size=3,col="firebrick")+
  xlab("bio1 (Mean Temp.)")

prec <- ggplot(data=trait_clim)+
  theme(panel.border = element_rect(colour="black",fill=NA))+
  geom_point(aes(y=species,x=bio12_mean))+
  geom_segment(aes(y=species,yend=species,x=bio12_mean-2*bio12_sd,xend=bio12_mean+2*bio12_sd),size=3,col="blue")+
  xlab("bio1 (Mean Temp.)")

# Visualize trait data with bars and align them based on tree structure
p+ geom_facet(panel = "bio1 (Temp.)", data = trait_clim, mapping=aes(x = bio1_mean-bio1_sd,xend=bio1_mean+bio1_sd),geom=geom_segment, size=2) +
  geom_facet(panel = "bio12 (Prec.)", data = trait_clim, mapping=aes(x = bio12_mean-bio12_sd,xend=bio12_mean+bio12_sd),geom=geom_segment, size=2) +
  theme_tree2(legend.position=c(.05, .85))

p+ geom_facet(panel = "PC1 (Temp.)", data = trait_clim, mapping=aes(x = pX1_mean-pX1_sd,xend=pX1_mean+pX1_sd),geom=geom_segment, size=2) +
  geom_facet(panel = "PC2 (Prec.)", data = trait_clim, mapping=aes(x = pX2_mean-pX2_sd,xend=pX2_mean+pX2_sd),geom=geom_segment, size=2) +
  theme_tree2()

#--------------#
#### Export ####
#--------------#

save(all_trees,file=here("./evolution/outputs/all_trees.R"))
