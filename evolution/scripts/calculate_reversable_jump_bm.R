rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(geiger) # for models of BW, OU, and EB evolution
library(data.table) # to convert nested lists into dataframes
library(kableExtra) # for making output tables

#-----------------#
#### Load Data ####
#-----------------#

## Load in the MCC phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

## Load in the posterior trees, and subsample to keep 1000
post <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined.trees"))

set.seed(123)
sample <- sample(1:length(post),1000,replace = F)
post <- post[sample]

# Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))

## Load in the climate data for each species, removing Oressinoma accessions
clim <- read.csv(here("./climate/outputs/species_clim.csv"))
clim <- clim[-grep("Oressinoma",clim$species),]

## Load in the wing length data for each species
wingl <- read.csv(here("./morphology/outputs/wing_lengths.csv"))

# remove myops, which is problematic for now as we only have 1 sample
wingl <- wingl[-which(wingl$species=="Coenonympha myops"),]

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
post <- lapply(post, function(x) rename_tips(x))

# Combine the mcc tree with the posterior tree list, placing it at the end
all_trees <- post
all_trees[[length(post)+1]] <- mcc
names(all_trees)[length(post)+1] <- "MCC"

#--------------------------------------------------#
#### Prepare a function to calculate model fits ####
#--------------------------------------------------#

# A function will be written to calculate the BM, OU, and EB model fits for continuous traits that finds the intersect of names in datasets and trees so it can be done programmatically when the species with missing data change between trait datasets

# This function will format the trait data (assuming a dataframe of several traits is passed to it) to the format expected by fitContinuous() - which calculates the statistics of interest. The format is a single column of the trait data with the species as row names

# The inputs are a phylo object (tree), trait dataframe with species names matching those in the tree (trait_dataset), a text string for identifying the trait to be considered (desired_trait), a text string indicating the column of standard errors of the mean for the trait (trait_se), and a text string indicating the test (i.e., BM/OU/EB) to be applied (method)
calculate_evo_fits <- function(tree, trait_dataset, desired_trait, trait_se, model){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  trait_se <- setNames(trait_dataset[,trait_se],trait_dataset$species)
  
  # Remove any cases of missing data
  trait <- trait[!is.na(trait)]
  trait_se <- trait_se[!is.na(trait_se)]
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(tree$tip.label, names(trait))
  
  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]
  trait_se <- trait_se[names(trait_se) %in% overlaps]
  
  # Run the test
  result <- fitContinuous(phy=tree,dat=trait,SE=trait_se,model=model)
  return(result)
}
          
#-------------------------------------------#
#### Reversible jump models of evolution ####
#-------------------------------------------#

# Pass the function a tree, trait set, and desired trait statistic columns with the desired jump model
# Also give a seed for reproducibility
# And set a number of samplings
run_bmrj <- function(tree, trait_dataset, desired_trait, trait_se, model, seed, sampling){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  trait_se <- setNames(trait_dataset[,trait_se],trait_dataset$species)
  
  # Remove any cases of missing data
  trait <- trait[!is.na(trait)]
  trait_se <- trait_se[!is.na(trait_se)]
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(tree$tip.label, names(trait))
  
  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]
  trait_se <- trait_se[names(trait_se) %in% overlaps]
  
  ## Run the test, setting the output name with a paste function
  
  # Determine the sampling frequency required to have 1000 samples from the posterior
  sampfreq <- sampling/1000
  
  # Set seed value for reproducibility
  set.seed(seed)
  rjmcmc.bm(tree, trait, SE=trait_se, ngen = sampling, samp = sampfreq, type = model, filebase=paste(desired_trait,model,sep="."))
}

## Climate information

clim_res <- NULL
traits_clim <- c("bio1","bio5","bio6","bio10","bio11","bio12","bio18","bio19")

for(i in 1:length(traits_clim)){
  
  
  run_bmrj(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="bm",124,10000000)
  run_bmrj(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="rbm",125,10000000)
  run_bmrj(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="jump-bm",127,10000000)
  
}

## Wing length information
wl_res <- NULL
traits_wl <- c("hwl","fwl")

for(i in 1:length(traits_wl)){
  
  
  run_bmrj(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="bm",121,10000000)
  run_bmrj(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="rbm",128,10000000)
  run_bmrj(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="jump-bm",129,10000000)
  
}
