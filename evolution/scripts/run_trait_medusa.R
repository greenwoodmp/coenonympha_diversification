rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(motmot) # for models of BW, OU, and EB evolution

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

#-----------------------------------------#
#### Function for running trait medusa ####
#-----------------------------------------#

b1 <- setNames(clim[,"bio1_mean"],clim$species)
ov <- intersect(names(b1),mcc$tip.label)
b1 <- b1[ov]
mt <- keep.tip(mcc,ov)

set.seed(123)
res <- transformPhylo.ML(phy=mt,y=as.matrix(b1),model="tm1")
res2 <- summary.traitMedusa(res)
resplot <- plot.traitMedusa.model(res2)

# Plot independent rates per branch
b1 <- setNames(clim[,"bio5_mean"],clim$species)
ov <- intersect(names(b1),mcc$tip.label)
b1 <- b1[ov]
mt <- keep.tip(mcc,ov)

res <- transformPhylo.ML(phy=mt,y=as.matrix(b1),model="free")
phytools::plotBranchbyTrait(mt,res$Rates,method="tips")
