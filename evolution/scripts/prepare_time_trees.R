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

#----------------------#
#### Trim outgroups ####
#----------------------#

# Remove Oressinoma accessions
all_trees <- lapply(all_trees, function(x) drop.tip(x, c("Oressinoma typhla","Oressinoma sorina")))

#--------------#
#### Export ####
#--------------#

save(all_trees,file=here("./evolution/outputs/all_trees.R"))

# write out separate files, separating the MCC tree (last in list) from the posteriors
write.tree(all_trees[1:length(all_trees)-1],file=here("./evolution/outputs/posterior.tre"))
write.tree(all_trees[length(all_trees)],file=here("./evolution/outputs/MCC.tre"))
