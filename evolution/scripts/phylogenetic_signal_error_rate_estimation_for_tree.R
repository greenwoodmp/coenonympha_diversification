rm(list=ls())

#---------------#
#### Preface ####
#---------------#

# Small phylogenies may have less power to detect phylogenetic signal in traits and select between modes of trait diversification.
# This can be because there is simply not enough sampling, or because of errors in tree reconstruction (branch lengths/topology), or because of errors in trait estimation
# To test whether, at least, the first of these issues can be excluded, I will assess the false positive and negative rates for traits reconstructed on the MCC tree, either randomly (for testing type 1 error) or under brown motion (type 2 error).
# I will frame these tests within the bounds of trait variation observed in our data, as more variable traits may be more challenging for signal detection methods
# I will use one-tailed approach to assessing signifiacance, asking how frequently tests are returned as significant under a random model (type 1 error) or as nonsignificant under a brownian motion model (type 11 error)

#------------------------#
#### Loading Packages ####
#------------------------#
library(here) # automatic file pointing
library(dplyr) # advanced dataset manipulation
library(ggplot2) # plotting
library(ape) # for phylogeny reading and manipulation
library(phytools)

#-----------------#
#### Load Data ####
#-----------------#

# Load in species patterns
spe_clim <- read.csv(here("./climate/outputs/climate_pca_phylo.csv"))
spe_clim <- spe_clim[,c("species","Axis1","Axis2")]
spe_clim<- spe_clim[complete.cases(spe_clim),]
#spe_clim<- spe_clim[,-1]

# Read in the phylogeny
load(here("./evolution/outputs/all_trees.R"))
mcc <- all_trees[[1001]]
post_trees <- all_trees[-1001]
  
# Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))

#-------------------------#
#### Type I error rate ####
#-------------------------#

## I will craft a function that can take as input a tree on which to calculate random ancestral states, an ancestral value for that trait distribution, and a relative standard deviation (sd/mean) for the trait 

tree_type_I <- function(tree, z0, rsig, sim_n=1000){
  ### I will reconstruct a trait based on a star phylogeny, such that only the random part of brownian motion and not the phylogenetic covariance matrix contributes to the traits distribution
  
  # Give the tree relative branch lengths
  tree$edge.length <- tree$edge.length/max(tree$edge.length)
    
  # Make a star tree following Revell (http://blog.phytools.org/2011/03/creating-star-phylogeny.html), and then assign all branches the crown height
  n <- length(tree$tip.label)
  edge<-matrix(NA,n,2)
  edge[,1]<-n+1; edge[,2]<-1:n
  
  star_tree<-list(edge=edge,
                 edge.length=rep(1,length(edge[,1])),
                 Nnode=1,
                 tip.label=as.vector(mcc$tip.label))
  class(star_tree)<-"phylo"
  
  # Simulate trait distributions along the star tree
  # Define a variance for the BM parameter and starting value. For the function, sd relative to mean is provided and we can use this to recover sig2 for the trait estimation
  av <- z0
  sig <- rsig*av
  sig2 <- sig*sig

  
  # Simulate a random trait several times
  random_traits <- NULL
  sim_n <- sim_n
  for(i in 1:sim_n){
    set.seed(i)
    random_traits[[i]]  <- fastBM(star_tree, sig2=sig2, a=av)
  }
  
  ### Now, random trait values will be imposed on the actual tree structure, and we can observe how often we have a significant result despite a negative signal
  type_1_err_k <- NULL
  type_1_err_lambda <- NULL
  
  # Loop through the randomly generated traits, testing for signal against the original MCC tree using the trait values from the randomized, star MCC tree
  for(i in 1:length(random_traits)){
    set.seed(i)
    type_1_err_k[[i]]  <- phylosig(tree, x=random_traits[[i]], method="K", nsim=1000, test=TRUE)
    type_1_err_lambda[[i]]  <- phylosig(tree, x=random_traits[[i]], method="lambda", nsim=1000, test=TRUE)
  }
  
  # Get the P value of each test, which will be used to define the false positive rate per model
  type_1_err_k_p <- unlist(lapply(type_1_err_k, '[[',2))
  type_1_err_lambda_p <- unlist(lapply(type_1_err_lambda, '[[',4))
  
  # Calculate the type I error rate by the number of false positives (P<0.05)
  type_1_err_k_rate <- length(which(type_1_err_k_p<0.05))/sim_n
  type_1_err_lambda_rate <- length(which(type_1_err_lambda_p<0.05))/sim_n
  
  dat <- data.frame(type_I_k=type_1_err_k_rate,type_I_lambda=type_1_err_lambda_rate)
  return(dat)
}


post_test <- lapply(post_trees[1:1000],function(x) tree_type_I(x, -0.958, 0.247, sim_n = 1))

mcc_test <- tree_type_I(mcc, -0.958, 0.247, sim_n = 1000)




#--------------------------#
#### Type II error rate ####
#--------------------------#

### I will reconstruct a trait based on a the actual phylogeny, phylogenetic signal is definitely present in every trait

# Simulate traits with phylogenetic signal several times; set the sig2 to what is estimated under a BM model for the current trait 
sig2 <- 0.247 # the variance across the trait
av <- -0.958 # the starting value, z0

sig_traits <- NULL
sim_n <- 1000
for(i in 1:sim_n){
  set.seed(i)
  sig_traits[[i]]  <- fastBM(mcc, sig2=sig2, a=av)
}


### Now, BM trait values will be imposed on the actual tree structure, and we can observe how often we have a significant result despite a negative signal
type_2_err_k <- NULL
type_2_err_lambda <- NULL

# Loop through the randomly generated traits, testing for signal against the original MCC tree using the trait values from the randomized, star MCC tree
for(i in 1:length(sig_traits)){
  set.seed(i)
  type_2_err_k[[i]]  <- phylosig(mcc, x=sig_traits[[i]], method="K", nsim=1000, test=TRUE)
  type_2_err_lambda[[i]]  <- phylosig(mcc, x=sig_traits[[i]], method="lambda", nsim=1000, test=TRUE)
}

# Get the P value of each test, which will be used to define the false positive rate per model
type_2_err_k_p <- unlist(lapply(type_2_err_k, '[[',2))
type_2_err_lambda_p <- unlist(lapply(type_2_err_lambda, '[[',4))

# The false positive rate
length(which(type_2_err_k_p<0.05))
length(which(type_2_err_lambda_p<0.05))
