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

# Setting up parallelized loops
library(foreach)
library(parallel)
library(doParallel)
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

# Source simple scripts for trait simulation
source(here("./evolution/scripts/functions_to_simulate_trait_evolution.R"))

#----------------------------------------#
#### Code for calculating error rates ####
#----------------------------------------#

model_comparer <- function(sim_model,tree, z0, sig2, alpha=NULL, delta=NULL, sim_n=1000){
  
  # Initialize a list to hold outputs
  #fits <- NULL
  
  fits <- foreach(i = 1:1:sim_n,.packages=c("phytools","geiger","here"))%dopar%{
    # Setup
    source(here("./evolution/scripts/functions_to_simulate_trait_evolution.R"), local = TRUE)
    models <- c("BM","OU","delta","white")
    
    ### Traits will be simulated along the given phylogeny according to the requested sim_model, which can be "BM", "ou", "delta", or "wn"
    trait_sim <- NULL
    if(sim_model=="BM"){
      #set.seed(i+z0)
      trait_sim <- simulate_bm_trait(tree, sig2=sig2, z0=z0) 
    } else if(sim_model=="OU"){
      #set.seed(i+mu)
      trait_sim <- simulate_ou_trait(tree, sig2=sig2, z0=z0, alpha=alpha) 
    } else if(sim_model=="delta"){
      #set.seed(i+delta)
      trait_sim <- simulate_delta_trait(tree, sig2=sig2, z0=z0, d=delta)
    } else if(sim_model=="white"){
      #set.seed(i+sig2)
      trait_sim <- simulate_wn_trait(tree, sig2=sig2, z0=z0)
    } else {
      print("Please provide a valid model for simulating traits")
    }
    
    # Now, we calculate the fit of the simulated trait to all of the test models
    
    model_fits <- NULL
    for(j in 1:length(models)){
      # Calculate the fit of a given model
      fit_result <- geiger::fitContinuous(phy=tree,dat=trait_sim,model=models[j])
      
      # Push the model AICc into a list
      model_fits[j] <- fit_result$opt$aicc
    }
    
    # Push the fit of each model to each simulated tree to the overarching results object
    unlist(model_fits)
    
    
  }
  
  return(fits)
  
}
  

#-----------------------------#
#### Set up before running ####
#-----------------------------#

### Prepare model parameters

# Define a list of models to be compared
models <- c("BM","OU","delta","white")

# For each model, populate the parameter values based on what is estimated for each of the 6 analyzed traits; the order is z0 (ancestral value), variance (sig2), alpha (strength of selection - OU model only), and delta (delta branch length conversion - delta model only)
# For each trait, values will be parameters will be added in the order BM, OU, D (delta), WN (white noise)
climate_pc1 <- list(c(-0.958,0.247,NULL,NULL),
                                    c(-0.993,0.580,0.177,NULL),
                                    c(-0.955,0.115,NULL,3),
                                    c(-0.997,1.489,NULL,NULL))
names(climate_pc1) <- models
climate_pc2 <- list(c(-0.501,0.303,NULL,NULL),
                    c(-0.015,0.601,0.138,NULL),
                    c(-0.124,0.141,NULL,3),
                    c(0.631,2.315,NULL,NULL))
names(climate_pc2) <- models
pattern_pc1 <- list(c(-0.678,0.447,NULL,NULL),
                    c(-0.221,0.812,0.120,NULL),
                    c(-0.224,0.216,NULL,3),
                    c(0.090,2.840,NULL,NULL))
names(pattern_pc1) <- models
pattern_pc2 <- list(c(0.707,0.511,NULL,NULL),
                    c(0.041,1.5,0.296,NULL),
                    c(0.442,0.227,NULL,3),
                    c(-0.084,2.502,NULL,NULL))
names(pattern_pc2) <- models
forewing_length <- list(c(1.824,0.004,NULL,NULL),
                    c(1.811,0.005,0.016,NULL),
                    c(1.803,0.004,NULL,1.349),
                    c(1.646,0.032,NULL,NULL))
names(forewing_length) <- models
hindwing_length <- list(c(1.449,0.003,NULL,NULL),
                        c(1.436,0.004,0.021,NULL),
                        c(1.430,0.002,NULL,1.420),
                        c(1.301,0.024,NULL,NULL))
names(hindwing_length) <- models
model_params <- list(climate_pc1,climate_pc2,pattern_pc1,pattern_pc2,forewing_length,hindwing_length)
names(model_params) <- c("climate_pc1","climate_pc2","pattern_pc1","pattern_pc2","forewing_length","hindwing_length")

#-----------------------------#
#### Running model fitting ####
#-----------------------------#

### Run the comparison for each set of traits, bearing in mind that parameters are listed in the order 1 - z0; 2 - sig2; 3 - mu; 4 - delta for each model
cl <- parallel::makeCluster(8) #I have 8 core 16 threads but use 14 here. Please edit this accordingly.
registerDoParallel(cl)

for(trait in names(model_params)){
  
  # Set the number of simulations
  sim_n=100
  
  # Get a unique seed for trait name
  seed.val <- sum(utf8ToInt(paste(trait)))
  set.seed(seed.val)
  
  
  bm <- model_comparer("BM",mcc,z0=model_params[[trait]][["BM"]][1],sig2=model_params[[trait]][["BM"]][2],sim_n=sim_n)
  print(paste("Done with BM for",trait))
  
  ou <- model_comparer("OU",mcc,z0=model_params[[trait]][["OU"]][1],sig2=model_params[[trait]][["OU"]][2],sim_n=sim_n,alpha=model_params[[trait]][["OU"]][3])
  print(paste("Done with OU for",trait))
  
  delta <- model_comparer("delta",mcc,z0=model_params[[trait]][["delta"]][1],sig2=model_params[[trait]][["delta"]][2],sim_n=sim_n,delta=model_params[[trait]][["delta"]][3])
  print(paste("Done with D for",trait))
  
  wn <- model_comparer("white",mcc,z0=model_params[[trait]][["white"]][1],sig2=model_params[[trait]][["white"]][2],sim_n=sim_n)
  print(paste("Done with WN for",trait))
  
  save(bm,ou,delta,wn,file=here(paste("./evolution/outputs/error_model_fits_",trait,".R",sep="")))
  
}

#-----------------------#
#### Process outputs ####
#-----------------------#


# Form a dataset for storing outputs
sim_test_out <- NULL

for(trait in names(model_params)){
  load(paste(here("."),"/evolution/outputs/error_model_fits_",trait,".R",sep=""))
  
  # Modify structure of outputs
  bm <- as.data.frame(do.call(rbind, bm))
  colnames(bm) <- c("BM","OU","D","WN")
  bm$true_model <- "BM"

  ou <- as.data.frame(do.call(rbind, ou))
  colnames(ou) <- c("BM","OU","D","WN")
  ou$true_model <- "OU"
  
  delta <- as.data.frame(do.call(rbind, delta))
  colnames(delta) <- c("BM","OU","D","WN")
  delta$true_model <- "D"
  
  wn <- as.data.frame(do.call(rbind, wn))
  colnames(wn) <- c("BM","OU","D","WN")
  wn$true_model <- "WN"
  
  # Combine outputs
  models_tested <- rbind(bm,ou,delta,wn)
  model_names <- c("BM","OU","D","WN")
  
  # Now count the number of times each model is within the accepted set (delta AIC <2) per simulation run
  # First, get the difference of each model to the best model with the lowest AIC
  models_tested$min_aic <- apply(models_tested[,1:4], 1, FUN = min, na.rm = TRUE)

  models_supported <- models_tested[,1:4] - models_tested$min_aic
  models_supported$true_model <- models_tested$true_model
  models_supported <- reshape2::melt(models_supported,variable.name="predicted_model",value.name="delta_AIC")

  models_supported <- models_supported %>% group_by(true_model,predicted_model) %>% summarize(best_predicted = sum(delta_AIC==0),
                                                                          within_set = sum(delta_AIC < 2))
  
  # Record the trait the simulation is for
  models_supported$trait <- trait
  
  sim_test_out <- rbind(sim_test_out,models_supported)
  
}

