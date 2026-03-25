rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr) # data frame manipulations
library(geiger) # for models of BW, OU, and EB evolution
library(ape) # tree manipulations

#-----------------#
#### Load Data ####
#-----------------#

## Load in trees; the MCC phylogeny is the last one in the list
load(here("./evolution/outputs/all_trees.R"))

## Load in the climate data for each species, removing Oressinoma accessions
clim <- read.csv(here("./climate/outputs/species_clim.csv"))
clim <- clim[-grep("Oressinoma",clim$species),]

## Load in the wing length data for each species
wingl <- read.csv(here("./morphology/outputs/wing_lengths.csv"))

# remove myops, which is problematic for now as we only have 1 sample
wingl <- wingl[-which(wingl$species=="Coenonympha myops"),]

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


#----------------------------------------------------#
#### Calculate fits to models of evolution on MCC ####
#----------------------------------------------------#

ct <- setNames(clim$bio12_mean, clim$species)
mt <- all_trees$MCC

ov <- intersect(names(ct),mt$tip.label)
mt <- keep.tip(mt,ov)
ct <- ct[names(ct)%in%ov]

x<-dtt(mt,ct,CI=0.95,nsim=1000,calculateMDIp=TRUE)

## Climate information

clim_res <- NULL
traits_clim <- c("bio1","bio5","bio6","bio10","bio11","bio12","bio18","bio19")

for(i in 1:length(traits_clim)){
  
  
  bm_res <- calculate_evo_fits(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="BM")
  ou_res <- calculate_evo_fits(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="OU")
  delta_res <- calculate_evo_fits(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="delta")
  wn_res <- calculate_evo_fits(mcc,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),model="white")
  
  # Push results into the initialized list, naming them as we go
  clim_res[[paste(traits_clim[i],"_BM",sep="")]] <- list(bm_res$opt)
  clim_res[[paste(traits_clim[i],"_OU",sep="")]] <- list(ou_res$opt)
  clim_res[[paste(traits_clim[i],"_D",sep="")]] <- list(delta_res$opt)
  clim_res[[paste(traits_clim[i],"_WN",sep="")]] <- list(wn_res$opt)
  
}

## Wing length information
wl_res <- NULL
traits_wl <- c("hwl","fwl")

for(i in 1:length(traits_wl)){
  
  bm_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="BM")
  ou_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="OU")
  delta_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="delta")
  wn_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="white")
  
  # Push results into the initialized list, naming them as we go
  wl_res[[paste(traits_wl[i],"_BM",sep="")]] <- list(bm_res$opt)
  wl_res[[paste(traits_wl[i],"_OU",sep="")]] <- list(ou_res$opt)
  wl_res[[paste(traits_wl[i],"_D",sep="")]] <- list(delta_res$opt)
  wl_res[[paste(traits_wl[i],"_WN",sep="")]] <- list(wn_res$opt)
  
}

## Merge the all the trait outputs so we can tabulate them together
trait_res <- append(clim_res,wl_res)

# Convert each sublist into a dataframe
trait_res_dat <- lapply(trait_res, data.frame, stringsAsFactors = FALSE)

# And then merge them together, allowing for nonuniversal variables to be kept (e.g., keeping the attraction parameter a which is only in the OU model)
trait_res_dat <- rbindlist(trait_res_dat, fill=TRUE)

# Enforce the test and trait names
trait_res_dat$model <- gsub(".*_","",names(trait_res))
trait_res_dat$trait <- gsub("_.*","",names(trait_res))

# Calculate deltaAIC for models per trait
trait_res_dat <- trait_res_dat %>%
  group_by(trait) %>%
  mutate(deltaaicc=aicc-min(aicc))

#--------------------------#
#### Tabulating results ####
#--------------------------#

## Prepare table formatting
# Separate traits by type
trait_res_dat$type <- trait_res_dat$trait
trait_res_dat$type[grep("bio",trait_res_dat$type)] <- "Climate"
trait_res_dat$type[grep("wl",trait_res_dat$type)] <- "Wing Morphology"

# Drop the method and K columns (by omission) for tabulation and reorder the columns
trait_res_tab <- trait_res_dat[,c("type","trait","model","sigsq","z0","alpha","delta","lnL","deltaaicc")]

# Round numbers to 3 significant figures; use options call to disable scientific notation
trait_res_tab <- trait_res_tab %>% 
  mutate_if(is.numeric, signif, digits=3)

# Convert NA to dash in the alpha column
trait_res_tab$alpha[is.na(trait_res_tab$alpha)] <- "-"

# Set numerics to not print in scientific format
options(scipen = 999)

## Draw table
trait_res_tab[trait_res_tab$model!="EB",] %>%
  kbl(caption = "Table X. Comparison of the fit of three models of continuous trait evolution to climate and morphological trait data of $Coenonympha$ butterflies. The Brownian Motion (BM) consideres that traits evolve along a tree under a random walk process, ensuring nonindependence of trait values between closely related species. The Ornstein Uhlenbeck (OU) model also considers nonindependence of trait evolution along the phylogeny but expects that traits evolve around some optimal value with a particular strength of attraction ($\\alpha$) rather than randomly. The white-noise (WN) model predicts that traits evolve randomly with no dependence along the tree.  For the BM and OU models, the estimated rate of trait evolution ($\\sigma^2$) describes how rapidly traits change around the mean trait value ($\\theta$). For the WN model, $\\sigma^2$ and $\\theta$ define the variance and mean, respectively, of a distribution from which trait values are randomly sampled. Corrected Akaike information criterion  values are compared between models, relative to the best-scoring model ($\\Delta$AICc). Models with $\\Delta$AICc are considered plausible for describing trait evolution and are indicated with an asterisk.",col.names = c("Type", "Trait", "Model", "$\\sigma^2$","Mean","$\\alpha$","$\\delta$","lnL","$\\Delta$AICc")) %>%
  kable_classic(full_width = F, html_font = "Cambria")%>%
  collapse_rows(columns = 1, valign = "top")

#------------------------------------------------------------#
#### Calculate fits to models of evolution over posterior ####
#------------------------------------------------------------#


results <- NULL

traits_clim <- c("bio1_mean","bio5_mean","bio6_mean","bio10_mean","bio11_mean","bio12_mean","bio18_mean","bio19_mean")

for(i in traits_clim){
  res <- lapply(all_trees,function(x) calculate_evo_fits(x,clim,i,model="BM"))
  
  results <- append(results,res)
}

save(results, file=here("./evolution/outputs/climate_bm.R"))

#--------------#
#### Export ####
#--------------#

write.table(occ_clim[complete.cases(occ_clim),], file=here("./Climate/outputs/occurrences_and_climate.csv"),row.names = F, quote = F,sep=",")
