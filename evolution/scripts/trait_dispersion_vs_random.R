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

## Load in the trees, MCC tree is the last in the list
load(here("./evolution/outputs/all_trees.R"))

## Load in the compiled trait data for each species - for each trait there is a mean value (_mean), standard deviation (_sd) and standard error of the mean (_se) in columns
traits <- read.csv(here("./evolution/outputs/all_traits.csv"))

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
  overlaps <- intersect(names(trait),names(trait_se))
  overlaps <- intersect(tree$tip.label, overlaps)
  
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

# Prepare a cluster for parallel computation
library(doParallel)  # will load parallel, foreach, and iterators
cl <- makeCluster(8)
registerDoParallel(cl)

## Prepare datasets for looping and storing results
trait_res <- NULL
traits_wanted <- c("cX1","cX2","pX1","pX2","fwl","hwl")

start <- Sys.time()
for(i in 1:length(traits_wanted)){
  
  bm_res <- foreach(j = 1:NROW(all_trees),.packages=c("geiger","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
    calculate_evo_fits(all_trees[[j]],traits,paste(traits_wanted[i],"_mean",sep=""),paste(traits_wanted[i],"_se",sep=""),model="BM")
  }
  ou_res <- foreach(j = 1:NROW(all_trees),.packages=c("geiger","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
    calculate_evo_fits(all_trees[[j]],traits,paste(traits_wanted[i],"_mean",sep=""),paste(traits_wanted[i],"_se",sep=""),model="OU")
  }
  delta_res <- foreach(j = 1:NROW(all_trees),.packages=c("geiger","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
    calculate_evo_fits(all_trees[[j]],traits,paste(traits_wanted[i],"_mean",sep=""),paste(traits_wanted[i],"_se",sep=""),model="delta")
  }
    wn_res <- foreach(j = 1:NROW(all_trees),.packages=c("geiger","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
      calculate_evo_fits(all_trees[[j]],traits,paste(traits_wanted[i],"_mean",sep=""),paste(traits_wanted[i],"_se",sep=""),model="white")
    }
  
  # Push results into the initialized list, naming them as we go
  trait_res[[paste(traits_wanted[i],"_BM",sep="")]] <- lapply(bm_res,"[[","opt")
  trait_res[[paste(traits_wanted[i],"_OU",sep="")]] <- lapply(ou_res,"[[","opt")
  trait_res[[paste(traits_wanted[i],"_D",sep="")]] <- lapply(delta_res,"[[","opt")
  trait_res[[paste(traits_wanted[i],"_WN",sep="")]] <- lapply(wn_res,"[[","opt")
  
}

end <- Sys.time()
time_elapsed <- end-start
print(time_elapsed)

save(trait_res, file=here("./evolution/outputs/trait_diversification_models.R"))
# 8.6 seconds to calculate all models on all traits for 2 trees - so 8.62 seconds per tree; should take ~8.62*1001 = 143 mins = 2 hours if all trees are done in order. With parallelization it will likely go faster - took 43 mins on 8 cores


#-----------------------#
#### Compile outputs ####
#-----------------------#

# Recover estimates of K/lambda and P for every run
trait_res_sum <- data.frame(trait=NULL,model=NULL,estimate=NULL,rate=NULL,alpha=NULL,delta=NULL,aicc=NULL,state=NULL)

for(i in 1:length(names(trait_res))){
  var_name <- names(trait_res)[i]

  # Put together a dataframe of the outputs; specifically targetting different variables for different methods
  if(grepl("_OU",var_name)){
    rframe <- data.frame(trait=rep(var_name, length(trait_res[[i]])),
                         mean=sapply(trait_res[[i]],"[[","z0"),
                         rate=sapply(trait_res[[i]],"[[","sigsq"),
                         alpha=sapply(trait_res[[i]],"[[","alpha"),
                         aicc=sapply(trait_res[[i]],"[[","aicc"),
                         state=names(trait_res[[i]])
    )
    
    # Push results into the overhead frame
    trait_res_sum <<- dplyr::bind_rows(trait_res_sum,rframe)
  }else if(grepl("_D", var_name)){
    rframe <- data.frame(trait=rep(var_name, length(trait_res[[i]])),
                         mean=sapply(trait_res[[i]],"[[","z0"),
                         rate=sapply(trait_res[[i]],"[[","sigsq"),
                         delta=sapply(trait_res[[i]],"[[","delta"),
                         aicc=sapply(trait_res[[i]],"[[","aicc"),
                         state=names(trait_res[[i]])
    )
    
    # Push results into the overhead frame
    trait_res_sum <<- dplyr::bind_rows(trait_res_sum,rframe)    
  }else{
    rframe <- data.frame(trait=rep(var_name, length(trait_res[[i]])),
                         mean=sapply(trait_res[[i]],"[[","z0"),
                         rate=sapply(trait_res[[i]],"[[","sigsq"),
                         aicc=sapply(trait_res[[i]],"[[","aicc"),
                         state=names(trait_res[[i]])
    )
    
    # Push results into the overhead frame
    trait_res_sum <<- dplyr::bind_rows(trait_res_sum,rframe)    
  }
  
}

#---------------------------#
#### Summarizing results ####
#---------------------------#

## Prepare table formatting
# Reconstitute metadata
trait_res_sum$model <- gsub(".*_","",trait_res_sum$trait)
trait_res_sum$trait <- gsub("_.*","",trait_res_sum$trait)

# Separate traits by type
trait_res_sum$type <- trait_res_sum$trait
trait_res_sum$type[grep("cX.*",trait_res_sum$type)] <- "Climate"
trait_res_sum$type[grep(".wl",trait_res_sum$type)] <- "Wing Length"
trait_res_sum$type[grep("pX.*",trait_res_sum$type)] <- "Wing Pattern"

trait_res_tab_mcc <- trait_res_sum %>% filter(state=="MCC")%>%
  group_by(type,trait)%>%
  mutate(delta_aicc=aicc-min(aicc))

# COnvert NAs, e.g., alpha values for models without an alpha parameter, to -1 so they dont break when summarizing value means+cis with plyr
trait_res_sum[is.na(trait_res_sum)] <- -1


trait_res_tab <- trait_res_sum %>% filter(state!="MCC")%>%
  group_by(type,trait,model) %>%
    summarise(across(c("mean","rate","alpha","delta"),
                     .fns = list(
                       #mean = ~gmodels::ci(.x, na.rm=TRUE)[1],
                       #se = ~gmodels::ci(.x, na.rm=TRUE)[4],
                       ci_l = ~gmodels::ci(.x, na.rm=TRUE)[2], # confidence level default is 0.95
                       ci_u = ~gmodels::ci(.x, na.rm=TRUE)[3])))
    
## Merge the datasets, trim them down, and rename the columns
trait_res_summarized <- left_join(trait_res_tab_mcc,trait_res_tab)
trait_res_summarized <- trait_res_summarized[,c("type","trait","model","mean","mean_ci_l","mean_ci_u","rate","rate_ci_l","rate_ci_u","alpha","alpha_ci_l","alpha_ci_u","delta","delta_ci_l","delta_ci_u","delta_aicc")]

# Remove negative values added previously by hand

#--------------#
#### Export ####
#--------------#

write.table(trait_res_summarized, file=here("./evolution/outputs/trait_model_fit.csv"),row.names = F, quote = F,sep=",")















################################################### dump

## Draw table
trait_res_tab[trait_res_tab$model!="EB",] %>%
  kbl(caption = "Table X. Comparison of the fit of three models of continuous trait evolution to climate and morphological trait data of $Coenonympha$ butterflies. The Brownian Motion (BM) consideres that traits evolve along a tree under a random walk process, ensuring nonindependence of trait values between closely related species. The Ornstein Uhlenbeck (OU) model also considers nonindependence of trait evolution along the phylogeny but expects that traits evolve around some optimal value with a particular strength of attraction ($\\alpha$) rather than randomly. The white-noise (WN) model predicts that traits evolve randomly with no dependence along the tree.  For the BM and OU models, the estimated rate of trait evolution ($\\sigma^2$) describes how rapidly traits change around the mean trait value ($\\theta$). For the WN model, $\\sigma^2$ and $\\theta$ define the variance and mean, respectively, of a distribution from which trait values are randomly sampled. Corrected Akaike information criterion  values are compared between models, relative to the best-scoring model ($\\Delta$AICc). Models with $\\Delta$AICc are considered plausible for describing trait evolution and are indicated with an asterisk.",col.names = c("Type", "Trait", "Model", "$\\sigma^2$","Mean","$\\alpha$","$\\delta$","lnL","$\\Delta$AICc")) %>%
  kable_classic(full_width = F, html_font = "Cambria")%>%
  collapse_rows(columns = 1, valign = "top")