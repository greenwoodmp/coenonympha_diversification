rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(phytools)

#-----------------#
#### Load Data ####
#-----------------#

## Load in the trees, MCC tree is the last in the list
load(here("./evolution/outputs/all_trees.R"))

## Load in the compiled trait data for each species - for each trait there is a mean value (_mean), standard deviation (_sd) and standard error of the mean (_se) in columns
traits <- read.csv(here("./evolution/outputs/all_traits.csv"))

#-----------------------------------------------#
#### Function to calculate Pagels Lambda and Blombergs K ####
#-----------------------------------------------#

# A function will be written to calculate the pagels lambda or blombergs k that finds the intersect of names in datasets and trees so it can be done programmatically when the species with missing data change between trait datasets

# This function will format the trait data (assuming a dataframe of several traits is passed to it) to the format expected by phylosig() - which calculates the statistics of interest. The format is a single column of the trait data with the species as row names

# The inputs are a phylo object (tree), trait dataframe with species names matching those in the tree (trait_dataset), a text string for identifying the trait to be considered (desired_trait), and a text string indicating the test (i.e., pagel/K) to be applied (method)
calculate_evo_signal <- function(tree, trait_dataset, desired_trait, trait_se=NULL, method){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  trait_se <- setNames(trait_dataset[,trait_se],trait_dataset$species)
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(names(na.omit(trait)), names(na.omit(trait_se)))
  overlaps <- intersect(tree$tip.label, overlaps)

  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]
  trait_se <- trait_se[names(trait_se) %in% overlaps]
  
  # Run the test
  result <- phylosig(tree=tree,x=trait, se=trait_se, method=method, test=TRUE, nsim=1000)
  return(result)
}

#------------------------------#
#### Run function on traits ####
#------------------------------#

# Prepare a cluster for parallel computation
library(doParallel)  # will load parallel, foreach, and iterators
cl <- makeCluster(8)
registerDoParallel(cl)

## Climate information

trait_res <- NULL
trait_names <- c("cX1","cX2","pX1","pX2","fwl","hwl")

for(i in 1:length(traits)){
  
  lambda_res <- foreach(j = 1:NROW(all_trees),.packages=c("phytools","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
    calculate_evo_signal(all_trees[[j]],traits,paste(trait_names[i],"_mean",sep=""),paste(trait_names[i],"_se",sep=""),method="lambda")
  }
  
  k_res <- foreach(j = 1:NROW(all_trees),.packages=c("phytools","dplyr"),.final = function(x) setNames(x, names(all_trees))) %dopar% {
    calculate_evo_signal(all_trees[[j]],traits,paste(trait_names[i],"_mean",sep=""),paste(trait_names[i],"_se",sep=""),method="K")
  }
  
  # Push results into the initialized list, naming them as we go
  trait_res[[paste(trait_names[i],"_lambda",sep="")]] <- list(lambda_res)
  trait_res[[paste(trait_names[i],"_K",sep="")]] <- list(k_res)

}

# Save the output as it is extremely time-consuming to compute
save(trait_res,file=here("./evolution/outputs/trait_pagel_k.R"))

#-----------------------#
#### Compile outputs ####
#-----------------------#

# Recover estimates of K/lambda and P for every run
trait_res_sum <- data.frame(trait=NULL,metric=NULL,estimate=NULL,p=NULL,state=NULL)

for(i in 1:length(names(trait_res))){
  var_name <- names(trait_res)[i]
  print(var_name)
  
  ## Check if we are assessing lambda or K
  if(grepl("_K",var_name[1])){

    # Get only the results of Blomberg's K for the current trait
    k <- trait_res[[i]][[1]]
    
    # Get a list of state names
    states <- names(k)
    
    # Get k values, which is in the 1st position of each run result
    k_vals <- sapply(k,"[[",1)
    
    # Get P values, which is in the 1st position of each run result
    p_vals <- sapply(k,"[[",2)
    
    # Put together a dataframe of the results, and bind it to a growing list for the current trait
    rframe <- data.frame(trait=rep(var_name,length(k)),metric=rep("K",length(k)),estimate=k_vals,p=p_vals,state=states)
    
    # Push results into the overhead frame
    trait_res_sum <<- rbind(trait_res_sum,rframe)
  }else{
    # Get only the results of Blomberg's K for the current trait
    lambda <- trait_res[[i]][[1]]
    
    # Get a list of state names
    states <- names(lambda)
    
    # Get k values, which is in the 1st position of each run result
    lambda_vals <- sapply(lambda,"[[",1)
    
    # Get P values, which is in the 7th position of each run result
    p_vals <- sapply(lambda,"[[",7)
    
    # Put together a dataframe of the results, and bind it to a growing list for the current trait
    rframe <- data.frame(trait=rep(var_name,length(lambda)),metric=rep("lambda",length(lambda)),estimate=lambda_vals,p=p_vals,state=states)
    
    trait_res_sum <<- rbind(trait_res_sum,rframe)
    
  }
}

trait_res_sum$trait <- gsub("_.*","",trait_res_sum$trait)

#-------------------------#
#### Summarize outputs ####
#-------------------------#

## Get the value for the MCC tree
trait_res_mcc <- trait_res_sum %>% filter(state=="MCC")

## Get the distribution of 95% CI posterior estimates
nobs <- function(x) length(x[!is.na(x)])
trait_res_post <- trait_res_sum %>% filter(state!="MCC")%>%
  group_by(trait,metric)%>%
  summarise(across(starts_with("estimate"),
                   .fns = list(
                     #mean = ~gmodels::ci(.x, na.rm=TRUE)[1],
                     #se = ~gmodels::ci(.x, na.rm=TRUE)[4],
                     ci_l = ~gmodels::ci(.x, na.rm=TRUE)[2], # confidence level default is 0.95
                     ci_u = ~gmodels::ci(.x, na.rm=TRUE)[3])))

## Calculate the proportion of posterior trees for which the estimate is consistent with significant (P<0.05) phylogenetic signal
trait_res_post_prop <- trait_res_sum %>% filter(state!="MCC")%>%
  group_by(trait,metric) %>%
  summarize(n = n(),
            n_sig = sum(p < 0.05),
            prop_sig = n_sig / n)

## Merge the datasets, trim them down, and rename the columns
trait_res_summarized <- left_join(trait_res_mcc,trait_res_post)
trait_res_summarized <- left_join(trait_res_summarized,trait_res_post_prop)
trait_res_summarized <- trait_res_summarized[,c("trait","metric","estimate","estimate_ci_l","estimate_ci_u","p","prop_sig")]

#--------------#
#### Export ####
#--------------#

write.table(trait_res_summarized, file=here("./evolution/outputs/pagel_k_traits.csv"),row.names = F, quote = F,sep=",")




###########################################

for(i in 1:length(traits_clim)){
  
  k_res <- foreach(j = 1:NROW(all_trees),.packages=c("phytools","dplyr")) %dopar% {
    calculate_evo_signal(all_trees[[j]],clim,paste(traits[i],"_mean",sep=""),paste(traits[i],"_se",sep=""),method="K")
  }
  
  
  
  k_res <- lapply(all_trees,function(x) calculate_evo_signal(x,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),method="K"))
  lambda_res <- lapply(all_trees,function(x) calculate_evo_signal(x,clim,paste(traits_clim[i],"_mean",sep=""),paste(traits_clim[i],"_se",sep=""),method="lambda"))
  
  # Push results into the initialized list, naming them as we go
  clim_res[[paste(traits_clim[i],"_K",sep="")]] <- list(k_res)
  clim_res[[paste(traits_clim[i],"_lambda",sep="")]] <- list(lambda_res)
  
}

save(clim_res, file=here("./evolution/outputs/climate_pagel_k.R"))
load(here("./evolution/outputs/climate_pagel_k.R"))


## Wing length information
wl_res <- NULL
traits_wl <- c("hwl","fwl")

for(i in 1:length(traits_wl)){
  
  bm_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="BM")
  ou_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="OU")
  eb_res <- calculate_evo_fits(mcc,wingl,paste(traits_wl[i],"_mean",sep=""),paste(traits_wl[i],"_se",sep=""),model="white")
  
  # Push results into the initialized list, naming them as we go
  wl_res[[paste(traits_wl[i],"_BM",sep="")]] <- list(bm_res$opt)
  wl_res[[paste(traits_wl[i],"_OU",sep="")]] <- list(ou_res$opt)
  wl_res[[paste(traits_wl[i],"_white",sep="")]] <- list(eb_res$opt)
  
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