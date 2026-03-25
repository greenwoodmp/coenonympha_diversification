rm(list=ls())

#-----------------#
#### Rationale ####
#-----------------#

# I want to calculate the rate of trait evolution in different trees of the posterior and MCC tree and compare those values to values of discordance calculated on just the MCC tree
# This presents a significant problem as node numbers are not necessarily consistent between trees in the posterior, meaning it will be difficult to link up estimated rates on branches to the correct estimates of concordance on those branches
# To get around this, I am writing a series of functions that can automate the association of branches in posterior trees with branch values in the MCC tree. Essentially, I will be exploiting the ape function makeNodeLabel, which can produce a unique hash code for every branch in the tree based on its descendents. In my case, all trees of the posterior have identical topologies to the MCC tree, making this enough to link together information between all trees. If posterior trees differ in topology, this problem becomes an even more interesting challenge to overcome.

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr) # for dataframe manipulation
library(ape) # for tree manipulation
library(phytools) # for ancestral state reconstruction
library(foreach) # for looping at great parallel speed
library(doParallel) # for looping at great parallel speed

#-----------------#
#### Load Data ####
#-----------------#

## Load in the trees, MCC tree is the last in the list
load(here("./evolution/outputs/all_trees.R"))

## Load in the compiled trait data for each species - for each trait there is a mean value (_mean), standard deviation (_sd) and standard error of the mean (_se) in columns
traits <- read.csv(here("./evolution/outputs/all_traits.csv"))

#-------------------------------------------------------------------------------#
#### Functions for Calculating Trait Rates and Associations with Concordance ####
#-------------------------------------------------------------------------------#

# Checking that makeNodeLabel works; the expected outcome of the below code is a dataframe where values in the MCC tree are associated with values in a posterior tree through their respective node label
#dplyr::left_join(tidytree::as_tibble(ape::makeNodeLabel(all_trees[[1001]], method = "md5sum")) %>% dplyr::select(node,label) %>% dplyr::rename(mcc.node=node),
#                 tidytree::as_tibble(ape::makeNodeLabel(all_trees[[5]], method = #"md5sum")) %>% dplyr::select(node,label) %>% dplyr::rename(post5.node=node))

### Three functions are defined, the third of which calls the first two. The third can take any tree and trait value and associate gCF scores with changes in (simplistic) trait rate

simple_evol_rate <- function(tree,trait,seed){
  # Using the edge table of a phylo object as a base, make a dataframe containing every parent (edge table column 1) and child (edge table column 2) node combination in the tree. The combination of parent and child node describes a branch in the tree, for which the length - in units of time - is stored in the edge length list of the tree
  tree_nodes <- data.frame(parent=tree$edge[,1], child=tree$edge[,2], time=tree$edge.length)
  
  # Run an ancestral state reconstruction on the tree, for a given trait vector. Calculate the 2.5 97.5% CIs; note that the names of the produced vectors are the node internal labels to which they map
  set.seed(seed)
  anc <- fastAnc(tree,trait,CI=TRUE)
  
  # Map the ancestral states and CIs to the tree_nodes dataframe; note that we map the values when the internal nodes are acting as both parent and child nodes, so we first make a separate dataframe for each of them
  
  # Make the child dataframe
  child_dat <- data.frame(child=as.numeric(names(anc$ace)),
                          child_state=as.numeric(anc$ace),
                          child_state_lower_ci=as.numeric(anc$CI[,1]),
                          child_state_upper_ci=as.numeric(anc$CI[,2])
                          )
  
  # Because only ancestral node values are returned by fastAnc, manually append the observed values at tips
  # The node number of tips is exactly as per the order in which tip labels appear
  child_dat_tips <- data.frame(child=1:length(tree$tip.label),
                               species=tree$tip.label)
  child_dat_tips <- left_join(child_dat_tips,data.frame(child_state=trait,species=names(trait)), by="species")%>% select(-species)
  child_dat_tips$child_state_lower_ci <- NA
  child_dat_tips$child_state_upper_ci <- NA
  child_dat <- rbind(child_dat, child_dat_tips,by="child")
  
  # Remove the last row which for some reason contains a text string
  child_dat <- child_dat %>% filter(row_number() <= n()-1)
  child_dat$child <- as.numeric(child_dat$child)
  child_dat$child_state <- as.numeric(child_dat$child_state)
  print(child_dat)
  
  # Make the parent dataframe
  parent_dat <- data.frame(parent=as.numeric(names(anc$ace)),
                          parent_state=as.numeric(anc$ace),
                          parent_state_lower_ci=as.numeric(anc$CI[,1]),
                          parent_state_upper_ci=as.numeric(anc$CI[,2])
                          )
  
  # Map them separately back to the tree_node frame
  dat1 <- left_join(tree_nodes,child_dat, by="child")
  dat2 <- left_join(tree_nodes,parent_dat, by="parent")
  
  # Merge them to make a complete dataframe
  dat <- left_join(dat1,dat2, by=c("parent","child","time"))
  
  # Assign values to tree branches based on the values of their child nodes
  dat$branch_state <- dat$child_state
  
  # Calculate the absolute difference between values estimated at each parent and child node, for the state and both CI levels
  dat$diff_state <- abs(dat$child_state-dat$parent_state)
  #dat$diff_state_lower <- abs(dat$child_state_lower_ci-dat$parent_state_lower_ci)
  #dat$diff_state_upper <- abs(dat$child_state_upper_ci-dat$parent_state_upper_ci)
  
  # Calculate the rate change at each branch by dividing the absolute difference in state over it by time (the length of the branch)
  dat$rate <- dat$diff_state/dat$time
  #dat$rate_lower_ci <- dat$diff_state_lower/dat$time
  #dat$rate_upper_ci <- dat$diff_state_upper/dat$time
  
  # Associate the new rate values with the tree, ensuring the edges are in the same order
  updated_tree <- tree
  mapped_rates <- data.frame(parent=updated_tree$edge[,1],child=updated_tree$edge[,2])
  mapped_rates <- left_join(mapped_rates,dat,by=c("parent","child"))
  
  tree$branch_state <- mapped_rates$branch_state
  tree$rate <- mapped_rates$rate
  tree$rate_lower_ci <- mapped_rates$rate_lower_ci
  tree$rate_upper_ci <- mapped_rates$rate_upper_ci
  return(tree)
                          
}
  

# Make a function that can take a tree, dataframe of many traits, and a text name of desired trait, and run the ancestral state reconstruction and gCF association steps on them. It also wants an mcc_tree with gcf scores on its branches, pass a seed for the ancestral state reconstruction as well
run_rate <- function(tree,trait_dataset,desired_trait,seed=123){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  
  # Remove any cases of missing data
  trait <- trait[!is.na(trait)]
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(tree$tip.label, names(trait))
  
  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]
  
  ## Run the ancestral state reconstruction on the posterior tree, passing a seed
  anc_recon <- simple_evol_rate(tree,trait,seed = seed)
  
  # Return the final result - a file where gCF values are associated with rate values
  return(anc_recon)
}


#-------------------------------------------#
#### Calculate trait rate over all traits ####
#-------------------------------------------#

# Prepare a cluster for parallel computation
#library(doParallel)  # will load parallel, foreach, and iterators
#cl <- makeCluster(8)
#registerDoParallel(cl)

## Prepare datasets for looping and storing results
trait_res <- NULL
traits_wanted <- c("cX1","cX2","pX1","pX2","fwl","hwl")

start <- Sys.time()
for(i in 1:length(traits_wanted)){
  
  res <- run_rate(all_trees[[1001]],traits,paste(traits_wanted[i],"_mean",sep=""))
  
  trait_res[[paste(traits_wanted[i],"_mean",sep="")]] <- res
  
}

end <- Sys.time()
time_elapsed <- end-start
print(time_elapsed)

#----------------#
#### Plotting ####
#----------------#

# Edit labels for all trees
for(i in 1:length(trait_res)){
  trait_res[[i]]$tip.label <- gsub("Coenonympha","C.",trait_res[[i]]$tip.label)
}

# Plot all trees; I do this separately so I can control the labels independently 


# Stipulate a colour ramp with a palette that appears to behave well under different kinds of colourblindess
spec_palette <- colorRampPalette(c("#ffb703", "#8fe8ab","#219ebc","#560bad"))

# Plot them all together, #\u2192 the code for an arrow to the right if needed
cairo_pdf(filename = here("./evolution/outputs/phenotypic_values.pdf"), height=12, width=8)
par(mfrow=c(3,2))

plotBranchbyTrait(trait_res[[1]],trait_res[[1]]$branch_state, mode="edges",title="Climate PC1\nposition", legend=10, label.offset=1, cex=1,palette=spec_palette)

plotBranchbyTrait(trait_res[[2]],trait_res[[2]]$branch_state, mode="edges",title="Climate PC2\nposition", legend=10, label.offset=1, cex=1,palette=spec_palette)

plotBranchbyTrait(trait_res[[3]],trait_res[[3]]$branch_state, mode="edges",title="Pattern PC1\nposition", legend=10, label.offset=1, cex=1,palette=spec_palette)

plotBranchbyTrait(trait_res[[4]],trait_res[[4]]$branch_state, mode="edges",title="Pattern PC2\nposition", legend=10, label.offset=1, cex=1,palette=spec_palette)

plotBranchbyTrait(trait_res[[5]],trait_res[[5]]$branch_state, mode="edges",title="Forewing Length", legend=10, label.offset=1, cex=1,palette=spec_palette)

plotBranchbyTrait(trait_res[[6]],trait_res[[6]]$branch_state, mode="edges",title="Hindwing Length", legend=10, label.offset=1, cex=1,palette=spec_palette)
dev.off()
# export as 12x8 inches portrait
#--------------#
#### Export ####
#--------------#

save(clim_res, file=here("./evolution/outputs/climate_trait_vs_concordance_gw_1.R"))
save(wl_res, file=here("./evolution/outputs/wing_length_trait_vs_concordance_gw_1.R"))
