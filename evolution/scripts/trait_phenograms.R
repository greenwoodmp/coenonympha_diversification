rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(geiger) # for models of BW, OU, and EB evolution

#-----------------#
#### Load Data ####
#-----------------#

## Load in the trees, MCC tree is the last in the list
load(here("./evolution/outputs/all_trees.R"))

## Load in the compiled trait data for each species - for each trait there is a mean value (_mean), standard deviation (_sd) and standard error of the mean (_se) in columns
traits <- read.csv(here("./evolution/outputs/all_traits.csv"))



#-------------------------------------#
#### Function to calculate fastAnc ####
#-------------------------------------#

# A function will be written to calculate the fastAnc data and plots

get_evo_signal <- function(tree, trait_dataset, desired_trait, trait_se=NULL, method){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  trait <- trait[complete.cases(trait)]
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(tree$tip.label, names(trait))
  
  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]

  # Perform ancestral trait reconstruction with ML-based fastAnc method
  anc_tree <- fastAnc(tree,trait)
  
  print(anc_tree)
  ## create "contMap" object
  #tree.contMap<-contMap(tree,trait,plot=FALSE,res=200, method="fastAnc")
  
  # Return the object
  #return(tree.contMap)
  return(anc_tree)
}


#-------------------------------------#
#### Get plots ####
#-------------------------------------#

cont_results <- NULL

trait_names <- c("cX1","cX2","pX1","pX2","fwl","hwl")

for(i in 1:length(trait_names)){
  res <- get_evo_signal(tree=all_trees[[1001]],trait_dataset=traits,desired_trait=paste(trait_names[i],"_mean",sep=""))
  
  # Set the colour scheme for the output
  #res <- setMap(res,viridis::viridis(100))
  
  # Shorten species names
  res$tree$tip.label <- gsub("Coenonympha","C.",res$tree$tip.label)
  cont_results[[paste(trait_names[i],"_mean",sep="")]] <- res
  
}

# While the results object can be plotted directly with plot.contMap; I want to plot with plotBranchbyTrait; so I need to pare down each results to have get only the trait value for each branch
pared_cont_results <- NULL
for(i in 1:length(cont_results)){
  tree <- cont_reslt[[i]]$tree
  
  tree$anc_state <- 
  
  # Set the colour scheme for the output
  #res <- setMap(res,viridis::viridis(100))
  
  # Shorten species names
  res$tree$tip.label <- gsub("Coenonympha","C.",res$tree$tip.label)
  cont_results[[paste(trait_names[i],"_mean",sep="")]] <- res
  
}

par(mfrow=c(2,3))
cx1_plot<-plot(cont_results[[1]],
     #fsize=c(0.7,0.8),
     leg.txt="Increasingly Cold \u2192\n\n",lwd=5)

plot(cont_results[[2]],
     #fsize=c(0.7,0.8),
     leg.txt="Increasingly Wet \u2192\n\n",lwd=5)

plot(cont_results[[5]],
     subtitle="",
     leg.txt="Increasing Wing Length \u2192\n\n",
     lwd=5)
#fsize=c(0.7,0.8),

# Plot all trees
par(mfrow=c(3,2))
for(i in 1:length(trait_res)){
  plotBranchbyTrait(trait_res[[i]],trait_res[[i]]$rate,xlims=c(min(trait_res[[i]]$rate),max(trait_res[[i]]$rate)), mode="edges",title="Rate of change", legend=10, label.offset=1, cex=0.8)
}


#--------------#
#### Export ####
#--------------#

cairo_pdf(filename=here("./evolution/outputs/ancestral_states.pdf"))

dev.off()
