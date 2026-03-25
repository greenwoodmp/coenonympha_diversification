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
calculate_trait_dtt <- function(tree, trait_dataset, desired_trait, model){
  
  # Format the trait dataset
  trait <- setNames(trait_dataset[,desired_trait],trait_dataset$species)
  
  # Remove any cases of missing data
  trait <- trait[!is.na(trait)]
  
  # Find the overlap of tips between datasets
  overlaps <- intersect(tree$tip.label, names(trait))
  
  # Prune the tree and trait dataset down
  tree <- keep.tip(tree, overlaps)
  trait <- trait[names(trait) %in% overlaps]

  # Run the test, returning a p-value for the deviation of MDI from the null of brownian motion
  set.seed(TeachingDemos::char2seed(desired_trait))
  result <- geiger::dtt(data=trait,phy=tree,nsim=1000, calculateMDIp = TRUE)
  return(result)
}

#-------------------------------------------#
#### Calculate disparity over all traits ####
#-------------------------------------------#

# Prepare a cluster for parallel computation
#library(doParallel)  # will load parallel, foreach, and iterators
#cl <- makeCluster(8)
#registerDoParallel(cl)

## Prepare datasets for looping and storing results
trait_res <- data.frame(trait=NULL,
                        time=NULL,
                        disparity=NULL,
                        mdi=NULL,
                        sim_upper_95=NULL,
                        sim_lower_95=NULL,
                        sim_median=NULL)
traits_wanted <- c("cX1","cX2","pX1","pX2","fwl","hwl")

start <- Sys.time()
for(i in 1:length(traits_wanted)){
  
  res <- calculate_trait_dtt(all_trees[[1001]],traits,paste(traits_wanted[i],"_mean",sep=""))
  
  # Get the time step axis
  steps <- res$times
  
  # Get the observed disparity
  disp <- res$dtt
    
  # Save the MDI score
  mdi <- res$MDI
  
  mdi_p <- res$MDIpVal
  
  # Get the upper and lower 95% quantile values for the brownian motion null simulation
  # Each row of the sim object concerns a different time step (ordered from crown to tip) with 1000 esitmates of disaprity at that time step
  # Also pull the median value
  l95 <- apply(res$sim, 1, function(y) quantile(y, na.rm=TRUE, probs=0.975))
  u95 <- apply(res$sim, 1, function(y) quantile(y, na.rm=TRUE, probs=0.025))
  
  med <- apply(res$sim, 1, median)
  men <- apply(res$sim, 1, mean)
  
  # Push results into the initialized list, naming them as we go
  dat <- data.frame(trait=rep(traits_wanted[i],length(disp)),
                    time=steps,
                    disparity=disp,
                    mdi=rep(mdi,length(disp)),
                    mdi_p=rep(mdi_p,length(disp)),
                    sim_upper_95=u95,
                    sim_lower_95=l95,
                    sim_median=med,
                    sim_mean=men)
  
  trait_res <<- rbind(trait_res, dat)

}

end <- Sys.time()
time_elapsed <- end-start
print(time_elapsed)

save(trait_res, file=here("./evolution/outputs/trait_dtt.R"))
# 8.6 seconds to calculate all models on all traits for 2 trees - so 8.62 seconds per tree; should take ~8.62*1001 = 143 mins = 2 hours if all trees are done in order. With parallelization it will likely go faster - took 43 mins on 8 cores


#--------------------#
#### Plot outputs ####
#--------------------#
library(ggplot2)

# Get time in real scale
crown_age <- max(branching.times(all_trees[[1001]]))
trait_res$time_real <-crown_age-trait_res$time*crown_age
# The 95% bounds look very odd; they exclude the median -> i discovered that dtt is plotting the 95 middle QUANTILE not the CI as they claim. In any event, the CI is not very useful because the distribution of disparity values at each node is very skewed

# Get a version of trait res without the final value, which is always 0
#trait_res_skim <- trait_res %>% filter(time!=max(time))

# Make facet label names more interpretable 
facet.labs <- c("a) Climate PC1 (Temperature)", "b) Climate PC2 (Precipitation)","e) Forewing Length","f) Hindwing Length","c) Wing Pattern PC1","d) Wing Pattern PC2")
names(facet.labs) <- c("cX1", "cX2","fwl","hwl","pX1","pX2")
#B7E3CC

# Previous ribbin colour that matched well with a purple-pink gradient on trait plots "#C100FF"
# Reorder facets

# Plot, using ribbons at different intervals to get the 3 colour zones
trait_res$trait <- factor(trait_res$trait, levels=c("cX1", "cX2","pX1","pX2","fwl","hwl"))
dtt_plot <- ggplot(trait_res,aes(x=time_real))+
  geom_ribbon(aes(ymin=sim_upper_95,ymax=Inf), fill="#ffbe0b", alpha=1)+ # area above null
  geom_ribbon(aes(ymin=-Inf,ymax=sim_lower_95), fill="grey85", alpha=1)+ # area of null
  geom_ribbon(aes(ymin=-Inf,ymax=sim_upper_95), fill="#3a86ff", alpha=1)+ # area below null
  geom_line(aes(y=disparity))+
  geom_line(aes(y=sim_mean),linetype="dashed")+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size=12,hjust=0)
  )+
  facet_wrap(.~trait,ncol=2,labeller = labeller(trait = facet.labs))+
  ylab("Mean Subclade Trait Disparity")+
  xlab(expression(paste("Time (MYA)")))+
  scale_x_reverse(expand=c(0,0))+
  geom_text(data=trait_res%>%group_by(trait)%>%filter(time==0),aes(y=Inf,x=-Inf, hjust=1.05,vjust=2, label=paste("MDI =",round(mdi,3)))) # Get a label from the MDI column, keeping just one row of the dataset so the label isn't repeatedly plotted

# export as 6x6 inches landscape
cairo_pdf(filename=here("./evolution/outputs/trait_dtt_cooler.pdf"),width=6,height=6)
dtt_plot
dev.off()

#--------------#
#### Export ####
#--------------#

write.table(trait_res_summarized, file=here("./evolution/outputs/trait_model_fit.csv"),row.names = F, quote = F,sep=",")


#------------------------#
#### Individual plots ####
#------------------------#

trait_res$trait <- factor(trait_res$trait, levels=c("cX1", "cX2","pX1","pX2","fwl","hwl"))

cX1_plot <- ggplot(trait_res[trait_res$trait=="cX1",],aes(x=time_real))+
  geom_ribbon(aes(ymin=sim_lower_95,ymax=sim_upper_95), fill="#56c2b4", alpha=0.4)+
  geom_line(aes(y=disparity))+
  geom_line(aes(y=sim_mean),linetype="dashed")+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size=12,hjust=0)
  )+
  geom_vline(xintercept=8.3)+
  geom_vline(xintercept=7.8)+
  ylab("Mean Subclade Trait Disparity")+
  xlab(expression(paste("Time (MYA)")))+
  scale_x_reverse(expand=c(0,0),breaks = c(0,15,10,5,0))

# export individual as 6x6 inches landscape
cairo_pdf(filename=here("./evolution/outputs/dtt_cX1.pdf"),width=3,height=2)
cX1_plot
dev.off()

pX1_plot <- ggplot(trait_res[trait_res$trait=="pX1",],aes(x=time_real))+
  geom_ribbon(aes(ymin=sim_lower_95,ymax=sim_upper_95), fill="#56c2b4", alpha=0.4)+
  geom_line(aes(y=disparity))+
  geom_line(aes(y=sim_mean),linetype="dashed")+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size=12,hjust=0)
  )+
  geom_vline(xintercept=8.3)+
  geom_vline(xintercept=7.8)+
  ylab("Mean Subclade Trait Disparity")+
  xlab(expression(paste("Time (MYA)")))+
  scale_x_reverse(expand=c(0,0),breaks = c(0,15,10,5,0))

# export individual as 6x6 inches landscape
cairo_pdf(filename=here("./evolution/outputs/dtt_pX1.pdf"),width=3,height=2)
pX1_plot
dev.off()

pX2_plot <- ggplot(trait_res[trait_res$trait=="pX2",],aes(x=time_real))+
  geom_ribbon(aes(ymin=sim_lower_95,ymax=sim_upper_95), fill="#56c2b4", alpha=0.4)+
  geom_line(aes(y=disparity))+
  geom_line(aes(y=sim_mean),linetype="dashed")+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size=12,hjust=0)
  )+
  geom_vline(xintercept=8.3)+
  geom_vline(xintercept=7.8)+
  ylab("Mean Subclade Trait Disparity")+
  xlab(expression(paste("Time (MYA)")))+
  scale_x_reverse(expand=c(0,0),breaks = c(0,15,10,5,0))

# export individual as 6x6 inches landscape
cairo_pdf(filename=here("./evolution/outputs/dtt_pX2.pdf"),width=3,height=2)
pX2_plot
dev.off()