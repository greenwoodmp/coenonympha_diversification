rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(phytools)
library(ggplot2)
library(TreeSim)

#--------------------#
#### Loading Data ####
#--------------------#

## Load in the trees, MCC tree is the last in the list
load(here("./evolution/outputs/all_trees.R"))
class(all_trees) <- "multiPhylo"

#----------------------------------#
#### Lineage-through-time plots ####
#----------------------------------#

ltt_log_median <- ltt95(all_trees, alpha=0.00, log=TRUE, method="lineages",
                        mode="median", shaded=TRUE, bg=rgb(255/255,196/255,110/255, 0.7), xaxis="flipped")
#export as 4x4

# Check length of the dataset; 101 -> these are the number of time steps
#length(ltt_log_median[,1])
ltt_dat <- data.frame(ltt_log_median[1:101,])

# Define a constant speciation line using TreeSim
conspe <- data.frame(time=ltt_dat$time)
conspe$lineages <- 1*(conspe$time^2)

ltt<-ggplot(ltt_dat,aes(x=time))+
  geom_ribbon(aes(ymin=log(low.lineages.),ymax=log(high.lineages.)), fill="#B7E3CC", alpha=0.7)+
  geom_line(aes(y=log(lineages)))+
  theme_bw()+
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(color="black", fill="grey95", linetype="solid")
  )+
  ylab("log(Number of Lineages)")+
  xlab(expression(paste("Time (Root","\u2192","Present)")))

# export as 3x3 inches landscape
cairo_pdf(filename=here("./evolution/outputs/ltt_plot.pdf"),height=3,width=3)
ltt
dev.off()
