rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here) # automatic file pointing
library(dplyr) # advanced dataset manipulation
library(ggplot2) # plotting
library(ape) # for phylogeny reading and manipulation
library(PCAmixdata) # for PCA binary with and continuous trait data
library(ggtreeSpace) # for ggtreeSpace
library(ggtree)
library(ggrepel)

#-----------------#
#### Load Data ####
#-----------------#

# use geomorph package to read in tps files, do it in a loop so that a dataframe can be constructed
# Note that the landmarks are automatically multiplied by their associated scale value, and that reach row in the output is a different landmark point

# Load in species patterns
spe_clim <- read.csv(here("./climate/outputs/climate_pca_phylo.csv"))
spe_clim <- spe_clim[,c("species","Axis1","Axis2")]
spe_clim<- spe_clim[complete.cases(spe_clim),]
#spe_clim<- spe_clim[,-1]

# Read in the phylogeny
load(here("./evolution/outputs/all_trees.R"))
mcc <- all_trees[[1001]]

# Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))


#-----------------------------#
#### Plot PhyloMorphoSpace ####
#-----------------------------#

# Reduce the mcc tree to match species in sum_patt_pca
rownames(spe_clim) <- spe_clim$species

overlap <- intersect(spe_clim$species,mcc$tip.label)

spe_clim_trim <- spe_clim[spe_clim$species%in% overlap,]
spe_clim_trim_X1 <- spe_clim_trim$Axis1
names(spe_clim_trim_X1) <- spe_clim_trim$species
spe_clim_trim_X2 <- spe_clim_trim$Axis2
names(spe_clim_trim_X2) <- spe_clim_trim$species

mcc_trim <- keep.tip(mcc, overlap)

# Make the plot
X <- cbind(spe_clim_trim_X1,spe_clim_trim_X2)

# reorder dataframe to match tree tip label list
X_rewired <- data.frame(X[mcc_trim$tip.label,])

# Make a list of colours so tips can be coloured by subclade
X_rewired$Name_full <- rownames(X_rewired)
X_rewired <- left_join(X_rewired, accession_data, by="Name_full") %>% group_by(Name_full) %>% sample_n(size=1)
X_rewired$Clade[X_rewired$Clade==""] <- "other"
X_rewired$node <- 1:length(X_rewired$Name_full)
X_rewired <- X_rewired[match(mcc_trim$tip.label, X_rewired$Name_full),]

# Reorder factor levels for the subclades
X_rewired$Subclade <- factor(X_rewired$Clade, levels=c("dorus","glycerion","hero","tullia","other"))

ggtreespace(mcc_trim, X_rewired[,1:2]) +
  #geom_tippoint(data=X_rewired[,c("Name_full","Clade","node")], aes(col=Clade),size=3,fill="orange")+
  geom_point(data=X_rewired, aes(x=spe_clim_trim_X1,y=spe_clim_trim_X2,shape=Subclade, fill=Subclade),size=3)+
  scale_shape_manual(values=c(21,22,23,24,25))+
  scale_fill_manual(values=c("#66C2A5","#8DA0CB","#DEA3EC","#FC8D62","grey"))+
  scale_colour_manual(values=c("#66C2A5","#8DA0CB","#DEA3EC","#FC8D62","grey"))+
  geom_text_repel(data=X_rewired, aes(x = spe_clim_trim_X1, y = spe_clim_trim_X2, label = Name, col=Subclade),box.padding = unit(0.9, "lines"),point.padding = unit(0.9, "lines"),show.legend = F, size=2.4, max.overlaps = Inf)+
  theme_bw()+
  theme(panel.grid = element_blank())+
  xlab("PC1 (55.62 %)")+
  ylab("PC2 (28.39 %)")

# export landscape 6x4 inches
