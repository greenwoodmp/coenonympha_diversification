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

#-----------------#
#### Load Data ####
#-----------------#

# use geomorph package to read in tps files, do it in a loop so that a dataframe can be constructed
# Note that the landmarks are automatically multiplied by their associated scale value, and that reach row in the output is a different landmark point

# Load in species patterns
spe_patt <- read.csv(here("./morphology/outputs/patterns_together.csv"))
spe_patt<- spe_patt[complete.cases(spe_patt),]
# Read in the phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

# Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))

#--------------------------#
#### Rename phylogenies ####
#--------------------------#
# Load in the accession data for renaming tips in the phylogeny
accession_data <- read.csv(here("./Accession_names.csv"))
# Using a function from another script for ease
rename_tips <- function(tree){
  tips_fit <- data.frame(tree$tip.label)
  colnames(tips_fit) <- "Accession"
  tips_fit <- left_join(tips_fit,
                        accession_data,
                        by="Accession")
  tree$tip.label <- tips_fit$Name_full
  return(tree)
}

mcc <- rename_tips(mcc)

#----------------------#
#### Run PCAmixdata ####
#----------------------#

# Pull out the quantitative variables, mo, bo, and fore/hind_spot
X.quanti <- spe_patt[,11:16]
X.quali <- spe_patt[,5:10]%>%
  mutate(across(everything(), as.character))
pca<-PCAmix(X.quanti,X.quali,ndim=2, rename.level = TRUE)

# Recover PCA scores
patt_pca <- data.frame(species=spe_patt$species,
                       X1=pca$scores[,1],
                       X2=pca$scores[,2])
sum_patt_pca <- patt_pca %>%
  group_by(species)%>%
  summarise_all("mean")

# Check variance
x1_var_spe_level <- patt_pca %>% group_by(species) %>% summarise(mcount = mean(X1),
                                             varcount = var(X1))
x2_var_spe_level <- patt_pca %>% group_by(species) %>% summarise(mcount = mean(X2),
                                                                 varcount = var(X2))
#-----------------------------#
#### Plot Squared Loadings ####
#-----------------------------#

ggplot()+
  geom_segment(data=pca$sqload, aes(x=0,y=0,xend=`dim 1`,yend=`dim 2`), arrow=arrow(length=unit(0.1,"inches")), lineend="round", linejoin="round")+
  theme_bw()+
  geom_vline(xintercept = 0,col="grey", linetype="dashed")+
  geom_hline(yintercept = 0,col="grey", linetype="dashed")+
  geom_label(dat=pca$sqload,aes(x=`dim 1`,y=`dim 2`,label=rownames(pca$sqload)), hjust=0)+
  theme(panel.grid = element_blank(),
        plot.title = element_text(hjust = 0.5))+
  labs(title="Squared Loadings")+
  ylab("Axis 2")+xlab("Axis 1")+
  xlim(0,0.8)

#-----------------------------#
#### Plot PhyloMorphoSpace ####
#-----------------------------#

# Reduce the mcc tree to match species in sum_patt_pca
sum_patt_pca$species <- gsub("^","Coenonympha ",sum_patt_pca$species)
sum_patt_pca$species <- gsub("-nea","_NEA",sum_patt_pca$species)
sum_patt_pca$species <- gsub("-pal","_PAL",sum_patt_pca$species)
rownames(sum_patt_pca) <- sum_patt_pca$species

overlap <- intersect(sum_patt_pca$species,mcc$tip.label)

sum_patt_pca_trim <- sum_patt_pca[sum_patt_pca$species%in% overlap,]
sum_patt_pca_trim_X1 <- sum_patt_pca_trim$X1
names(sum_patt_pca_trim_X1) <- sum_patt_pca_trim$species
sum_patt_pca_trim_X2 <- sum_patt_pca_trim$X2
names(sum_patt_pca_trim_X2) <- sum_patt_pca_trim$species

mcc_trim <- keep.tip(mcc, overlap)

# Make the plot
X <- cbind(sum_patt_pca_trim_X1,sum_patt_pca_trim_X2)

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

library(ggrepel)
ggtreespace(mcc_trim, X_rewired[,1:2]) +
  #geom_tippoint(data=X_rewired[,c("Name_full","Clade","node")], aes(col=Clade),size=3,fill="orange")+
  geom_point(data=X_rewired, aes(x=sum_patt_pca_trim_X1,y=sum_patt_pca_trim_X2,shape=Subclade, fill=Subclade),size=3)+
  scale_shape_manual(values=c(21,22,23,24,25))+
  scale_fill_manual(values=c("#66C2A5","#8DA0CB","#DEA3EC","#FC8D62","grey"))+
  scale_colour_manual(values=c("#66C2A5","#8DA0CB","#DEA3EC","#FC8D62","grey"))+
  geom_text_repel(data=X_rewired, aes(x = sum_patt_pca_trim_X1, y = sum_patt_pca_trim_X2, label = Name, col=Subclade),box.padding = unit(0.9, "lines"),point.padding = unit(0.9, "lines"),show.legend = F, size=2.4, max.overlaps = Inf)+
  theme_bw()+
  theme(panel.grid = element_blank())+
  xlab("PC1 (25.05 %)")+
  ylab("PC2 (21.78 %)")

# export landscape 6x4 inches