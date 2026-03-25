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
library(ggtree) # tree plotting and base of ggtreeSpace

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
                       pX1=pca$scores[,1],
                       pX2=pca$scores[,2])
sum_patt_pca <- patt_pca %>%
  group_by(species)%>%
  summarise_all("mean")

# Get the number of entries (n), mean, and SD per species
patt_summary_counts <- patt_pca %>%
  group_by(species)%>% 
  tally()
patt_summary_vars <- patt_pca %>%
  group_by(species)%>%
  summarise_all(list(mean = ~mean(.,na.rm=TRUE), sd = ~sd(.,na.rm=TRUE)))

# Merge the dataframes and calculate standard error from the standard deviation and count
patt_summary <- left_join(patt_summary_counts, patt_summary_vars)%>%   group_by(species)%>%
  mutate(across(ends_with("_sd"),list(se=~./sqrt(n))))

# Rename the standard error columns to drop "sd"
names(patt_summary) <- gsub("_sd_se","_se",names(patt_summary))

# Rectify species names
patt_summary$species <- gsub("^","Coenonympha ",patt_summary$species)
patt_summary$species <- gsub("tullia-pal","tullia_PAL",patt_summary$species)
patt_summary$species <- gsub("tullia-nea","tullia_NEA",patt_summary$species)


#--------------#
#### Export ####
#--------------#

write.csv(patt_summary, file=here("./morphology/outputs/pattern_species.csv"), quote=F,row.names = F)

#-----------------------------#
#### Plot PhyloMorphoSpace ####
#-----------------------------#

# Reduce the mcc tree to match species in sum_patt_pca
rownames(patt_summary) <- patt_summary$species

overlap <- intersect(patt_summary$species,mcc$tip.label)

sum_patt_pca_trim <- patt_summary[patt_summary$species%in% overlap,]
sum_patt_pca_trim_X1 <- sum_patt_pca_trim$pX1_mean
names(sum_patt_pca_trim_X1) <- sum_patt_pca_trim$species
sum_patt_pca_trim_X2 <- sum_patt_pca_trim$pX2_mean
names(sum_patt_pca_trim_X2) <- sum_patt_pca_trim$species

mcc_trim <- keep.tip(mcc, overlap)

# Make the plot
X <- cbind(sum_patt_pca_trim_X1,sum_patt_pca_trim_X2)

# reorder dataframe to match tree tip label list
X_rewired <- X[mcc_trim$tip.label,]

# Make a list of colours so tips can be coloured by subclade
tips_for_col <- as.data.frame(X_rewired)
tips_for_col$species <- rownames(tips_for_col)
accession_data$species <-accession_data$Name_full 
tips_for_col <- left_join(tips_for_col, accession_data,by="species")%>%group_by(species)%>%
  sample_n(1)
tips_for_col <- left_join(tips_for_col, patt_summary, by="species")
tips_for_col$col <- tips_for_col$Clade

tips_for_col$col
tips_for_col$col[tips_for_col$col=="hero"] <- "#dea3ec"
tips_for_col$col[tips_for_col$col=="glycerion"] <- "#8da0cb"
tips_for_col$col[tips_for_col$col=="tullia"] <- "#fc8d62"
tips_for_col$col[tips_for_col$col=="dorus"] <- "#66c2a5"
tips_for_col$col[tips_for_col$col==""] <- "grey"

# Reorder tip names by the order of tip points
tips_for_col <- tips_for_col[ order(match(tips_for_col$species, rownames(X_rewired))), ]

# Draw convex hull of ENTIRE phylomorphospace around points so we can compare mean locations to total variability more easily. Right now, we could be zoomed at the centre of a broad cloud of variability
ggtreespace(mcc_trim, X_rewired[,1:2])+
  geom_tippoint(fill=I(c(tips_for_col$col)),size=3, shape=21)+
  theme_bw()+
  theme(panel.grid = element_blank())+
  #geom_label(data=tips_for_col, aes(x=pX1_mean,y=pX2_mean,label=species))+
  xlab("PC1 (25.05 %)")+
  ylab("PC2 (21.78 %)")

