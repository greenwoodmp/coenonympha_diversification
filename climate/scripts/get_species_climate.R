rm(list=ls())

#------------------------#
#### Loading Packages ####
#------------------------#
library(here) # automatic file pointing
library(dplyr) # advanced dataset manipulation
library(ggplot2) # plotting
library(reshape2) # for melt function
library(ape) # for phylogeny reading and manipulation
library(ggtree) # for phylogeny plotting
library(grid) # for viewport function

#-----------------#
#### Load Data ####
#-----------------#

# Load occurrence dataframe
occ <- read.csv(here("./Climate/outputs/occurrences_and_climate.csv"))

# Rename Coenonympha macromma to Coenonympha cephalidarwiniana
occ$species[occ$species=="Coenonympha macromma"] <- "Coenonympha cephalidarwiniana"

# Read in the phylogeny
mcc <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

#-----------------------------------------------#
#### Configure the species tree for plotting ####
#-----------------------------------------------#

# Remove the outgroups
outs <- c("CP07_71","CP06_89")
mcc <- drop.tip(mcc, outs)

# Remove any tips that we don't have climate data for - T. dohrnii (UK8_6), austauti (UK2_19), iphioides (MG1_6T), elbana ("UK2_10"), S. amoena ("NW161_17")
unavailable <- c("UK8_6","UK2_19","MG1_6T","UK2_10","NW161_17")
mcc <- drop.tip(mcc, unavailable)

# Rename tips to the species level
# Read in the file with accession details
accession_data <- read.csv("./phylogenies/Accession_names.csv")

# Using a function from another script for ease
rename_tips <- function(tree){
  tips_fit <- data.frame(tree$tip.label)
  colnames(tips_fit) <- "Accession"
  tips_fit <- left_join(tips_fit,
                        accession_data,
                        by="Accession")
  tree$tip.label <- tips_fit$Name
  return(tree)
}

mcc <- rename_tips(mcc)

# Get the order of species names in the tree plot, so that boxplots of climate values can be arranged in a tree-like order
name_order <- c("C. myops","C. nolckeni","C. phryne","C. haydenii","C. oedippus","C. saadi","C. fettigii","C. dorus","C. thyrsis","C. pamphilus","C. tullia_NEA","C. tullia_PAL","C. rhodopensis","C. amaryllis","C. sunbecca","C. mahometana","C. glycerion","C. corinna","C. vaucheri","C.arcanioides","C. leander","C. semenovi","C. hero","C. arcania","C. gardetta","C. darwiniana","C. cephalidarwiniana")

#----------------------------#
#### Plot species climate ####
#----------------------------#

# To plot the climate values in a facetted way, the dataframe must be melted, ignore lon and lat, and the ID column
occ_melted <- melt(occ[,-c(1:3)], id.vars="species", variable.name="climate_layer", value.name="value")

# Get clade information for each species
accession_data$species <- paste(accession_data$Genus, accession_data$Species, sep=" ")
occ_melted <- left_join(occ_melted,accession_data[,c("species","Clade")])

occ_melted$Clade[is.na(occ_melted$Clade)] <- ""

# Simplfy species names for plotting -> remove Oressinoma, whose values are quite divergent being a tropical species
occ_melted$species <- gsub("Coenonympha","C.",occ_melted$species)
  
occ_melted <- occ_melted[occ_melted$species !="Oressinoma sorata" & occ_melted$species !="Oressinoma typhla",]

# Subset to species in the phylogeny and match name order
occ_melted <- occ_melted[occ_melted$species %in% name_order,]
occ_melted$species <- factor(occ_melted$species, levels=name_order)

## Plot boxplots
# Plot box plots for all of the climate variables
clim_boxplots <- ggplot(occ_melted, aes(x=species,y=value, fill=as.factor(Clade)))+
  geom_boxplot()+
  theme_bw()+
  theme(strip.background=element_blank(),
        strip.text=element_text(face="bold"),
        axis.text.x = element_text( angle = 90,vjust=0.5,hjust = 1))+
  scale_fill_manual(values=c("grey","#66c2a5","#8da0cb","#dea3ec","#fc8d62"))+
  facet_wrap(.~climate_layer, scales = "free_y")+
  theme(legend.position="none")

## Plot tree

# Set a grouping variable so all subclades can be coloured differently in the tree
get_names <- function(group){
  
  # Find all shortened species names associated with a subclade
  names <- accession_data$Name[accession_data$Clade==group]
  
  names <- intersect(names, mcc$tip.label)
  
  # Filter out the "_", and return a list of the names
  #names <- gsub("_","",names)
  
  return(names)
}

# Form a list of the different subclade groupings
clades <- list(hero=get_names("hero"),
               tullia=get_names("tullia"),
               glycerion=get_names("glycerion"),
               dorus=get_names("dorus"))

# Plot the phylogeny
mcc_plotted <- ggtree(mcc, layout="dendrogram", size=1)+
  coord_flip(xlim = c(-18, 0), ylim=c(0,27))

# Add in different colours by group
mcc_plotted <- groupOTU(mcc_plotted, clades,"subclade")+
  aes(color=subclade)+
  scale_color_manual(values=c("#66c2a5","#8da0cb","#dea3ec","#fc8d62"), limits=c("dorus","glycerion","hero","tullia"))+
  theme(legend.position="inside",
        legend.position.inside = c(0.7, 0.2))

# Use a function from https://stackoverflow.com/questions/52297978/decrease-overal-legend-size-elements-and-text to reduce legend size
addSmallLegend <- function(myPlot, pointSize = 0.5, textSize = 3, spaceLegend = 0.1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

mcc_plotted <- addSmallLegend(mcc_plotted, pointSize = 1, textSize = 4, spaceLegend = 0.2)

## Merge and export the plots

cairo_pdf(filename=here("./Climate/outputs/bioclim_by_species_boxplots.pdf"),width=10, height=10)

# Using viewport, the plots can be overlaid
# The relative positioning of the tree plot was manually fiddled with
vp <- viewport(width = 0.97/3, height = 0.7/3, x = (2.08/3+1)/2, y = 0.19)
print(clim_boxplots)
print(mcc_plotted, vp = vp)

dev.off()

#--------------------#
#### Process Data ####
#--------------------#

# Get the number of entries (n), mean and SD per species
occ_summary_counts <- occ[,c(12,4:11)] %>%
  group_by(species)%>% 
  tally()
occ_summary_vars <- occ[,c(12,4:11)] %>%
  group_by(species)%>%
  summarise_all(list(mean = ~mean(.), sd = ~sd(.)))

# Merge the dataframes and calculate standard error of the mean from the sd
occ_summary <- left_join(occ_summary_counts, occ_summary_vars) %>% group_by(species)%>%mutate(across(ends_with("_sd"),list(se=~./sqrt(n))))

# Rename the standard error columns to drop "sd"
names(occ_summary) <- gsub("_sd_se","_se",names(occ_summary))

#-------------------#
#### Export Data ####
#-------------------#

write.table(occ_summary,file=here("./Climate/outputs/species_clim.csv"),row.names = F, quote = F,sep=",")
