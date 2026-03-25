rm(list=ls())

# This data preparation process largely follows:
#   https://github.com/KarasiewiczStephane/WitOMI

# SOME SAMPLES ARE IN EAST AFRICA; check by sorting occ on Lat, removing Oressinoma - seems like some arcania, glycerion, pamphilus, gardetta with their coordinates flipped - all from the Corra dataset; remove it for now but fix it later

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)
library(ecospat)
library(terra) # raster manipulation
library(sf) # for reading the background shape file 
library(ade4)
library(ggforce)
#install the pacman package manager if necessary
if(!requireNamespace("pacman", quietly = TRUE)){
  install.packages("pacman")
}


pacman::p_load(here, # to provide document paths relative to the R project
               dplyr,
               subniche,
               ecospat,
               nicheROVER,
               ggplot2,
               factoextra,
               NbClust,
               mclust,
               ggforce, # for the covex hull drawing; need to run devtools::install_github("joelgombin/concaveman") for this package to actually work
               concaveman,
               ggrepel,
               RColorBrewer,
               here,
               terra,
               sf,
               ENMTools
               )

#-----------------#
#### Load Data ####
#-----------------#

# Load occurrence dataframe
occ <- read.csv(here("./Climate/outputs/occurrences_and_climate.csv"))

# Rename Coenonympha macromma to Coenonympha cephalidarwiniana
occ$species[occ$species=="Coenonympha macromma"] <- "Coenonympha cephalidarwiniana"

# Remove unwanted species
unwanted <- c("Coenonympha inornata","Coenonympha symphita")
`%ni%` <- Negate(`%in%`)
occ <- occ[occ$species %ni% unwanted, ]

# Check stats

# Load in climate data
current <- terra::rast(list.files("~/PhD/coenonympha_distributions/Data wrangling/Raw data/Bioclim/wc2-5", pattern="*.bil$", full.names=T))

# Limit to the variables we use
usable_vars <- c("bio1","bio5","bio6","bio10","bio11","bio12","bio18","bio19")
current<- current[[usable_vars]]

# Read in shape file of background area based on 500 km buffer around occurrence data points; this avoids including tropical zones and massive deserts in the background when adding in South American Oressinoma species
background_poly <- read_sf(here("./background_points_shape_clipped.shp"))

#--------------------------#
#### Getting background ####
#--------------------------#

# Only keep raster cells inside the backgroundpoly mask; an alternative approach would be applying the buffer directly here and picking from inside the buffer using background.buffer.points in ENMTools
current_sub <- terra::crop(current, background_poly, mask=TRUE)

# Then, exclude sites near Oressinoma species, as we just want to assess niche disparity inside the focal clade; got the xmin, xmax, ymax from "background_poly$geometry"; ymin is the latitude 20 line, which no Coenonympha are below
cut_extent <- terra::ext(-177.5608,177.9768,20,74.23661)

current_sub <- terra::crop(current_sub, cut_extent)

# Sample randomly from the background; We'll take approximately 5 times the number of points in the whole dataset
points=5*length(rownames(occ))

# Checked with "current_stack$bio1[!is.na(current_stack$bio1)]<-1" that there are 4.88 million non-NA cells in the raster; we therefore sample ~20% of available points
current_stack <- raster::stack(current_sub)

set.seed(123)
current_background <- raster::sampleRandom(current_stack, size=points, cells=TRUE, sp=TRUE, na.rm=TRUE)

save(current_background,file=here("./Climate/outputs/current_background_final.R"))
load(here("./Climate/outputs/current_background_final.R"))

#-------------------------------------------------------------#
#### Associate occurrence and climate data, and background ####
#-------------------------------------------------------------#

# Trim out Oressinoma species and species without genetic or morphology data
occ_clim <- occ %>% filter(species %ni% c("Oressinoma typhla","Oressinoma sorata","Coenonympha orientalis","Coenonympha mongolica"))

# Check stats
occ_count <- occ_clim %>%
  group_by(species) %>%
  summarize(n=n())

median(occ_count$n)

# Get into same format as occ_clim
background_clim <- data.frame("Lon"=current_background@coords[,1],
                              "Lat"=current_background@coords[,2])


background_clim <- cbind(background_clim, current_background@data[,-1])
background_clim$species <- "background"

shared_cols <- intersect(colnames(occ_clim),colnames(background_clim))
all <- rbind(occ_clim[,shared_cols],background_clim[, shared_cols])


#-----------#
#### PCA ####
#-----------#

# This is all largely following https://rsh249.github.io/spatial_bioinformatics/niche_overlap.html

# Run a PCA on all the environmental columns
all_clean <- na.omit(all)
pca.env <- dudi.pca(
  all_clean[,3:10],
  scannf=FALSE,
  nf=2
)

# Save the positions in PC space
write.csv(all_clean,file=here("./climate/outputs/climate_pca_all_pos.csv"))

library(factoextra)
pr_all <- prcomp(all_clean[,3:10], scale = TRUE, center = TRUE)

# Variable contributions
ecospat.plot.contrib(contrib=pca.env$co, eigen=pca.env$eig)

# Draw in ggplot; function for drawing a circle from https://stackoverflow.com/questions/6862742/draw-a-circle-with-ggplot2
circleFun <- function(center = c(0,0),diameter = 1, npoints = 100){
  r = diameter / 2
  tt <- seq(0,2*pi,length.out = npoints)
  xx <- center[1] + r * cos(tt)
  yy <- center[2] + r * sin(tt)
  return(data.frame(x = xx, y = yy))
}
dat <- circleFun(c(0,0),2,npoints = 100)

# In this plot, I split the labels by whether they follow the x or y axis so they can be adjusted separately with hjust and vjust
corr_circ <- ggplot(pca.env$co, aes(x=Comp1, y=Comp2))+
  geom_segment(x=-1,xend=1,y=0,yend=0,col="grey")+
  geom_segment(x=0,xend=0,y=-1,yend=1,col="grey")+
  geom_path(data=dat, aes(x,y))+
  geom_segment(data=pca.env$co, aes(x=0,y=0,yend=Comp2,xend=Comp1), arrow=arrow(length=unit(0.1,"inches")), lineend="round", linejoin="round")+
  geom_label(dat=pca.env$co[rownames(pca.env$co) %in% c("bio12","bio19","bio18"),],aes(label=rownames(pca.env$co[rownames(pca.env$co) %in% c("bio12","bio19","bio18"),])), vjust=-0.1)+
  geom_label(dat=pca.env$co[rownames(pca.env$co) %in% c("bio6","bio11","bio1","bio10","bio5"),],aes(label=rownames(pca.env$co[rownames(pca.env$co) %in% c("bio6","bio11","bio1","bio10","bio5"),])), hjust=1)+
  coord_equal()+
  theme_void()+
  theme(plot.title = element_text(hjust = 0.5))+
  labs(title="Correlation Circle")+
  ylim(-1.15,1.15)+
  xlim(-1.15,1.15)

# export as 4.5x4.5 inches

var <- get_pca_var(pr_all)
fviz_contrib(pr_all, choice = "var", axes = 2, top = 10)
corrplot::corrplot(cor(all_clean[,3:10]), method="number", diag=F)

# Get only the species points
species_pca <- pca.env$li[which(all_clean$species!="background"),]
species_pca$species <- all_clean$species[which(all_clean$species!="background")]

### OUTPUT FOR PHYLOECOSPACE

species_pca_phylo <- species_pca %>% group_by(species) %>% summarise(across(everything(), mean))

# Save the output for plotting in phylomorphospace
write.csv(species_pca_phylo,file=here("./climate/outputs/climate_pca_phylo.csv"))

# order species names by sample size
count_spe <- table(species_pca$species)
count_spe <- count_spe[rev(order(count_spe))]

species_pca$species <- factor(species_pca$species, levels=names(count_spe))
hull_species$species <- factor(hull_species$species, levels=names(count_spe))

# Add in subclade so that shapes and colours can be used to differentiate species
hero <- c("Coenonympha arcania","Coenonympha darwiniana","Coenonympha cephalidarwiniana","Coenonympha gardetta","Coenonympha leander","Coenonympha hero","Coenonympha semenovi","Coenonympha vaucheri","Coenonympha arcanioides","Coenonympha elbana","Coenonympha corinna","Coenonympha orientalis")
tullia <- c("Coenonympha pamphilus","Coenonympha thyrsis","Coenonympha tullia_PAL","Coenonympha tullia_NEA","Coenonympha rhodopensis","Coenonympha amaryllis")
dorus <- c("Coenonympha dorus","Coenonympha fettigii","Coenonympha austauti")
glycerion <- c("Coenonympha mahometana","Coenonympha glycerion","Coenonympha iphioides","Coenonympha sunbecca")

species_pca$clade <- as.character(species_pca$species)
species_pca$clade[species_pca$clade %ni% glycerion & species_pca$clade %ni% dorus & species_pca$clade %ni% tullia & species_pca$clade %ni% hero] <- "other"
species_pca$clade[species_pca$clade %in% hero] <- "hero"
species_pca$clade[species_pca$clade %in% tullia] <- "tullia"
species_pca$clade[species_pca$clade %in% dorus] <- "dorus"
species_pca$clade[species_pca$clade %in% glycerion] <- "glycerion"

species_pca$clade <- factor(species_pca$clade, levels=c("hero","tullia","glycerion","dorus","other"))

# Make a convex hull around points, and organize the hulls so that the species with the most observations (and largest ranges) are plotted below the species with fewer observations
hull_species <- species_pca %>%
  group_by(species) %>%
  slice(chull(Axis1,Axis2))

# Get only background points
back_pca <- pca.env$li[which(all_clean$species=="background"),]

hull_all <- species_pca %>% slice(chull(Axis1,Axis2))
hull_back <- back_pca %>% slice(chull(Axis1,Axis2))

eco_space <- ggplot()+
  geom_point(data=species_pca, aes(x=Axis1,y=Axis2, fill=species, shape=factor(clade)))+
  scale_shape_manual(values=c(25,22,23,24,21))+
  geom_polygon(data=hull_species, aes(x=Axis1,y=Axis2,fill=species, col=species), alpha=0.4)+
  geom_polygon(data=hull_back, aes(x=Axis1,y=Axis2), col="grey", fill=NA)+
  theme_bw()+
  facet_grid(.~clade)+theme(legend.position = "none")+
  xlab("Axis 1 (60.6 %)")+
  ylab("Axis 2 (22.7 %)")

# export as 20x15
cairo_pdf(filename=here("./Climate/outputs/ecological_space.pdf"),width=20, height=5)

eco_space

dev.off()

# Get a plot of all points within the background
environmental_occuptation <- ggplot()+
  geom_polygon(data=hull_all, aes(x=Axis1,y=Axis2), alpha=0.8, fill="#FBB02D")+
  #geom_point(data=species_pca, aes(x=Axis1,y=Axis2))+
  #geom_bin2d(data=species_pca,aes(x=Axis1,y=Axis2), bins=100)+
  scale_fill_continuous(type = "viridis")+
  geom_polygon(data=hull_back, aes(x=Axis1,y=Axis2), col="grey", fill=NA, lwd=1)+
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.title = element_blank(),
        legend.position = "none",
        axis.text = element_blank(),
        axis.ticks = element_blank())
