rm(list=ls())

# This data preparation process largely follows:
#   https://github.com/KarasiewiczStephane/WitOMI

# SOME SAMPLES ARE IN EAST AFRICA; check by sorting occ on Lat, removing Oressinoma - seems like some arcania, glycerion, pamphilus, gardetta with their coordinates flipped - all from the Corra dataset; remove it for now but fix it later

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(dplyr)

#install the pacman package manager if necessary
if(!requireNamespace("pacman", quietly = TRUE)){
  install.packages("pacman")
}
devtools::install_github("valentinitnelav/plotbiomes")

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
               ENMTools,
               plotbiomes
               )

#-----------------#
#### Load Data ####
#-----------------#

# Load occurrence dataframe
occ <- read.csv(here("./occurrence_data/outputs/all_occ_data.csv"))

# Remove unwanted species
unwanted <- c("Coenonympha inornata","Coenonympha symphita")
`%ni%` <- Negate(`%in%`)
occ <- occ[occ$species %ni% unwanted, ]
occ <- occ[occ$origin!="Corra",]

# Load in climate data
current <- terra::rast(list.files("../coenonympha_distributions/Data wrangling/Raw data/Bioclim/wc2-5", pattern="*.bil$", full.names=T))

# Read in shape file of background area based on 500 km buffer around occurrence data points; this avoids including tropical zones and massive deserts in the background when adding in South American Oressinoma species
background_poly <- read_sf(here("./background_points_shape_clipped.shp"))

#----------------------------------#
#### Downsample occurrence data ####
#----------------------------------#

# Want to keep at most one sample per raster cell for each species; this could be done in the original occurrence data generation step
# To do this, the dismo gridsample function (also consider the spatSample function) will be applied to each species, and the output rows will be pulled from the original dataframe

species_list <- unique(occ$species)

keep_rows <- NULL
set.seed(123)
for(i in 1:length(species_list)){
  out <- dismo::gridSample(occ[occ$species==species_list[i],c("Lon","Lat")],current_sub$bio1,n=1)
  
  keep_rows <- c(keep_rows,row.names(out))
  print(paste("Done with",i,"of",length(species_list)))
}

occ_sub <- occ[as.numeric(keep_rows),]

# Find a remove species with fewer than 5 entries - once the PCA is complete and we know the important variables, we can consider these species again (i.e., for comparative work)
occ_sub_low <- table(occ_sub$species)
occ_sub_low <- names(occ_sub_low[occ_sub_low<5])

occ_sub <- occ_sub[occ_sub$species %ni% occ_sub_low,]

save(occ_sub, file=here("./Climate/outputs/occ_sub.R"))
load(here("./Climate/outputs/occ_sub.R"))

#--------------------------#
#### Getting background ####
#--------------------------#

# Only keep raster cells inside the backgroundpoly mask; an alternative approach would be applying the buffer directly here and picking from inside the buffer using background.buffer.points in ENMTools
current_sub <- terra::crop(current, background_poly, mask=TRUE)

# Then, exclude sites near Oressinoma species, as we just want to assess niche disparity inside the focal clade; got the xmin, xmax, ymax from "background_poly$geometry"; ymin is the latitude 20 line, which no Coenonympha are below
cut_extent <- terra::ext(-177.5608,177.9768,20,74.23661)

current_sub <- terra::crop(current_sub, cut_extent)

# Sample randomly from the background; We'll take approximately 10 times the number of points in the whole dataset
points=10*length(rownames(occ_sub))

# Checked with "current_stack$bio1[!is.na(current_stack$bio1)]<-1" that there are 4.88 million non-NA cells in the raster; we therefore sample ~20% of available points
current_stack <- raster::stack(current_sub)

set.seed(123)
current_background <- raster::sampleRandom(current_stack, size=points, cells=TRUE, sp=TRUE, na.rm=TRUE)

save(current_background,file=here("./Climate/outputs/current_background.R"))
load(here("./Climate/outputs/current_background.R"))

#-------------------------------------------------------------#
#### Associate occurrence and climate data, and background ####
#-------------------------------------------------------------#

# Associate occurrence and climate raster data
occ_clim <- cbind(occ_sub[,8:9], raster::extract(current, occ_sub[,8:9]), rep(1, nrow(occ_sub)))

# Remove ID column but add species column
occ_clim$species <- occ_sub$species

# Trim out Oressinoma species
occ_clim <- occ_clim %>% filter(species %ni% c("Oressinoma typhla","Oressinoma sorata"))

#----------------------------------------------#
#### Simplify temperature and precipitation ####
#----------------------------------------------#

# Summarize mean average temperature (bio1) and annual precipitation (bio12) per species
# For the precipitation, covert from mm to cm

env_centroids <- occ_clim %>%
  dplyr::select(species,bio1,bio12) %>%
  group_by(species)%>%
  summarise(temperature=mean(bio1/10, na.rm=TRUE),
            temperature_sd=sd(bio1/10, na.rm=TRUE),
            precipitation=mean(bio12/10,na.rm=TRUE),
            precipitation_sd=sd(bio12/10, na.rm=TRUE))

# Plot the whittaker biomes, adding points for each species
whittaker_base_plot()+
  geom_rect(xmax=Inf, xmin=-Inf, ymax=Inf, ymin=-Inf, col="black", fill="black")+
  geom_point(data=env_centroids, aes(x=temperature, y=precipitation), size=2,shape=21)+
  theme_bw()+
  coord_cartesian(xlim=c(-5,20), ylim=c(0,200), expand=FALSE) # using coord_cartesian lets me zoom in to a plot space without destroying geometry outside that space (as scale_x_ limits would)
