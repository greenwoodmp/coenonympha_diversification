rm(list=ls())

#----------------#
#### Preamble ####
#----------------#

# In this script, I take cleaned occurrence data for Coenonympha and plot species richness in large grid-cells across the globe
# Much of this work parallels the tutorial at https://rspatial.org/raster/cases/3-speciesdistribution.html

#------------------------#
#### Loading Packages ####
#------------------------#

library(here) # relative directory pointing
library(dplyr) # piping and table manipulation functions


#---------------------------------------------#
#### Loading and preparing occurrence data ####
#---------------------------------------------#

# Load data and keep only the species and coordinate columns
occ <- read.csv(here("./occurrence_data/outputs/all_occ_data.csv"))
occ_sub <- occ[,c("species","Lon","Lat")]


# Prune away any accessions below 20 latitude, as they are South American Oressinoma spp.
occ_sub <- occ_sub %>% filter(Lat>20)

# Convert the data into a spatial points dataframe
coordinates(occ_sub) <- ~Lon + Lat
proj4string(occ_sub) <- CRS("+proj=longlat +datum=WGS84")

#-----------------------#
#### Build world map ####
#-----------------------#

library(raster)
library(rnaturalearth)

# Get a map of the world to plot the species richness blocks on, just using a low resolution version here
map <- ne_countries(110)

# Check for sanity that points lie onto the map appropriately
#plot(map)
#points(occ_sub$Lon, occ_sub$Lat, cex=.5, col='red')

#-----------------------------------------#
#### Make a raster of species richness ####
#-----------------------------------------#

## Check out mapview

# Reproject lon-lat coordinates to fit an equal-areas model (LEAA - Lambert Equal Area Azimuth)
library(rgdal)

projection(map) <- "+proj=longlat +datum=WGS84"

# Make the LEAA coordinate string, and centre it near the centre of the data
lat_mid <- mean(c(min(occ_sub@coords[,2]),max(occ_sub@coords[,2])))
lon_mid <- mean(c(min(occ_sub@coords[,1]),max(occ_sub@coords[,1])))
leaa <- CRS(paste("+proj=laea  +lat_0=",lat_mid," +lon_0=",lon_mid,sep=""))

map_t <- spTransform(map, leaa)
occ_t <- spTransform(occ_sub, leaa)

# Make a rough raster for binning species. I'll use a 300x300 km grid for starters; so a resolution of 300000
r <- raster(map_t)
res(r) <- 150000

# Calculate species richness in each cell
rich <- rasterize(occ_t, r, 'species', function(x, ...) length(unique(na.omit(x))))
plot(rich)
plot(map_t, add=TRUE)

# Make a raster of the number of observations
obs <- rasterize(occ_t, r, field='species', fun=function(x, ...)length((na.omit(x))) )

# Check whether richness estimates may be impacted by sampling bias; needs to be tested statistically but seems likely to be impacted
plot(obs,rich,xlab="Number of Observations",ylab="Estimated Species Richness",cex=1)
