rm(list=ls())

#----------------#
#### Preamble ####
#----------------#

# this data cleaning process largely follows http://rstudio-pubs-static.s3.amazonaws.com/415459_61fae98ff3984241bd5f7f31da425c98.html#download-occurrence-data-from-gbif
# I have data from three main categories of sources - GBIF, iNaturalist (because some researchgate iNat entries have not been put into GBIF), and private collections


#------------------------#
#### Loading Packages ####
#------------------------#

library(here) # relative directory pointing
library(data.table) # the fread function
library(rgbif) # handling gbif data
library(dplyr) # piping and table manipulation functions
library(CoordinateCleaner) # for automated cleaning of points
library(countrycode) # This package supports CoordinateCleaner
library(stringr) # various functions for cutting up words
library(measurements) # to convert for deg_min_sec to dec_deg


#--------------------------------#
#### GBIF - Cleaning Function ####
#--------------------------------#

# Make a function to prepare gbif records, taking as input the dataset
gbif_trimmer <- function(gbif_data){
  # I want the final dataset to have a column of decimal lat and lon named in a matching way
  gbif_data$Lon <- gbif_data$decimalLongitude
  gbif_data$Lat <- gbif_data$decimalLatitude
  
  # Clean the gbif data
  gbif_data <- gbif_data %>% 
    filter(complete.cases(decimalLongitude,decimalLatitude), # only retain rows with provided longitude and latitude coordinates
           species!='', # remove rows with no species-level taxonomic assignments
           !occurrenceStatus %in% c("absent", "Absent", "ABSENT", "ausente", "Ausente", "AUSENTE"), # remove any entries with absent notes
           coordinateUncertaintyInMeters<=5000 # remove coordinates with uncertainties greater than 5km
    )
  
  # Change country codes to be compatible with CoordinateCleaner but keep old records
  gbif_data$countryCode_old <- gbif_data$countryCode
  tryCatch({gbif_data$countryCode <- countrycode(gbif_data$countryCode, origin =  'iso2c', destination = 'iso3c')}, error=function(e){cat("ERROR :",conditionMessage(e), "\n")})
  
  # Run CoordinateCleaner
  # Run the cleaning; note this assumes that decimalLatitude and decimalLongitude are the coordinate names
  gbif_data <- gbif_data %>%
    cc_val() %>% #remove entries with unreasonable coordinate values
    cc_equ() %>% #remove records where lat=lon; often erroneous
    cc_cap() %>% #remove records that are the capital of a country
    cc_cen() %>% #remove records that are the centroid of a country
    cc_sea() %>% #remove points outside of land
    cc_dupl() #remove duplicated entries
  
  # Give the modified dataset back
  return(gbif_data)
  
}

#-----------------------#
#### GBIF - Triphysa ####
#-----------------------#

# Load the Triphysa GBIF table
gbif_triphysa <- fread(here("./occurrence_data/data/gbif_triphysa/occurrence.txt"), #look at fread() as it is faster than read.csv()
                   header=TRUE,
                   sep="\t",
                   select=c('species',
                            #'individualCount',
                            'occurrenceStatus',
                            'decimalLatitude',
                            'decimalLongitude'
                            ,"coordinateUncertaintyInMeters",
                            "institutionCode",
                            "countryCode")) #change retained columns if necessary

triphysa_clean <- gbif_trimmer(gbif_triphysa)

# Map the occurrence data: seems reasonable
maps::map("world", xlim = range(triphysa_clean$Lon), ylim = range(triphysa_clean$Lat))
points(triphysa_clean[ , c("Lon", "Lat")], pch = ".", col="red")

rm(gbif_triphysa)

triphysa_clean$origin <- "GBIF_Triphysa"

#--------------------------#
#### GBIF - Coenonympha ####
#--------------------------#

## Load the Coenonympha GBIF table
gbif_coen <- fread(here("./occurrence_data/data/gbif_coenonympha/0014954-240506114902167.csv"), #look at fread() as it is faster than read.csv()
                       header=TRUE,
                       sep="\t",
                       select=c('species',
                                'occurrenceStatus',
                                'decimalLatitude',
                                'decimalLongitude'
                                ,"coordinateUncertaintyInMeters",
                                "institutionCode",
                                "countryCode")) #change retained columns if necessary

coen_clean <- gbif_trimmer(gbif_coen)

# Map the occurrence data: are some points in the ocean in mid africa, so cut away by lat
maps::map("world", xlim = range(coen_clean$Lon), ylim = range(coen_clean$Lat))  # if the map doesn't appear right at first, run this command again
points(coen_clean[ , c("Lon", "Lat")], pch = ".", col="red")

coen_clean <- coen_clean %>% 
  filter(Lat > 0)

rm(gbif_coen)

coen_clean$origin <- "GBIF_Coen"

#-------------------------#
#### GBIF - Oressinoma ####
#-------------------------#

# Load the data
gbif_ores <- fread(here("./occurrence_data/data/gbif_oressinoma/0013405-240506114902167.csv"), #look at fread() as it is faster than read.csv()
                   header=TRUE,
                   sep="\t",
                   select=c('species',
                            'occurrenceStatus',
                            'decimalLatitude',
                            'decimalLongitude'
                            ,"coordinateUncertaintyInMeters",
                            "institutionCode",
                            "countryCode")) #change retained columns if necessary

# Clean the data
ores_clean <- gbif_trimmer(gbif_ores)

# Map the occurrence data: everything seems fine
maps::map("world", xlim = range(ores_clean$Lon), ylim = range(ores_clean$Lat))  # if the map doesn't appear right at first, run this command again
points(ores_clean[ , c("Lon", "Lat")], pch = ".", col="red")

rm(gbif_ores)

ores_clean$origin <- "GBIF_Ores"

#---------------------------------#
#### iNaturalist - Coenonympha ####
#---------------------------------#

# Not all of the inaturalist listings of Coenonympha are on GBIF
# I have pulled the data from iNaturalist for Coenonympha with the only criteria being that they must be researchgrade

# Load the data; downloaded 15 May 2024; do it again, pulling the country name
inat_coen <- fread(here("./occurrence_data/data/inaturalist_coenonympha/observations-436600.csv"), #look at fread() as it is faster than read.csv()
                   header=TRUE,
                   sep=",",
                   select=c('scientific_name',
                            'latitude',
                            'longitude',
                            "positional_accuracy",
                            "public_positional_accuracy"))

# The data columns are quite different for inaturalist compared to GBIF so they will be handled without the gbif_trimmer() function

# Get lon/lat into a standard column
inat_coen$Lat <- inat_coen$latitude
inat_coen$Lon <- inat_coen$longitude

# Get lon/lat into a format expected by CoordinateCleaner
inat_coen$decimalLatitude <- inat_coen$latitude
inat_coen$decimalLongitude <- inat_coen$longitude

# Get the binomial names by dropping any subspecies epithets
inat_coen$species <- unlist(lapply(inat_coen$scientific_name, function(x) paste(stringr::word(x,1:2), collapse=" ")))

# I'm not sure on the difference between positional accuracy and public positional accuracy, so we will assume the accuracy is the larger of the two numbers, and assign it to a column
inat_coen$coordinateUncertaintyInMeters <- NA
for(i in 1:length(inat_coen$positional_accuracy)){
  if(is.na(inat_coen$positional_accuracy[i])==TRUE & is.na(inat_coen$public_positional_accuracy[i])==TRUE){
    next
  }else{
    inat_coen$coordinateUncertaintyInMeters[i] <- max(c(inat_coen$positional_accuracy[i],inat_coen$public_positional_accuracy[i]), na.rm=TRUE)
  }
  
}

# Prune the dataset by uncertainty as was done for GBIF entries
inat_coen <- inat_coen %>% 
  filter(complete.cases(decimalLongitude,decimalLatitude), # only retain rows with provided longitude and latitude coordinates
         species!='', # remove rows with no species-level taxonomic assignments
         coordinateUncertaintyInMeters<=5000 # remove coordinates with uncertainties greater than 5km
  )


# Run CoordinateCleaner
# Run the cleaning; note this assumes that decimalLatitude and decimalLongitude are the coordinate names
# And note that there is no filtering by country in this dataset
inat_coen_clean <- inat_coen %>%
  cc_val() %>% #remove entries with unreasonable coordinate values
  cc_equ() %>% #remove records where lat=lon; often erroneous
  cc_sea() %>% #remove points outside of land
  cc_dupl() #remove duplicated entries

# Map the occurrence data: 
maps::map("world", xlim = range(inat_coen_clean$Lon), ylim = range(inat_coen_clean$Lat))
points(inat_coen_clean[, c("Lon", "Lat")], pch = ".", col="red")

# Clean
rm(inat_coen)

inat_coen_clean$origin <- "Inat_Coen"

#--------------------------------#
#### iNaturalist - Oressinoma ####
#--------------------------------#

# Not all of the inaturalist listings of Coenonympha are on GBIF
# I have pulled the data from iNaturalist for Coenonympha with the only criteria being that they must be researchgrade

# Load the data; downloaded 15 May 2024
inat_ores <- fread(here("./occurrence_data/data/inaturalist_oressinoma/observations-436622.csv"), #look at fread() as it is faster than read.csv()
                   header=TRUE,
                   sep=",",
                   select=c('scientific_name',
                            'latitude',
                            'longitude',
                            "positional_accuracy",
                            "public_positional_accuracy",
                            "place_country_name"))

# The data columns are quite different for inaturalist compared to GBIF so they will be handled without the gbif_trimmer() function

# Get lon/lat into a standard column
inat_ores$Lat <- inat_ores$latitude
inat_ores$Lon <- inat_ores$longitude

# Get lon/lat into a format expected by CoordinateCleaner
inat_ores$decimalLatitude <- inat_ores$latitude
inat_ores$decimalLongitude <- inat_ores$longitude

# Get the binomial names by dropping any subspecies epithets
inat_ores$species <- unlist(lapply(inat_ores$scientific_name, function(x) paste(stringr::word(x,1:2), collapse=" ")))

# I'm not sure on the difference between positional accuracy and public positional accuracy, so we will assume the accuracy is the larger of the two numbers, and assign it to a column
inat_ores$coordinateUncertaintyInMeters <- NA
for(i in 1:length(inat_ores$positional_accuracy)){
  if(is.na(inat_ores$positional_accuracy[i])==TRUE & is.na(inat_ores$public_positional_accuracy[i])==TRUE){
    next
  }else{
    inat_ores$coordinateUncertaintyInMeters[i] <- max(c(inat_ores$positional_accuracy[i],inat_ores$public_positional_accuracy[i]), na.rm=TRUE)
  }
}

# Prune the dataset by uncertainty as was done for GBIF entries
inat_ores <- inat_ores %>% 
  filter(complete.cases(decimalLongitude,decimalLatitude), # only retain rows with provided longitude and latitude coordinates
         species!='', # remove rows with no species-level taxonomic assignments
         coordinateUncertaintyInMeters<5000 # remove coordinates with uncertainties greater than 5km
  )


# Run CoordinateCleaner
# Run the cleaning; note this assumes that decimalLatitude and decimalLongitude are the coordinate names
# And note that there is no filtering by country in this dataset
inat_ores_clean <- inat_ores %>%
  cc_val() %>% #remove entries with unreasonable coordinate values
  cc_equ() %>% #remove records where lat=lon; often erroneous
  cc_sea() %>% #remove points outside of land
  cc_dupl() #remove duplicated entries

# Map the occurrence data: all good
maps::map("world", xlim = range(inat_ores_clean$Lon), ylim = range(inat_ores_clean$Lat))
points(inat_ores_clean[, c("Lon", "Lat")], pch = ".", col="red")

# Clean
rm(inat_coen)

inat_ores_clean$origin <- "Inat_Ores"

#---------------------#
#### Laurence data ####
#---------------------#

# This seems to be a Swiss database; CSCF Info Fauna

cscf_data <- read.csv(here("./occurrence_data/data/L_despres_sql_uni.csv"),stringsAsFactors=FALSE,
                          fileEncoding="latin1")

# Add columns for the lon/lat to match other datasets, and the gbif datasets
cscf_data$Lon <- cscf_data$LON
cscf_data$Lat <- cscf_data$LAT
cscf_data$decimalLongitude <- cscf_data$LON
cscf_data$decimalLatitude <- cscf_data$LAT
cscf_data$occurrenceStatus <- "PRESENT"

# Make the species column and make sure its just the binomial name of each species
cscf_data$species <- unlist(lapply(cscf_data$Taxon, function(x) paste(stringr::word(x,1:2), collapse=" ")))

# Add a column for the countryCode - most things are in switzerland but table(cscf_data$Comune..i.[which(cscf_data$Cantone..i.=="")]) reveals a few places to be manually changed
cscf_data$countryCode <- "CH"
cscf_data$countryCode[cscf_data$countryCode %in% c("France","Ain","Haute-Savoie")] <- "FR"
cscf_data$countryCode[cscf_data$countryCode %in% c("BALZERS FL","ESCHEN FL","GAMPRIN FL","LIECHTENSTEIN","MAUREN FL","PLANKEN","RUGGEL FL","SCHAAN FL","TRIESEN","TRIESENBERG FL","VADUZ FL")] <- "LI"
cscf_data$countryCode[cscf_data$countryCode %in% c("ALLEMAGNE")] <- "DE"
cscf_data$countryCode[cscf_data$countryCode %in% c("AUTRICHE")] <- "AT"
cscf_data$countryCode[cscf_data$countryCode %in% c("ITALIE")] <- "IT"

# get the maximum coordinate uncertainty for the range of the radius variable which starts in the format "min - max"
cscf_data$coordinateUncertaintyInMeters <- gsub(".* - ","",cscf_data$Raggio)
  
# As the data now matches formating for the gbif sets, we can trim using the gbif trimmer

cscf_clean <- gbif_trimmer(cscf_data)

# Map the occurrence data: all good
maps::map("world", xlim = range(cscf_clean$Lon), ylim = range(cscf_clean$Lat))
points(cscf_clean[, c("Lon", "Lat")], pch = ".", col="red")

rm(cscf_data)

cscf_clean$origin <- "CSCF"

#----------------------#
#### Corradini data ####
#----------------------#

# Need to find out who this Pierre Corradini person is

corra_data <- read.csv(here("./occurrence_data/data/Data_Coll_Coenonympha_200821_PCORRADINI_V1.0.csv"),stringsAsFactors=FALSE,
                       fileEncoding="latin1")

# Replace commas with decimal points; there are two entries where the lon value ends with an exclamation; we'll ignore them
corra_data$Lon <- as.numeric(as.character(gsub(",",".", corra_data$Lien_Stations..Coord_Long)))
corra_data$Lat <- as.numeric(as.character(gsub(",",".", corra_data$Lien_Stations..Coord_Lat)))

# species column
corra_data$species <- corra_data$Lien_Taxons..c_Binome_latin

# Filter for complete cases of Lon+Lat
corra_data <- corra_data %>% filter(complete.cases(Lon,Lat))

# Remove some extreme cases, this time caused by the omission of a comma
# There are more outliers where lon and lat appear to be flipped; delete them
# We will remove them by ID
corra_bad_ids <- c(7740,7741,7753,7754,7853,2504,2505,2508,2509,7713,7714)
corra_data <- corra_data[-c(which(corra_data$ID_Col_PCO %in% corra_bad_ids)),]

# Map the occurrence data: all good
maps::map("world", xlim = range(corra_data$Lon), ylim = range(corra_data$Lat))
points(corra_data[, c("Lon", "Lat")], pch = ".", col="red")

corra_data$origin <- "Corra"

#----------------------#
#### Zhakarova data ####
#----------------------#

# Load the data; occ points were manually cleaned as they were just unusable before with too many formats
zhak_data <- read.csv(here("./occurrence_data/data/Samples_Coenonympha_Urals_2020_edit.csv"),stringsAsFactors=FALSE,
                      fileEncoding="latin1")

# There are some coordinate columns with question marks in them; remove these data
zhak_data <- zhak_data[-c(grep("\\?",zhak_data$N),grep("\\?",zhak_data$E)),]

# change the degree symbol in this dataset to a space using a function
get_dd <- function(coordinate){
  
  # Split the coordinates, removing any leading zeros which are common
  deg <- str_remove(word(coordinate,1), "^0+")
  min <- str_remove(word(coordinate,2), "^0+")
  sec <- str_remove(word(coordinate,3), "^0+")
  
  
  # Make a string where the coordinate components are separated by spaces
  # if sec is empty, do it one way, otherwise do it another way
  if(sec==""){
    coord <- paste(deg,min,sep=" ")
    
    dd <- conv_unit(coord,from = 'deg_min_sec', to = 'dec_deg')
    
    return(dd)
    
  }else{
    
    coord <- paste(deg,min,sec,sep=" ")
    
    dd <- conv_unit(coord,from = 'deg_min_sec', to = 'dec_deg')
    
    return(dd)
  }
}

# Convert to decimal degrees
zhak_data$Lat <- as.numeric(unlist(lapply(zhak_data$N, function(x) get_dd(x))))
zhak_data$Lon <- as.numeric(unlist(lapply(zhak_data$E, function(x) get_dd(x))))

# Repair the species column
zhak_data$species <- paste("Coenonympha", zhak_data$species)

# Pruning the dataset by uncertainty is not possible but we can prune by whether or not complete cases are found
zhak_data <- zhak_data %>% 
  filter(complete.cases(Lat,Lon), # only retain rows with provided longitude and latitude coordinates
         species!='' # remove rows with no species-level taxonomic assignments
  )

zhak_data$decimalLongitude <- zhak_data$Lon
zhak_data$decimalLatitude <- zhak_data$Lat

# Run CoordinateCleaner
# Run the cleaning; note this assumes that decimalLatitude and decimalLongitude are the coordinate names
# And note that there is no filtering by country in this dataset
zhak_clean <- zhak_data %>%
  cc_val() %>% #remove entries with unreasonable coordinate values
  cc_equ() %>% #remove records where lat=lon; often erroneous
  cc_sea() %>% #remove points outside of land
  cc_dupl() #remove duplicated entries

# Map the occurrence data: all good
maps::map("world", xlim = range(zhak_clean$Lon), ylim = range(zhak_clean$Lat))
points(zhak_clean[, c("Lon", "Lat")], pch = ".", col="red")

# Clean up
rm(zhak_data)

# Record origin dataset
zhak_clean$origin <- "Zhakarova"

#------------------#
#### Data Merge ####
#------------------#

# Rbind the species and lon/lat columns from every dataset and then remove duplicates
gbif_inat_data <- rbind(coen_clean,triphysa_clean,ores_clean,inat_coen_clean,inat_ores_clean, fill=TRUE)
gbif_inat_data <- gbif_inat_data %>% select(species, Lon, Lat, coordinateUncertaintyInMeters, origin)

other_data <- bind_rows(cscf_clean,zhak_clean,corra_data)
other_data$coordinateUncertaintyInMeters <- as.numeric(as.character(other_data$coordinateUncertaintyInMeters))
other_data <- other_data %>% select(species, Lon, Lat, coordinateUncertaintyInMeters,origin)

all_data <- as.data.frame(bind_rows(gbif_inat_data,other_data))

#-----------------------------#
#### Final Clean Merge Data ####
#-----------------------------#

# Remove duplicate values
all_data_dedup <- cc_dupl(all_data,lon = "Lon",
          lat = "Lat",
          species = "species") #remove duplicated entries

# Change species names to match exactly what is in my tree
# check the names
table(all_data_dedup$species)

# Remove the Coenonympha NA species introduced in the inat_coen dataset
all_data_dedup <- all_data_dedup[-which(all_data_dedup$species=="Coenonympha NA"),]

# modify the names of species - haydeni -> haydenii
all_data_dedup$species[all_data_dedup$species=="Coenonympha haydeni"] <- "Coenonympha haydenii"

# modify the names of species - T. phryne -> C. phryne
all_data_dedup$species[all_data_dedup$species=="Triphysa phryne"] <- "Coenonympha phryne"

# modify the names of species - according to CSANÁDY and GÁBOROVÁ (2023), C. amyntas and C. iphis are synonyms of C. arcania
all_data_dedup$species[all_data_dedup$species=="Coenonympha iphis" | all_data_dedup$species=="Coenonympha amyntas"] <- "Coenonympha arcania"

# Consolidate the many subspecies of tullia into tullia; following https://mountainscholar.org/items/c278be4a-d10a-4c25-9417-491d93589441
t_subs <- c("Coenonympha brenda","Coenonympha caeca","Coenonympha california","Coenonympha elko","inornata","Coenonympha ochracea")
all_data_dedup$species[all_data_dedup$species %in% t_subs] <- "Coenonympha tullia"

# Separate palearctic and nearctic tullia using a longitudinal value of -25
all_data_dedup$species[all_data_dedup$species=="Coenonympha tullia"] <- "Coenonympha tullia_PAL"
all_data_dedup$species[all_data_dedup$species=="Coenonympha tullia_PAL" & all_data_dedup$Lon < -25] <- "Coenonympha tullia_NEA"


# Remove outlier points
all_data_dedup <- all_data_dedup %>%
  group_by(species) %>%
  cc_outl(lon="Lon",
          lat="Lat",
          species="species")

# Ensure that coordinate uncertainty is no greater than 5km
all_data_dedup_final <- all_data_dedup %>%
  group_by(species) %>%
  filter(coordinateUncertaintyInMeters<=5000)

dar <- all_data_dedup_final[which(all_data_dedup_final$species=="Coenonympha darwiniana"),]
maps::map("world", xlim = range(dar$Lon), ylim = range(dar$Lat))
points(dar[, c("Lon", "Lat")], pch = ".", col="red")


### Still to do; make sure no outlier coordinates; the cc_outl function did not work well (see darwiniana for example)
### Rename macromma -> cephalidarwiniana; rename C. dorus austauti -> austauti; rename C. glycerion iphioides -> iphioides
### Find more data for missing species, cephalidarwiniana (1), austauti (0), mongolica (3), dohrnii (0), Sinonympha amoena (0), semenovi (4), 

#write.csv(all_data_dedup,here("./occurrence_data/outputs/all_occ_data.csv"),row.names = FALSE)
