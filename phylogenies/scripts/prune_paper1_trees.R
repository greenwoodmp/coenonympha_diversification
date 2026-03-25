rm(list=ls())

#-----------------#
#### Load Data ####
#-----------------#

# Trees from paper 1 will be subsampled to match tips with the accessions used for the dating analysis, to facilitate easy runs of gCF calculation in IQTREE

#------------------------#
#### Loading Packages ####
#------------------------#
library(here)
library(ape) # for tree reading

#-----------------#
#### Load Data ####
#-----------------#

## Load in the GW trees

# The full 100 kb tree phylogeny list
full_100 <- read.tree(here("./phylogenies/data/gene_trees/all_100kb_trees_ubs.tre"))

# The distane-thinned 100 kb tree phylogeny list
gw_100 <- read.tree(here("./phylogenies/data/gene_trees/100kb_trees_ubs.tre"))

# The distane-thinned 10 kb tree phylogeny list
gw_10 <- read.tree(here("./phylogenies/data/gene_trees/10kb_trees_ubs.tre"))

# The distane-thinned 1 kb tree phylogeny list
gw_1 <- read.tree(here("./phylogenies/data/gene_trees/1kb_trees_ubs.tre"))

## Load in the BUSCO trees
busco <- read.tree(here("./phylogenies/data/gene_trees/busco_tree_files.tre"))

## Load in dated tree
dated <- read.nexus(here("./phylogenies/busco_bd_unconstrained_combined_mcc.trees"))

#-----------------------------#
#### Subsample phylogenies ####
#-----------------------------#

# Read in the file with accession details
accession_data <- read.csv(here("./phylogenies/Accession_names.csv"))

# Trees will be subsampled to one random tip per species using the the below function
# Tips will be renamed with the accession name in the beast tree
tree_subsampler <- function(tree){
  
  # Get the list of tips in the considered tree
  tips <- data.frame(Accession=tree$tip.label)
  
  # Associate the list with the list of accession data, which includes a simple species epithet
  tips_data <- left_join(tips, accession_data, by="Accession")
  
  # set a seed
  set.seed(123)
  
  # Select only one row per species epithet
  tips_data_pruned <- tips_data %>%
    group_by(Species) %>%
    sample_n(size = 1)
  
  # Filter the tree down to just the randomly chosen accession for each species
  pruned_tree <- keep.tip(tree, tips_data_pruned$Accession)
  
  # Because the filtering approach changes tip order, we need to reaasociate the tip labels and accession labels
  tips_again <- data.frame(Accession=pruned_tree$tip.label)
  tips_data_again <- left_join(tips_again, accession_data, by="Accession")
  
  # Replace the accession name with the species epithet to finalize the tree
  pruned_tree$tip.label <- tips_data_again$Name_in_beast
  
  # Added in an unroot call because trees were presumed rooted after original operations
  return(unroot(pruned_tree))
}

gw_100_r <- lapply(gw_100,function(x) tree_subsampler(x))
gw_10_r <- lapply(gw_10,function(x) tree_subsampler(x))
gw_1_r <- lapply(gw_1,function(x) tree_subsampler(x))
full_100_r <- lapply(full_100,function(x) tree_subsampler(x))
busco_r <- lapply(busco,function(x) tree_subsampler(x))

#--------------#
#### Export ####
#--------------#

write.tree(gw_100_r, file=here("./phylogenies/outputs/gw_100_pruned.tre"))
write.tree(gw_10_r, file=here("./phylogenies/outputs/gw_10_pruned.tre"))
write.tree(gw_1_r, file=here("./phylogenies/outputs/gw_1_pruned.tre"))
write.tree(full_100_r, file=here("./phylogenies/outputs/full_100_pruned.tre"))
write.tree(busco_r, file=here("./phylogenies/outputs/busco_pruned.tre"))

# Also, export the dated phylogeny as a simpler ape file
write.tree(dated, file=here("./phylogenies/outputs/dated.tre"))
