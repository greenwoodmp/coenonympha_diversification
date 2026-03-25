rm(list=ls())

#-------------#
#### Goals ####
#-------------#

# 

#------------------------#
#### Loading Packages ####
#------------------------#

# Load the package (after installation, see above).
library(ape)
library(optimx)
library(GenSA)
library(rexpokit)
library(cladoRcpp)
library(snow)
library(parallel)
library(here)

#---------------------------------------#
#### Loading BioGeoBEARS and sources ####
#---------------------------------------#

library(BioGeoBEARS)
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_add_fossils_randomly_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_basics_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_calc_transition_matrices_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_classes_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_detection_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_DNA_cladogenesis_sim_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_extract_Qmat_COOmat_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_generics_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_models_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_on_multiple_trees_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_plots_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_readwrite_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_simulate_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_SSEsim_makePlots_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_SSEsim_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_stochastic_mapping_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_stratified_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/BioGeoBEARS_univ_model_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/calc_uppass_probs_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/calc_loglike_sp_v01.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/get_stratified_subbranch_top_downpass_likelihoods_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/runBSM_v1.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/stochastic_map_given_inputs.R")
source("http://phylo.wdfiles.com/local--files/biogeobears/summarize_BSM_tables_v1.R")
calc_loglike_sp = compiler::cmpfun(calc_loglike_sp_prebyte)    # crucial to fix bug in uppass calculations
calc_independent_likelihoods_on_each_branch = compiler::cmpfun(calc_independent_likelihoods_on_each_branch_prebyte)
# slight speedup hopefully

#-------------------------------#
# SETUP: YOUR WORKING DIRECTORY #
#-------------------------------#

# Set your working directory for output files
# default here is your home directory ("~")
# Change this as you like
wd <- here("./biogeography/Outputs")
setwd(wd)

# Double-check your working directory with getwd()
getwd()


#--------------------#
#### Loading Data ####
#--------------------#

# Load in tree
trfn <- here("./beast/Data/new_beast/busco_bd_unconstrained_combined_mcc.trees")
tr <- treeio::read.beast(trfn)
tr <- tr@phylo

# Export a newick tree that can be used by biogeobears (ape's read.tree doesn't handle the beast nexus well)
write.tree(tr, file=here("./biogeography/Data/mcc_for_biogeobears.nwk"))
trfn <- here("./biogeography/Data/mcc_for_biogeobears.nwk")
tr <- read.tree(trfn) 

# Get geographic range data:
geogfn <- here("./biogeography/Data/coenonympha_geography_no_head.data")
tipranges = getranges_from_LagrangePHYLIP(lgdata_fn=geogfn)
tipranges

#---------------------#
#### Tree Plotting ####
#---------------------#

# Maximum range size observed:
max(rowSums(dfnums_to_numeric(tipranges@df)))

# Set the maximum number of areas any species may occupy; this cannot be larger 
# than the number of areas you set up, but it can be smaller.
max_range_size <- 6

# To check the number of states for a given number of ranges, try:
numstates_from_numareas(numareas=6, maxareas=4, include_null_range=TRUE)
numstates_from_numareas(numareas=6, maxareas=4, include_null_range=FALSE)

#------------------------------#
#### DEC AND DEC+J ANALYSIS ####
#------------------------------#

#######################################################
# Run DEC
#######################################################

# Intitialize a default model (DEC model)
BioGeoBEARS_run_object <- define_BioGeoBEARS_run()

# Give BioGeoBEARS the location of the phylogeny Newick file
BioGeoBEARS_run_object$trfn <- trfn

# Give BioGeoBEARS the location of the geography text file
BioGeoBEARS_run_object$geogfn <- geogfn

# Input the maximum range size
BioGeoBEARS_run_object$max_range_size = max_range_size

BioGeoBEARS_run_object$min_branchlength <- 0.000001    # Min to treat tip as a direct ancestor (no speciation event)
BioGeoBEARS_run_object$include_null_range <- TRUE    # set to FALSE for e.g. DEC* model, DEC*+J, etc.

BioGeoBEARS_run_object$on_NaN_error <- -1e50    # returns very low lnL if parameters produce NaN error (underflow check)
BioGeoBEARS_run_object$speedup <- TRUE          # shorcuts to speed ML search; use FALSE if worried (e.g. >3 params)
BioGeoBEARS_run_object$use_optimx <- TRUE

BioGeoBEARS_run_object$num_cores_to_use = 1

BioGeoBEARS_run_object$force_sparse <- FALSE

BioGeoBEARS_run_object <- readfiles_BioGeoBEARS_run(BioGeoBEARS_run_object)

BioGeoBEARS_run_object$return_condlikes_table = TRUE
BioGeoBEARS_run_object$calc_TTL_loglike_from_condlikes_table = TRUE
BioGeoBEARS_run_object$calc_ancprobs = TRUE    # get ancestral states from optim run

# Set up DEC model
# (nothing to do; defaults)

# Look at the BioGeoBEARS_run_object; it's just a list of settings etc.
BioGeoBEARS_run_object

# This contains the model object
BioGeoBEARS_run_object$BioGeoBEARS_model_object

# This table contains the parameters of the model 
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table

# Run this to check inputs. Read the error messages if you get them!
BioGeoBEARS_run_object <- fix_BioGeoBEARS_params_minmax(BioGeoBEARS_run_object=BioGeoBEARS_run_object)
check_BioGeoBEARS_run(BioGeoBEARS_run_object)

# For a slow analysis, run once, then set runslow=FALSE to just 
# load the saved result.
runslow = FALSE
resfn = "coenonympha_DEC_M0.Rdata"
if (runslow)
{
  res = bears_optim_run(BioGeoBEARS_run_object)
  res    
  
  save(res, file=resfn)
  resDEC = res
} else {
  # Loads to "res"
  load(resfn)
  resDEC = res
}

#######################################################
# Plot ancestral states - DEC
#######################################################
analysis_titletxt ="BioGeoBEARS DEC"

# Setup
results_object = resDEC
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# States
res2 = plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="text", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)

# Pie chart
plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)

#export 6x10

#######################################################
# Run DEC+J
#######################################################

BioGeoBEARS_run_object = define_BioGeoBEARS_run()
BioGeoBEARS_run_object$trfn = trfn
BioGeoBEARS_run_object$geogfn = geogfn
BioGeoBEARS_run_object$max_range_size = max_range_size
BioGeoBEARS_run_object$min_branchlength = 0.000001    # Min to treat tip as a direct ancestor (no speciation event)
BioGeoBEARS_run_object$include_null_range = TRUE    # set to FALSE for e.g. DEC* model, DEC*+J, etc.

# Speed options and multicore processing if desired
BioGeoBEARS_run_object$on_NaN_error = -1e50    # returns very low lnL if parameters produce NaN error (underflow check)
BioGeoBEARS_run_object$speedup = TRUE          # shorcuts to speed ML search; use FALSE if worried (e.g. >3 params)
BioGeoBEARS_run_object$use_optimx = TRUE    # if FALSE, use optim() instead of optimx();
# if "GenSA", use Generalized Simulated Annealing, which seems better on high-dimensional
# problems (5+ parameters), but seems to sometimes fail to optimize on simple problems
BioGeoBEARS_run_object$num_cores_to_use = 1
BioGeoBEARS_run_object$force_sparse = FALSE    # force_sparse=TRUE causes pathology & isn't much faster at this scale

BioGeoBEARS_run_object = readfiles_BioGeoBEARS_run(BioGeoBEARS_run_object)

# Good default settings to get ancestral states
BioGeoBEARS_run_object$return_condlikes_table = TRUE
BioGeoBEARS_run_object$calc_TTL_loglike_from_condlikes_table = TRUE
BioGeoBEARS_run_object$calc_ancprobs = TRUE    # get ancestral states from optim run

dstart = resDEC$outputs@params_table["d","est"]
estart = resDEC$outputs@params_table["e","est"]
jstart = 0.1

# Input starting values for d, e
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["d","init"] = dstart
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["d","est"] = dstart
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["e","init"] = estart
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["e","est"] = estart

# Add j as a free parameter
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["j","type"] = "free"
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["j","init"] = jstart
BioGeoBEARS_run_object$BioGeoBEARS_model_object@params_table["j","est"] = jstart

BioGeoBEARS_run_object = fix_BioGeoBEARS_params_minmax(BioGeoBEARS_run_object=BioGeoBEARS_run_object)
check_BioGeoBEARS_run(BioGeoBEARS_run_object)

resfn_decj = "Coenonympha_DEC+J_M0_unconstrained_v1.Rdata"
runslow = FALSE
if (runslow)
{
  #sourceall("/Dropbox/_njm/__packages/BioGeoBEARS_setup/")
  
  res = bears_optim_run(BioGeoBEARS_run_object)
  res    
  
  save(res, file=resfn_decj)
  
  resDECj = res
} else {
  # Loads to "res"
  load(resfn_decj)
  resDECj = res
}


#######################################################
# Plot ancestral states - DEC+J
#######################################################
analysis_titletxt ="BioGeoBEARS DEC+J"

# Setup
results_object = resDECj
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# States
res2 = plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="text", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)

# Pie chart
plot_BioGeoBEARS_results(results_object, analysis_titletxt, addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)



































# Using a function from another script for ease of tip renaming
rename_tips <- function(tree){
  tips_fit <- data.frame(tree$tip.label)
  colnames(tips_fit) <- "Accession"
  tips_fit <- dplyr::left_join(tips_fit,
                        accession_data,
                        by="Accession")
  tree$tip.label <- tips_fit$Name
  return(tree)
}

tree_uce@phylo <- rename_tips(tree_uce@phylo)

# Check what the root node is and remove the posterior value from it; it is node 34
plot(tree_uce@phylo)
nodelabels()

tree_uce@data$posterior[which(tree_uce@data$node==34)] <- NA

## with ggtree
#cols <- scale_color(tree_uce, by="height")
background <- data.frame(lower = seq( 0  , 3  , 1.5 ), 
                         upper = seq( 1.5, 4.5, 1.5 ),
                         col = letters[1:3])
p <- ggtree(tree_uce) + theme_tree2() +
  #geom_text(aes(label=label), size=3, color=cols, hjust=-.3) +
  geom_range("CAheight_0.95_HPD", color='red', size=2, alpha=.5)+
  geom_text2(aes(label=round(as.numeric(posterior), 2),
                 x=branch), vjust=-0.5)+ 
  geom_tiplab(align=TRUE, linesize=.3)+
  xlim(-43,9)

revts(p)

## with strap and geoPhylo
# Following https://davidcerny.github.io/post/plotting_beast/
tree_nex <- read.nexus("~/PhD/phylogenomics/beast/Data/unconstrained_bd_busco_mcc.nex")

tree_nex <- rename_tips(tree_nex)
tree_nex$root.time <- max(nodeHeights(tree_nex))

geoscalePhylo(ladderize(tree_nex, right = F), x.lim = c(0, 43), cex.tip = 0.7, cex.age = 1.3, cex.ts = 1)

# Adding 95 HPD
if(!require("phyloch")) {
  install.packages("remotes")
  remotes::install_github("fmichonneau/phyloch")
}
library(phyloch)

annot_tree <- phyloch::read.beast("~/PhD/phylogenomics/beast/Data/unconstrained_bd_busco_mcc.nex")

annot_tree <- drop.tip(annot_tree, c("CP06_89","CP07_71"))

# To account for dropped tips, the first entry of every metadate row (node heights etc) must be removed; these entries start from annot_tree[6 onwards]
data <- names(annot_tree)[6:30]
for(i in 6:length(annot_tree)){
  annot_tree[[i]] <- annot_tree[[i]][-1]
}


annot_tree <- rename_tips(annot_tree)


if (is.null(annot_tree$`CAheight_95%_HPD_MIN`)) {
  annot_tree$min_ages <- annot_tree$`height_95%_HPD_MIN`
  annot_tree$max_ages <- annot_tree$`height_95%_HPD_MAX`
} else {
  annot_tree$min_ages <- annot_tree$`CAheight_95%_HPD_MIN`
  annot_tree$max_ages <- annot_tree$`CAheight_95%_HPD_MAX`
}

if (is.null(annot_tree$`CAheight_95%_HPD_MIN`)) {
  annot_tree$min_ages <- annot_tree$`height_95%_HPD_MIN`
  annot_tree$max_ages <- annot_tree$`height_95%_HPD_MAX`
} else {
  annot_tree$min_ages <- annot_tree$`CAheight_95%_HPD_MIN`
  annot_tree$max_ages <- annot_tree$`CAheight_95%_HPD_MAX`
}

annot_tree$root.time <- max(nodeHeights(annot_tree))
geoscalePhylo(ladderize(annot_tree, right = F), x.lim = c(-5, 22.5),
              width=2,
              cex.tip = 1.1, cex.age = 1, cex.ts = 1,
              units=c("Period","Age"))
T1 <- get("last_plot.phylo", envir = .PlotPhyloEnv)

for(i in (Ntip(annot_tree) + 1):(annot_tree$Nnode + Ntip(annot_tree))) {
  lines(x = c(T1$root.time - annot_tree$min_ages[i - Ntip(annot_tree)],
              T1$root.time - annot_tree$max_ages[i - Ntip(annot_tree)]),
        y = rep(T1$yy[i], 2), lwd = 6, lend = 0,
        col = make.transparent("#F0803C", 0.8))
}

#export as 10x8

# Plot it again, showing where MEDUSA estimates a rate shift

# Get a list of edges and recolor them for the rate categories


# Actually had to find the right edges by first running geoscalephylo then edgelabels()
# The recoloring happens at the split of the 4 main clades, around node 36/edge 16

edge_cols <- rep("red", length(annot_tree$edge[,1]))
edge_cols[c(2,1,3,4,5,8,7,9,10,11,12,13,6,14,15)] <- "black"

geoscalePhylo(ladderize(annot_tree, right = F), x.lim = c(-5, 22.5),
              width=2,
              cex.tip = 1.1, cex.age = 1, cex.ts = 1,
              units=c("Period","Age"), 
              edge.color=edge_cols
              )

## With ggtree+deeptime

beast <- treeio::read.beast("~/PhD/phylogenomics/beast/Data/unconstrained_bd_busco_mcc.nex")

beast@phylo <- rename_tips(beast@phylo)

# Because ggtree plots with crown at time zero, we need to push the plot back in time by the max branching age to have the tips at time = 0

# As part of this, we should find the crown age
crown_age <- max(branching.times(beast@phylo))


beast@data$range <- lapply(beast@data$CAheight_0.95_HPD, function(x) x*-1)
beast@data$neg_median <- lapply(beast@data$CAheight_median, function(x) x*-1)

beast_mod <- beast
beast_mod@data <- beast_mod@data[,1:3]
beast_mod@data$CAheight_0.95_HPD <- lapply(beast@data$CAheight_0.95_HPD, function(x) x*-1)
beast_mod@data$CAheight_mean <- lapply(beast_mod@data$CAheight_mean, function(x) x*-1)
beast_mod@data$CAheight_median <- lapply(beast_mod@data$CAheight_median, function(x) x*-1)
beast_mod@data$node <- beast@data$node
beast_mod@data$posterior <- beast@data$posterior

ggtree(beast_mod,position=position_nudge(x=-crown_age))+
  #coord_geo(xlim = c(-50,12), ylim = c(-2,Ntip(beast@phylo)), pos = "bottom",
   #size = 4, abbrv = FALSE, neg = TRUE)+
  geom_tiplab(align=TRUE, linetype='dashed', linesize=.3, offset=-crown_age+1) + 
  geom_range("CAheight_0.95_HPD", color="#008a8b", size=2, alpha=.5, position=position_nudge(x=-100))+ 
  geom_text2(aes(label=round(as.numeric(posterior), 2), 
                 x=branch-crown_age), vjust=-0.5)+
  scale_x_continuous(breaks = seq(-50, 0, 5), labels = -seq(-50, 0, 5))+
  theme_tree2()

p+geom_range(list(c(-4,-5)))



### Using solution in https://groups.google.com/g/bioc-ggtree/c/wuAlY9phL9Q
library(dplyr)
minmax <- t(matrix(unlist(beast@data$height_0.95_HPD),nrow=2))

bar_df <- data.frame(node_id=as.integer(beast@data$node),as.data.frame(minmax))
names(bar_df) <- c('node_id','min','max') 
bar_df <- bar_df %>% filter(node_id > Ntip(beast@phylo))

x_max <- max(bar_df$max)

p <- ggtree(beast)
bar_df <- bar_df %>% left_join(p$data, by=c('node_id'='node')) %>% select(node_id,min,max,y)

# set up axis tick labels to only print every 5th
nums <- seq(-45, 0, 1)
look_for_5s <- which(nums%%5==0)
labs <- rep("", length(seq(-45, 0, 1)))
labs[look_for_5s] <- nums[look_for_5s]
labs <- gsub("-","",labs)

b_stages <- ggtree(beast,position=position_nudge(x=-crown_age))+
  coord_geo(xlim = c(-45,12), ylim = c(-0,Ntip(beast@phylo)+1), pos = "top",
  size = 4, abbrv = FALSE, neg = TRUE, dat="stages",
  skip=c("Oligocene","Miocene","Pliocene", "Pleistocene", "Holocene","Eocene"),
  fill=c("#008a8b","#D6FFFF","#008a8b","#D6FFFF","#008a8b","#D6FFFF"), alpha = 0.6)+
  geom_segment(data=bar_df, aes(x=-min, y=y, xend=-max, yend=y), color="#008a8b", alpha=0.5, linewidth=2.5, lineend = "round")+
  geom_tiplab(align=FALSE, linesize=.3, offset=-crown_age+1) + 
  #geom_range("CAheight_0.95_HPD", color="#008a8b", size=2, alpha=.5, position=position_nudge(x=-100))+ 
  #geom_text2(aes(label=round(as.numeric(posterior), 2), x=branch-crown_age), vjust=-0.5)+
  scale_x_continuous(breaks = seq(-45, 0, 1),
                     labels = labs)+
  #scale_x_continuous(breaks = seq(-45, 0, 5), labels = -seq(-45, 0, 5))+
  theme_tree2()

b_epochs <- ggtree(beast,position=position_nudge(x=-crown_age))+
  coord_geo(xlim = c(-45,12), ylim = c(-0,Ntip(beast@phylo)+1), pos = "top",
            size = 4, abbrv = FALSE, neg = TRUE, dat="epochs",
            skip=c("Oligocene","Miocene","Pliocene", "Pleistocene", "Holocene","Eocene"),
            fill=c("#008a8b","#D6FFFF","#008a8b","#D6FFFF","#008a8b","#D6FFFF"), alpha = 0.6)+
  geom_segment(data=bar_df, aes(x=-min, y=y, xend=-max, yend=y), color="#008a8b", alpha=0.5, linewidth=2.5, lineend = "round")+
  geom_tiplab(align=FALSE, linesize=.3, offset=-crown_age+1) + 
  #geom_range("CAheight_0.95_HPD", color="#008a8b", size=2, alpha=.5, position=position_nudge(x=-100))+ 
  #geom_text2(aes(label=round(as.numeric(posterior), 2), x=branch-crown_age), vjust=-0.5)+
  scale_x_continuous(breaks = seq(-45, 0, 1),
                     labels = labs)+
  #scale_x_continuous(breaks = seq(-45, 0, 5), labels = -seq(-45, 0, 5))+
  theme_tree2(bgcolor = 'transparent')+
  theme(
    panel.background = element_rect(fill='transparent'),
    plot.background = element_rect(fill='transparent', color=NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.background = element_rect(fill='transparent'),
    legend.box.background = element_rect(fill='transparent')
  )
  

#export as 10w x 7h inches

# start plotting, exporting with height=8, width=4 inches
pdf(file="~/PhD/phylogenomics/beast/Outputs/time_tree.pdf",
    height=7, width=10)

b_epochs

dev.off()

pdf(file="~/PhD/phylogenomics/beast/Outputs/time_tree_stages.pdf",
    height=7, width=10)

b_stages

dev.off()



#pies_gcf <- 

#p <- b + geom_segment(aes(x=-min, y=y, xend=-max, yend=y), data=bar_df, color="#008a8b", alpha=0.5, linewidth=2, lineend = "round") #+
  geom_range(range='height_0.95_HPD', branch.length='height_median', color='red')




### wthout offset




ggtree(beast_mod, right = FALSE)+
  coord_geo(xlim = c(0,50), ylim = c(-2,Ntip(beast@phylo)), pos = "bottom",
  size = 4, abbrv = FALSE, neg = FALSE)+
  geom_tiplab(align=TRUE, linetype='dashed', linesize=.3) + 
  geom_range("CAheight_0.95_HPD", color="#008a8b", size=2, alpha=.5, position=position_nudge(x=-100))+ 
  geom_text2(aes(label=round(as.numeric(posterior), 2), x=branch), vjust=-0.5)+
  #scale_x_continuous(breaks = seq(-50, 0, 5), labels = -seq(-50, 0, 5))+
  theme_tree2()
