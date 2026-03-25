rm(list=ls())

#-------------#
#### Goals ####
#-------------#

# Plot biogeobears plots separated for every scenario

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

# Load tree
trfn <- here("./biogeography/Data/mcc_for_biogeobears.nwk")
tr <- read.tree(trfn) 

# Get geographic range data:
geogfn <- here("./biogeography/Data/coenonympha_geography_no_head.data")
tipranges = getranges_from_LagrangePHYLIP(lgdata_fn=geogfn)
tipranges

## Prepare to combine plots

par(mfrow=c(2,3))

#-----------#
#### DEC ####
#-----------#

load("Coenonympha_DEC_M0.Rdata")
resDEC = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))


# Pie chart
plot_BioGeoBEARS_results(resDEC, "DEC", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)


#-----------#
#### DEC+J ####
#-----------#

load("Coenonympha_DEC+J_M0_unconstrained_v1.Rdata")
resDECj = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))


# Pie chart
plot_BioGeoBEARS_results(resDECj, "DEC+J", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)


#-----------#
#### DIVALIKE ####
#-----------#

load("Coenonympha_DIVALIKE_M0_unconstrained_v1.Rdata")
resdiva = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# Pie chart
plot_BioGeoBEARS_results(resdiva, "DIVALIKE", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)


#-----------#
#### DIVALIKE+J ####
#-----------#

load("Coenonympha_DIVALIKE+J_M0_unconstrained_v1.Rdata")
resdivaj = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))

# Pie chart
plot_BioGeoBEARS_results(resdivaj, "DIVALIKE+J", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)

#-------------------#
#### BAYAREALIKE ####
#-------------------#

load("Coenonympha_BAYAREALIKE_M0_unconstrained_v1.Rdata")
resbay = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))


# Pie chart
plot_BioGeoBEARS_results(resbay, "BAYAREALIKE", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)

#---------------------#
#### BAYAREALIKE+J ####
#---------------------#


load("Coenonympha_BAYAREALIKE+J_M0_unconstrained_v1.Rdata")
resbayj = res


# Setup
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))


# Pie chart
plot_BioGeoBEARS_results(resbayj, "BAYAREALIKE+J", addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=1, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)



## export all together as 15x10 inches portrait


