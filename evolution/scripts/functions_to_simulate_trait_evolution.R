
# This script contains functions for simulating traits produced under different evolutionary processes, including brownian motion (bm), a selection-driven process - ornstein-uhlenbeck (ou), and a trait where values at tips are drawn from a random distribution (white-noise; WN), approximating recent diversification across the tree (see Boucher et al., 2014). The first two functions are straight-forward implementations of the fastBM function in phytools, and the third requires some hard-coding. They are grouped together so that they can be sourced together and have their implementations be clear and readable in a main script.
simulate_bm_trait <- function(tree, sig2, z0){
  trait_mat <- fastBM(tree, sig2=sig2, a=z0) 
  
  return(trait_mat)
}

simulate_ou_trait <- function(tree, sig2, z0, alpha){
  trait_mat <- fastBM(tree, sig2=sig2, a=z0, alpha=alpha, theta=z0) 
  
  return(trait_mat)
}

simulate_delta_trait <- function(tree, sig2, z0, d){
  
  # Rescale the tree branches using a delta transformation; then simulate the trait under brownian motion
  delta_tree <- phytools::rescale(tree,"delta",d)
  trait_mat <- fastBM(delta_tree, sig2=sig2, a=z0) 
  
  return(trait_mat)
}

# Here, sig2 is the variance and a the mean of a distribution from which to sample traits
simulate_wn_trait <- function(tree, sig2, z0){
  
  # Rescale the tree branches using a white noise transformation (essentially forming a star tree); then simulate the trait under brownian motion
  wn_tree <- phytools::rescale(tree,"white",sig2)
  #trait_mat <- rnorm(length(tree$tip.label),z0,sqrt(sig2))
  trait_mat <- fastBM(wn_tree, sig2=sig2, a=z0)
  names(trait_mat) <- tree$tip.label
    
  return(trait_mat)
}