# Species-site unified dark diversity affinity model ----

#-------------- INDEX

#      1. (OS) Install JAGS in your computer
#      2. (R)  Install R packages
#      3. (R)  Download and load dataset 
#      4. (R)  Write model in a text file
#      5. (R)  Prepare observed variables 
#      6. (R)  Configure Bayesian setting parameters
#      7. (R)  Running MCMC samplings
#      8. (R)  Saving MCMC samplings


#      1. (OS) Install JAGS in your computer ----               

# Install JAGS from below.
# (homepage) https://mcmc-jags.sourceforge.io
# (download page) https://sourceforge.net/projects/mcmc-jags/files/JAGS/

#      2. (R)  Install R packages ----

install.packages("R2jags")
install.packages("DarkDiv")
install.packages("snow")
install.packages("nlist")

#      3. (R)  Download data ----

load("Outputs/02_analysis/01_prab_matrix.Rdata") # presence/absence matrix
load("Outputs/02_analysis/03_suit_matrix.Rdata") # suitability matrix
load("Outputs/01_read_cleaning/03_get_sp_traits.Rdata") # species traits
load("Outputs/01_read_cleaning/04_get_env_covariates.Rdata") # site characteristics

#      4BIS. (R)  Write the model in a text file ----

path.to.species_site.unified.model <- "data_dark/DDA.model.txt"

cat(
  "model{
      #-----  Parameter settings  -----#
    a_sp ~  dt(0, pow(0.5,-2), 1)
  a_site ~ dt(0, pow(0.5,-2), 1)
  
  b1_sp ~ dt(0, pow(2.5,-2), 1)
  b2_sp ~ dt(0, pow(2.5,-2), 1)
  for(g in 1:n_b3_sp){b3_sp_temp[g] ~ dt(0, pow(2.5,-2), 1)}
  for(g in 1:n_b4_sp){b4_sp_temp[g] ~ dt(0, pow(2.5,-2), 1)}
  for(g in 1:n_b5_sp){b5_sp_temp[g] ~ dt(0, pow(2.5,-2), 1)}

  b3_sp <- b3_sp_temp - mean(b3_sp_temp)
  b4_sp <- b4_sp_temp - mean(b4_sp_temp)
  b5_sp <- b5_sp_temp - mean(b5_sp_temp)
  
  b6_sp ~ dt(0, pow(2.5,-2), 1)
  b7_sp ~ dt(0, pow(2.5,-2), 1)

  b1_site ~ dt(0, pow(2.5,-2), 1)
  b2_site ~ dt(0, pow(2.5,-2), 1)
  b3_site ~ dt(0, pow(2.5,-2), 1)
  b4_site ~ dt(0, pow(2.5,-2), 1)
  b5_site ~ dt(0, pow(2.5,-2), 1)
  b6_site ~ dt(0, pow(2.5,-2), 1)
  b7_site ~ dt(0, pow(2.5,-2), 1)
  b8_site ~ dt(0, pow(2.5,-2), 1)
  b9_site ~ dt(0, pow(2.5,-2), 1)
  b10_site ~ dt(0, pow(2.5,-2), 1)
  b11_site ~ dt(0, pow(2.5,-2), 1)
  b12_site ~ dt(0, pow(2.5,-2), 1)
  b13_site ~ dt(0, pow(2.5,-2), 1)
  b14_site ~ dt(0, pow(2.5,-2), 1)


      #-----  Predictor of observed presence / absence  -----#
      for(h in 1:n_observation){
    prab[h] ~  dbern(p[h])
    logit(p[h]) <- logit((1-DDA[h])*suit[h]) + delta
    logit(DDA[h]) <- (logit(dda_sp[species[h]])+logit(dda_site[site[h]]))/2
  }
      
      #-----  Predictor of species dark diversity tendency   -----#
      for(i in 1:n_species){
    logit(dda_sp[i]) <- linear_dda_sp[i]
    linear_dda_sp[i] <- a_sp +
      b1_sp * BODY_SIZE_species[i] + 
      b2_sp * TROPHIC_LEVEL_species[i] +
      b3_sp[BEHAVIOR_species[i]]+
      b4_sp[VERTICAL_DISTRIB_species[i]]+
      b5_sp[EGGS_DISTRIB_species[i]] +
      b6_sp * CLIM_VULN_species[i] +
      b7_sp * DISPERSAL_species[i]
  }
     
      #-----  Predictor of site dark diversity tendency   -----
      for(j in 1:n_site){
    logit(dda_site[j]) <- linear_dda_site[j]
    linear_dda_site[j] <- a_site +
      b1_site * BATHY_site[j] + 
      b2_site * ALGAE_site[j] +
      b3_site * DEAD_MATTE_site[j] + 
      b4_site * MEADOW_P_site[j] +
      b5_site * CORALLIGENOUS_site[j] +
      b6_site * FISHING_site[j]+
      b7_site * URBA_site[j] +
      b8_site * TRAFFIC_site[j]+
      b9_site * MPA_site[j] +
      b10_site * N_BIOCE_site[j] +
      b11_site * ARTIF_site[j] +
      b12_site * MEADOW_C_site[j] +
      b13_site * TEMP_site[j] +
      b14_site * DNA_EFFORT_site[j]

  }
    }",
  file = path.to.species_site.unified.model
)

#      5. (R)  Prepare observed variables ----

# Remove sp with suit = 0

species_all_zero <- apply(suit_sp, 2, function(x) all(is.na(x) | x == 0))
cat("Espèces full-zéro:", sum(species_all_zero), "\n")
cat("Noms:", colnames(suit_sp)[species_all_zero], "\n")
v_suit_sp <- as.vector(suit_sp)


m_prab_sp <- m_prab_sp[, !species_all_zero]
suit_sp   <- suit_sp[, !species_all_zero]

## Vector: presence/absence ----
v_prab_sp <- as.vector(m_prab_sp)

eps <- 1e-6
v_suit_sp <- pmin(pmax(v_suit_sp, eps), 1 - eps)

## Calculation of the delta (δ) constant value -----
delta <- log(mean(v_prab_sp)/(1-mean(v_prab_sp))) - log(mean(v_suit_sp*0.5)/(1-mean(v_suit_sp*0.5))) 

## Metacommunity matrix size ----
n_observation <- length(v_prab_sp)

## The number of species ----
n_species <- ncol(m_prab_sp)

## The number of site ----
n_site <- nrow(m_prab_sp)

## Vector: species ID in the same order as OBSERVATION ----
species <- rep(1:ncol(m_prab_sp), each=nrow(m_prab_sp)) 

## Vector: species name in the same order as OBSERVATION
species_name <- rep(colnames(m_prab_sp), each=nrow(m_prab_sp)) 

## Vector: site ID in the same order as OBSERVATION ----
site <- rep(1:nrow(m_prab_sp), ncol(m_prab_sp))

# Environmental Data ----
D_ENV <- df_ENV  |> 
  dplyr::filter(cell %in% rownames(m_prab_sp)) 
# filter(cell != 7989) |> 
# filter(cell != 1225)

D_ENV$cell <- as.character(D_ENV$cell)

# Pour remplacer les na, mais à revoir
D_ENV$n_bioce <- replace(D_ENV$n_bioce, D_ENV$cell == 7989, mean(D_ENV$n_bioce[is.na(D_ENV$n_bioce)==F]))
D_ENV$professional_fishing <- replace(D_ENV$professional_fishing, D_ENV$cell == 2801, mean(D_ENV$professional_fishing[is.na(D_ENV$professional_fishing)==F]))
D_ENV$urbanization <- replace(D_ENV$urbanization, D_ENV$cell == 2801, mean(D_ENV$urbanization[is.na(D_ENV$urbanization)==F]))
D_ENV$marine_traffic <- replace(D_ENV$marine_traffic, D_ENV$cell == 2801, mean(D_ENV$marine_traffic[is.na(D_ENV$marine_traffic)==F]))
D_ENV$`Association matte morte P.oceanica` <- replace(D_ENV$`Association matte morte P.oceanica`, D_ENV$cell == 7989, mean(D_ENV$`Association matte morte P.oceanica`[is.na(D_ENV$`Association matte morte P.oceanica`)==F]))
D_ENV$`Algues infralittorales` <- replace(D_ENV$`Algues infralittorales`, D_ENV$cell == 7989, mean(D_ENV$`Algues infralittorales`[is.na(D_ENV$`Algues infralittorales`)==F]))
D_ENV$meadow_p <- replace(D_ENV$meadow_p, D_ENV$cell == 7989, mean(D_ENV$meadow_p[is.na(D_ENV$meadow_p)==F]))
D_ENV$meadow_c <- replace(D_ENV$meadow_c, D_ENV$cell == 7989, mean(D_ENV$meadow_c[is.na(D_ENV$meadow_c)==F]))
D_ENV$`Habitats artificiels` <- replace(D_ENV$`Habitats artificiels`, D_ENV$cell == 7989, mean(D_ENV$`Habitats artificiels`[is.na(D_ENV$`Habitats artificiels`)==F]))
D_ENV$coralligenous <- replace(D_ENV$coralligenous, D_ENV$cell == 7989, mean(D_ENV$coralligenous[is.na(D_ENV$coralligenous)==F]))
# D_ENV$meadows_p_good <- replace(D_ENV$meadows_p_good, D_ENV$cell == 7989, mean(D_ENV$meadows_p_good[is.na(D_ENV$meadows_p_good)==F]))
# D_ENV$meadows_p_bad <- replace(D_ENV$meadows_p_bad, D_ENV$cell == 7989, mean(D_ENV$meadows_p_bad[is.na(D_ENV$meadows_p_bad)==F]))

### Bathymetry (b1_site) ----
BATHY_site <- as.numeric(scale(D_ENV$bathy)/2)

### Number of different biocenosis (b2_site) ----
N_BIOCE_site <- as.numeric(scale(D_ENV$n_bioce)/2)

### Main biocenosis of the cell (b3_site) ----
# 1=Algues infralittorales, 2= Fonds meubles circalittoraux, 3 = Fonds meubles infralittoraux , 4 = P.oceanica , 5=Z.noltei
# MAX_BIOCE_site <- as.numeric(as.factor(D_ENV$max_bioce))

DEAD_MATTE_site = as.numeric(scale(D_ENV$`Association matte morte P.oceanica`)/2)
ALGAE_site = as.numeric(scale(D_ENV$`Algues infralittorales`)/2)
MEADOW_P_site = as.numeric(scale(D_ENV$meadow_p)/2)
# MEADOW_PG_site = as.numeric(scale(D_ENV$meadows_p_good)/2)
# MEADOW_PB_site = as.numeric(scale(D_ENV$meadows_p_bad)/2)
MEADOW_C_site = as.numeric(scale(D_ENV$meadow_c)/2)
CORALLIGENOUS_site =  as.numeric(scale(D_ENV$coralligenous)/2)
# SOFT_site =  as.numeric(scale(D_ENV$soft_bottom)/2)
ARTIF_site =  as.numeric(scale(D_ENV$`Habitats artificiels`)/2)

### Professional fishing (b4_site) ----
FISHING_site <- as.numeric(scale(D_ENV$professional_fishing)/2)

### Urbanization (b5_site) ----
URBA_site <- as.numeric(scale(D_ENV$urbanization)/2)

### Marine traffic (b6_site) ----
TRAFFIC_site <- as.numeric(scale(D_ENV$marine_traffic)/2)

### MPA Index (b7_site) ----
MPA_site <- as.numeric(scale(D_ENV$mpa_index)/2)

TEMP_site = as.numeric(scale(D_ENV$Temperature)/2)
# CHLO_site = as.numeric(scale(D_ENV$Temperature)/2)
DNA_EFFORT_site = as.numeric(scale(D_ENV$count)/2)
# Traits of species ----

# Matrix of species traits
D_trait <- sp_traits_2

### Maximum body size (b1_sp) ----
BODY_SIZE_species <- as.numeric(scale(D_trait$Maximum_length)/2)

### Trophic level (b2_sp) ----
# From Stergiou & Karpouzi (2002) : categorical variable easily passed to continuous variable
TROPHIC_LEVEL_species <- as.numeric(scale(D_trait$Trophic_level)/2)

### Behavior type (b3_sp) ----
# 1 = Both gregarious and solitary, 2 = Gregarious, 3 = Solitary 
BEHAVIOR_species <- as.numeric(as.factor(D_trait$Behavior))

### Vertical distribution (b4_sp) ----
# 1 = Pelagic, 2 = Benthic, 3 = Demersal
VERTICAL_DISTRIB_species <- as.numeric(as.factor(D_trait$Vertical_Distribution))

### Eggs category/no eggs (b5_sp) ----
# 1 = Carried, 2 = Attached to substrate, 3 = Buoyant
EGGS_DISTRIB_species <- as.numeric(as.factor(D_trait$eggs_position))

CLIM_VULN_species = as.numeric(scale(D_trait$ClimVuln_SSP585)/2)
# RARITY_species = as.numeric(scale(D_trait$percentile)/2)
DISPERSAL_species = as.numeric(scale(D_trait$MET_AGE_DPH_MEAN)/2)

# The number of classes of each categorical variable ----
# n_b3_site <- length(unique(MAX_BIOCE_site))

n_b3_sp <- length(unique(BEHAVIOR_species))
n_b4_sp <- length(unique(VERTICAL_DISTRIB_species))
n_b5_sp <- length(unique(EGGS_DISTRIB_species))

# Packing all data objects in a list ----

DATA <- list(
  prab = v_prab_sp,
  suit = v_suit_sp,
  
  delta = delta,
  
  species = species,
  site = site, 
  
  BODY_SIZE_species = BODY_SIZE_species,
  TROPHIC_LEVEL_species = TROPHIC_LEVEL_species,
  BEHAVIOR_species = BEHAVIOR_species,
  VERTICAL_DISTRIB_species = VERTICAL_DISTRIB_species,
  EGGS_DISTRIB_species = EGGS_DISTRIB_species,
  CLIM_VULN_species = CLIM_VULN_species,
  DISPERSAL_species = DISPERSAL_species,
  
  BATHY_site = BATHY_site,
  N_BIOCE_site = N_BIOCE_site,
  DEAD_MATTE_site = DEAD_MATTE_site,
  ALGAE_site = ALGAE_site,
  MEADOW_C_site = MEADOW_C_site,
  MEADOW_P_site = MEADOW_P_site,
  ARTIF_site = ARTIF_site,
  CORALLIGENOUS_site = CORALLIGENOUS_site,
  FISHING_site = FISHING_site,
  URBA_site = URBA_site,
  TRAFFIC_site = TRAFFIC_site,
  MPA_site = MPA_site,
  TEMP_site = TEMP_site,
  DNA_EFFORT_site = DNA_EFFORT_site,
  
  n_b3_sp = n_b3_sp,
  n_b4_sp = n_b4_sp,
  n_b5_sp = n_b5_sp,

  n_observation = n_observation,
  n_species = n_species,
  n_site = n_site
)

#      6. (R)  Configure Bayesian setting parameters ----

## List of initial values for Gibbs sampling ----

INITIAL.VALUE <- list(
  a_sp = 0,
  a_site = 0,
  
  b1_sp = 0,
  b2_sp = 0,
  b3_sp_temp = rnorm(n_b3_sp),
  b4_sp_temp = rnorm(n_b4_sp),
  b5_sp_temp = rnorm(n_b5_sp),
  b6_sp = 0, 
  b7_sp = 0, 
  
  b1_site = 0,
  b2_site = 0,
  b3_site = 0,
  b4_site = 0,
  b5_site = 0,
  b6_site = 0,
  b7_site = 0,  
  b8_site = 0,
  b9_site = 0,
  b10_site = 0,
  b11_site = 0,
  b12_site = 0,
  b13_site = 0,
  b14_site = 0)

## Variable names to output from the sampler ----

VARS <- c(
  "a_sp",
  "a_site",
  paste0("b",1:7,"_sp"),
  paste0("b",1:14,"_site")
)

## Number of sampling chains ----
N.CHAINS 	<- 3

## Iteration length for burn-in ----
N.BURN 		<- 2000

## Iteration length for sampling ----
N.ITER  	<- 10000

## Thinning interval length to obtain 1000 posterior samplings ----
THIN 		<- round(N.ITER/(1000/N.CHAINS))

## Path to the model ----
FILE <- path.to.species_site.unified.model

## Pack all parameters in a list ----

PARAMS <- list("doBlocker", "jags.model", "coda.samples",
               "mcmc", "mcmc.list",
               "FILE", "DATA", "INITS", "VARS",
               "N.ITER", "THIN","N.BURN")

#      7. (R)  Running MCMC samplings ----

doBlocker <- function(file, data, inits, variable.names,n.iter, n.adapt, thin, n.burn) {
  m <- jags.model(file, data, inits, n.chains = 1, n.adapt = n.adapt)
  update(m, n.burn)
  coda.samples(m, variable.names, n.iter, thin)
}

RNGnSEED <- function(inits2){
  inits<- list()
  inits[[1]] <- inits[[2]] <- inits[[3]] <- inits2
  inits[[1]]$.RNG.name <- "base::Mersenne-Twister"
  inits[[1]]$.RNG.seed <- 200
  inits[[2]]$.RNG.name <- "base::Mersenne-Twister"
  inits[[2]]$.RNG.seed <- 150
  inits[[3]]$.RNG.name <- "base::Mersenne-Twister"
  inits[[3]]$.RNG.seed <- 100
  return(inits)
}

INITS<-RNGnSEED(INITIAL.VALUE)

set.seed(1)

library(rjags)
library(coda)

cl <- parallel::makeCluster(3, type = "SOCK")
parallel::clusterExport(cl, PARAMS)

r <- parallel::parLapply(
  cl, 1:N.CHAINS,
  function(x){
    doBlocker(
      file=FILE,
      data=DATA,
      inits=INITS[[x]],
      variable.names=VARS,
      n.iter=N.ITER,
      n.adapt=1000,
      thin=THIN,
      n.burn=N.BURN
    )
  }
)

posterior.samples <- mcmc.list(lapply(1:N.CHAINS, function(x) r[[x]][[1]]))

#      8. (R)  Saving MCMC samplings ----

save(posterior.samples, species_name, file = "Outputs/02_analysis/06_dda_model_nothresh_norarity.Rdata")
