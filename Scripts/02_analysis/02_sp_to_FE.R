# -------------------------------------------------------------------------------------
# Script for Converting Species Data to Functional Entities (FE)
# -------------------------------------------------------------------------------------
# This script processes species-level data to define and compute functional entities 
# (FE) based on various traits. Functional entities are unique groupings of species that 
# share common trait values, providing a higher-level view of biodiversity and ecosystem 
# function.
  
#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The script begins by loading necessary datasets, including species 
#              occurrence data, species traits, and a matrix of species presence/absence. 
#
#      3. (R)  Data Cleaning: The traits data is cleaned and standardized. Missing or NA values 
#              are replaced, and continuous trait values (e.g., length) are binned into categories. 
#              This ensures that trait data is complete and consistent for further analysis.
#
#      4. (R)  Functional Entity Computation: A function `species_to_FE` is defined to compute 
#              functional entities from species data. This function checks for data validity, 
#              generates unique trait-based codes for each functional entity, and creates a matrix 
#              indicating species presence within each functional entity. It also extracts trait 
#              values for each functional entity.
#
#      5. (R)  Functional Entities Definition: The function is applied to the species presence/absence 
#              matrix to define functional entities. The resulting matrix is updated to reflect the 
#              presence of functional entities and is converted to a binary format indicating FE 
#              occurrence.
#
#      6. (R)  Saving Outputs: The resulting matrix of functional entities is saved as an R data file 
#              for further analysis and use.
  

#      1. (R) Libraries ---- 

library(dplyr)
library(readr)
library(worrms)
library(tidyr)

#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")
load("Outputs/01_read_cleaning/03_get_sp_traits.Rdata")
load("Outputs/02_analysis/01_prab_matrix.Rdata")

#      3. (R)  Data Cleaning ----

traits <- sp_traits %>%
  dplyr::select(c(Species,Common_length, Maximum_length, Vertical_Distribution, Migration, 
           Diet_type_Larvae, Behavior, Diet_type_Adult))

for (i in 1:nrow(traits)){
  if (is.na(traits$Common_length[i])==T){
    traits$Common_length[i]<-traits$Maximum_length[i]
  }
}

traits <- traits %>% dplyr::select(-Maximum_length)
traits$Common_length <- case_when(traits$Common_length <= 7 ~ "0-7cm",
                                  traits$Common_length <= 15 ~ "7.1-15cm",
                                  traits$Common_length <= 30 ~ "15.1-30cm",
                                  traits$Common_length <=50 ~ "30.1-50cm",
                                  traits$Common_length <= 80 ~ "50.1-80cm",
                                  traits$Common_length > 80 ~ ">80.1 cm")
  

traits <- traits %>% dplyr::select(-c(Species))
traits$Migration <- replace_na(traits$Migration, "no")
traits$Diet_type_Larvae <- replace_na(traits$Diet_type_Larvae, "no")
traits$Behavior <- replace_na(traits$Behavior, "Both")
colnames(traits)[6] <- "Adult_Diet_type"
colnames(traits)[4] <- "Larvae_Diet_type"
rownames(traits) <- species_list


#      4. (R)  Functional Entity Computation ----

species_to_FE <- function(x){
  if ( nrow(traits)<2 ) stop("Error: ‘traits’ should have at least 2 rows")
  if ( ncol(traits)<2 ) stop("Error: ‘traits’ should have at least 2 columns")
  for ( t in names(traits) ){
    if ( is.numeric(traits[,t]) ) stop( paste("Error: trait ‘",t,"’ is coded as ‘numeric’ ", sep="") )
    if( sum(is.na((traits[,t])))>0 ) stop(paste("Error: NA in trait ‘",t,"’ ", sep=""))
  }
  traits_codes<-substr(names(traits),1,1)
  if ( length(unique(traits_codes))!=ncol(traits) ) {
    traits_codes<-substr(names(traits),1,2)
    if ( length(unique(traits_codes))!=ncol(traits) ) stop("Error: 2 first letters of trait names should be unique
                                                            ")
  }
  names(traits_codes)<-names(traits)
  for ( t in names(traits) ){
    mod_t<-unique(traits[,t])
    if ( length(unique(substr(mod_t,1,2)))!=length(mod_t) ) stop( paste("Error: some levels of trait ‘",t,"’
                                                                         have the same 2 first letters", sep="") )
  }
  
  traits_codes <- substr(names(traits), 1, 1)
  names(traits_codes) <- names(traits)
  
  # Initialize FE with the first trait, one value per species
  FE <- paste0(toupper(traits_codes[[1]]), tolower(substr(traits[[1]], 1, 1)))
  
  # Loop over remaining traits and append their first letters
  for (t in names(traits)[-1]) {
    FE <- paste0(FE, "_", toupper(traits_codes[[t]]), tolower(substr(traits[[t]], 1, 1)))
  }
  
  names(FE) <- rownames(traits)
  
  FE <- paste(rep(toupper(traits_codes[[1]]), nrow(traits)), tolower(substr(traits[[1]], 1,1)), sep="")
  for (t in names(traits)[-1] ){
    FE<-paste( FE, paste( toupper(traits_codes[[t]]), tolower(substr(traits[,t], 1,1) ) ,sep="") , sep="_")
  }
  names(FE)<-row.names(traits)
  FE_codes<-unique(FE) #codes of FE
  FE_sp_01<-matrix(0, length(FE_codes), nrow(traits), dimnames=list( FE_codes, row.names(traits) ) ) # matrix of species occurence in FE
  for (f in FE_codes){
    FE_sp_01[f,names(which(FE==f))]<-1
  }
  FE_traits<-traits[apply(FE_sp_01, 1, function(x) {names(which(x==1))[1]} ), ] #trait values for FE
  row.names(FE_traits)<-row.names(FE_sp_01)
  res<-list( FE=FE, FE_codes=FE_codes, FE_sp_01=FE_sp_01, FE_traits=FE_traits) #results in a single list
  
  return(res)
} #end of function

# Chat GPT fix :

species_to_FE <- function(x){
  if ( nrow(traits)<2 ) stop("Error: ‘traits’ should have at least 2 rows")
  if ( ncol(traits)<2 ) stop("Error: ‘traits’ should have at least 2 columns")
  
  for ( t in names(traits) ){
    if ( is.numeric(traits[[t]]) ) stop(paste("Trait ‘", t, "’ is numeric", sep=""))
    if ( any(is.na(traits[[t]])) ) stop(paste("NA in trait ‘", t, "’", sep=""))
  }
  
  traits_codes <- substr(names(traits), 1, 2)
  names(traits_codes) <- names(traits)
  
  # Generate clean FE names
  FE <- apply(traits, 1, function(row) {
    paste(mapply(function(trait_name, trait_value) {
      paste0(toupper(traits_codes[[trait_name]]), substr(trait_value, 1, 2))
    }, names(row), row), collapse = "_")
  })
  
  names(FE) <- rownames(traits)
  
  FE_codes <- unique(FE)
  
  FE_sp_01 <- matrix(0, length(FE_codes), nrow(traits),
                     dimnames = list(FE_codes, rownames(traits)))
  
  for (f in FE_codes){
    FE_sp_01[f, names(which(FE == f))] <- 1
  }
  
  FE_traits <- traits[sapply(1:nrow(FE_sp_01), function(i) which(FE == rownames(FE_sp_01)[i])[1]), ]
  rownames(FE_traits) <- rownames(FE_sp_01)
  
  return(list(FE = FE, FE_codes = FE_codes, FE_sp_01 = FE_sp_01, FE_traits = FE_traits))
}

#      5. (R)  Functional Entities Definition ----

spe <- m_prab_sp
res <- species_to_FE(spe)

m_prab_func <- spe
colnames(m_prab_func) <- res$FE # associate
m_prab_func <- t(rowsum(t(m_prab_func), group = colnames(m_prab_func), na.rm = T))
m_prab_func <- m_prab_func[rowSums(m_prab_func)!=0,] # remove FE with no occurrence
m_prab_func [m_prab_func >0] <- 1 # convert into a binary format

#      6. (R)  Saving Outputs ----

save(m_prab_func, file = "Outputs/02_analysis/02_sp_to_FE_lolo.Rdata")