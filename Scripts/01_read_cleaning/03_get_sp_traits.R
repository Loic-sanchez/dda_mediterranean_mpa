# -------------------------------------------------------------------------------------
# Script for processing Species Traits Data and check correlation
# -------------------------------------------------------------------------------------
# This script is designed to extract and analyze species traits using various data 
# sources and tools. The primary objective is to clean, enrich, and analyze species data, 
# ensuring that taxonomic information is validated and integrated with functional trait 
# datasets. The script includes steps for retrieving species information, running statistical 
# analyses, and visualizing trait correlations.


#-------------- INDEX
#
#      1. (R)  Libraries
#
#      2. (R)  Data Loading :
#
#      3. (R)  Data Cleaning and Processing: 
#
#      4. (R)  Correlation Analysis: 
#
#      5. (R)  Saving Outputs

  
#      1. (R)  Libraries ----

library(readr)
library(worrms)
library(dplyr)
library(tidyr)
library(rstatix)
library(stats)
library(corrplot)
library(RColorBrewer)

#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")
load("Outputs/02_analysis/01_prab_matrix.Rdata")

# Import functional data set

sp_traits <- readr::read_delim("Data/Functional_data.csv", 
                        delim = ";", escape_double = FALSE, trim_ws = TRUE)
df_eggs <- read_delim("Data/df_eggs.csv", delim = ";", 
                      escape_double = FALSE, trim_ws = TRUE)
dispers = read.delim(here::here("Data", "Dispersive_traits.txt"), 
                     header = TRUE,
                     sep = "@",
                     quote = "\"",
                     stringsAsFactors = FALSE)
inferred_species_traits = read_delim(here::here("Data", "species_traits_inferred.csv"), 
                                     delim = ",", 
                                     escape_double = F)

#      3. (R)  Data Cleaning and Processing ----

# looking for WORMS information about the species and the status of the scientific name
# replace by valid name in column 

for (i in 1:nrow(sp_traits)){
  sp_traits$Species[i] <- (wm_records_name(sp_traits$Species[i], marine_only = FALSE)[1,])$valid_name 
}

sp_traits <- left_join(tibble(Species = species_list),sp_traits, by = "Species")

# behavior
sp_traits$Behavior <- gsub("#","",sp_traits$Behavior, ignore.case = TRUE)
sp_traits$Behavior <- replace(sp_traits$Behavior, sp_traits$Species == "Mycteroperca rubra","Solitary")

# egg type
df_eggs <- df_eggs %>% select(Species,eggs_position)
sp_traits <- left_join(sp_traits, df_eggs, by = "Species")  
sp_traits$eggs_position <- gsub("#","",sp_traits$eggs_position, ignore.case = TRUE)

#      4. (R)  Correlation Analysis ----

occu_nb = data.frame(Species = colnames(m_prab_sp), occus = colSums(m_prab_sp))
occu_nb = occu_nb |> dplyr::mutate(percentile = percent_rank(occus))
occu_nb$Species <- gsub("_"," ", occu_nb$Species, ignore.case = TRUE)

sp_traits_2 <- sp_traits |> 
  dplyr::left_join(occu_nb, by = "Species") |> 
  dplyr::left_join(dispers |> dplyr::rename("Species" = "FISHBASE_NAME") |> dplyr::select(Species, MET_AGE_DPH_MEAN),
                   by = "Species") |> 
  dplyr::left_join(inferred_species_traits |> select(species, ClimVuln_SSP585, `log(geographic_range_Albouy19)`) |> 
                     dplyr::rename("Species" = "species",
                                   "range" = "log(geographic_range_Albouy19)")) |> 
  select(Maximum_length, Trophic_level, Behavior,Vertical_Distribution, Order, 
         eggs_position, percentile, MET_AGE_DPH_MEAN, range, ClimVuln_SSP585) |> 
  dplyr::mutate(across(where(is.character), factor))

zbr = missForest::missForest(xmis = as.data.frame(sp_traits_2))
sp_traits_2 = data.frame(Species = sp_traits$Species, zbr$ximp)

m <- lm(rnorm(nrow(sp_traits_2)) ~ Maximum_length + Trophic_level + ClimVuln_SSP585 + 
          percentile + MET_AGE_DPH_MEAN + Behavior + Vertical_Distribution + eggs_position + range,
        data = sp_traits_2)

car::vif(m)

sp_cont_traits <- zbr$ximp %>% select(Maximum_length, Trophic_level, percentile, MET_AGE_DPH_MEAN, range, ClimVuln_SSP585)
sp_cont_traits_scale <- scale(sp_cont_traits)
M <-cor(sp_cont_traits_scale)
corrplot(M, method = "number", type="upper", order="hclust",
         col=brewer.pal(n=8, name="RdYlBu"))

#check if categorical variables are independent with pairwise Chi-squared test
sp_cat_traits <- sp_traits %>% select(Behavior,Vertical_Distribution, eggs_position)

M <- matrix(ncol = ncol(sp_cat_traits), nrow = ncol(sp_cat_traits),
            dimnames = list(colnames(sp_cat_traits),colnames(sp_cat_traits)))

for (i in 1:ncol(sp_cat_traits)){
  for (j in 1:ncol(sp_cat_traits)){
    M[i,j] <- paste0(round(chisq.test(sp_cat_traits[[i]], sp_cat_traits[[j]])$statistic, 2)," (",
                     round(chisq.test(sp_cat_traits[[i]], sp_cat_traits[[j]])$p.value, digits = 4), ")")
  }
}

M_pval <- matrix(ncol = ncol(sp_cat_traits), nrow = ncol(sp_cat_traits), 
            dimnames = list(colnames(sp_cat_traits),colnames(sp_cat_traits)))
for (i in 1:ncol(sp_cat_traits)){
  for (j in 1:ncol(sp_cat_traits)){
    M_pval[i,j] <- round(chisq.test(sp_cat_traits[[i]], sp_cat_traits[[j]])$p.value,5)
    if (M_pval[i,j] < 0.001){
      M_pval[i,j] <- "***"
    }
  }
}

M <-cor(sp_sel_traits)
corrplot(M, type="upper", order="hclust",
         col=brewer.pal(n=8, name="RdYlBu"))

M2 <- round(M,digits = 2)

#      5. (R)  Saving Outputs ----

# save(sp_traits, file = "Rdata/03_get_sp_traits.Rdata")
save(sp_traits_2, file = here::here("Outputs", "01_read_cleaning", "03_get_sp_traits.Rdata"))
