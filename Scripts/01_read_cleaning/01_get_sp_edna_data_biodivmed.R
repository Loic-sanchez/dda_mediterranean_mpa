# -------------------------------------------------------------------------------------
# Script for Processing eDNA Species Data
# -------------------------------------------------------------------------------------
# This script processes environmental DNA (eDNA) data, cleaning and filtering it to 
# produce a refined matrix of species & family presence/absence and the corresponding metadata.

#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The script loads three types of data:
#              - Metadata describing the samples.
#              - Raw eDNA presence/absence data.
#              - Species trait data (e.g., functional traits).
#
#      3. (R)  Metadata Filtering: Filters are applied to keep only relevant samples from
#              shallow coastal areas, restricted to France, and associated with the "Teleo" marker.
#
#      4. (R)  eDNA data Processing: The eDNA data is cleaned by removing non-Mediterranean,
#              non-marine, and deep-water species. Scientific names are validated using the 
#              WoRMS (World Register of Marine Species) database.
#
#      5. (R)  Creation of Presence/Absence Matrices: A matrix is created where each row 
#              corresponds to a site and each column corresponds to a species. An additional matrix 
#              is also created, aggregating the data by family level.
#
#      6. (R)  Metadata Cleanup: The metadata is matched to the filtered eDNA data to ensure 
#              consistency between samples and observations.
#
#      7. (R)  Saving Outputs: The final cleaned presence/absence matrices and metadata are saved for 
#              further analysis. These matrices are crucial for ecological analyses, enabling 
#              studies on species distribution, environmental changes, and biodiversity assessment.


#      1. (R) Libraries ----               

library(worrms)
library(readr)
library(dplyr)
library(tidyr)

#      2. (R)  Data Loading ----

# Import metadata
metadata <- readr::read_csv("Data/Med_metadonnees_ADNe - 2018-2023_20.03.24.csv")

# Import eDNA data
raw_edna_data <- read_delim("Data/data_BIODIVMED_presence_miss.csv", 
                            delim = ";", escape_double = FALSE, trim_ws = TRUE)

# Import species traits data set
sp_traits <- readr::read_delim("Data/Functional_data.csv", 
                               delim = ";", escape_double = FALSE, trim_ws = TRUE)



#      3. (R)  Metadata Filtering ----

metadata_clean <- metadata %>%
  dplyr::filter(teleo == "Yes")%>%
  dplyr::filter(country == "France") %>%
  dplyr::filter(depth_sampling <= 50) %>%
  dplyr::filter(component == "coastal")

metadata_clean$pool <- gsub('\\.', '-',metadata_clean$pool)

#      4. (R)  eDNA data Processing ----

raw_edna_data_sp <- raw_edna_data %>% select_if(colnames(raw_edna_data) == 'code_spygen' | !grepl("_",colnames(raw_edna_data)))

# Remove non-Mediterranean species
non_med_sp <- c("Artediellus neyelovi","Aspidophoroides monopterygius","Babka gymnotrachelus",
                "Bathyraja brachyurops", "Bathyraja brachyurops", "Caranx ignobilis","Cataetyx rubrirostris",
                "Cololabis saira","Encrasicholina punctifer","Epinephelus maculatus","Euthynnus affinis",
                "Gymnocanthus tricuspis","Istiophorus platypterus","Larimichthys crocea", "Lutjanus bohar",
                "Nansenia boreacrassicauda","Ophisurus macrorhynchos", "Schedophilus velaini",
                "Lutjanus rivulatus","Mallotus villosus","Neogobius melanostomus","Notacanthus chemnitzii",
                "Oncorhynchus clarkii","Oncorhynchus keta","Pholis gunnellus","Reinhardtius hippoglossoides",
                "Salmo salar")

non_marine_sp <- c("Barbatula quignardi", "Rhodeus amarus", "Barbus barbus","Chondrostoma variabile", "Leporinus affinis", 
                   "Krobia guianensis", "Pachychilon pictum", "Phoxinus bigerri", "Phoxinus septimaniae",
                   "Kryptolebias hermaphroditus","Electrophorus electricus", "Pimelodella cristata",
                   "Perca fluviatilis","Phoxinus phoxinus","Rutilus rutilus","Scardinius erythrophthalmus",
                   "Squalius cephalus","Tinca tinca","Abramis brama", "Alburnus alburnus", "Gambusia holbrooki", "Gobio gobio",
                   "Lepomis gibbosus","Leucaspius delineatus","Neogobius fluviatilis","Silurus glanis")


# species that don't live above 50 m
deep_sp <- sp_traits %>% filter(Minimum_depth_m > 50) %>% select(Species)
deep_sp_2 <- c("Coelorinchus caelorhincus", "Dipturus oxyrinchus")

# species for which it remains a doubt about correct distribution
doubts_sp <- c("Facciolella oxyrhynchus","Gasterosteus aculeatus")

# amphihaline species
amphihaline_sp <- c("Anguilla marmorata")

# alien species
alien_sp <- c("Acanthurus coeruleus","Carangoides plagiotaenia","Gymnosarda unicolor","Hyperoplus lanceolatus")

# data filtering
raw_edna_data_sp <- raw_edna_data_sp %>% 
  select_if(!(colnames(raw_edna_data_sp) %in% non_med_sp)) %>%
  select_if(!(colnames(.) %in% non_marine_sp)) %>%
  select_if(!(colnames(.) %in% deep_sp)) %>% # remove species that don't live above 50 m
  select_if(!(colnames(.) %in% deep_sp_2)) %>% # remove species that don't live above 50 m
  select_if(!(colnames(.) %in% amphihaline_sp)) %>% # remove amphihaline species
  select_if(!(colnames(.) %in% alien_sp))%>% # remove alien species
  select_if(!(colnames(.) %in% doubts_sp)) # remove species for which it remains a doubt about correct distribution


# looking for WORMS information about the species and the status of the scientific name

for (i in 2:ncol(raw_edna_data_sp)) {
  result <- try({
    rec <- worrms::wm_records_name(colnames(raw_edna_data_sp)[i], marine_only = TRUE)
    colnames(raw_edna_data_sp)[i] <- rec[1, "valid_name"]
  }, silent = TRUE)

  if (inherits(result, "try-error")) {
    message("Skipping column ", i, " (", colnames(raw_edna_data_sp)[i], ") due to an error.")
    next
  }
}


# filter another time, with valid names
raw_edna_data_sp <- raw_edna_data_sp %>% 
  select_if(!(colnames(raw_edna_data_sp) %in% non_med_sp)) %>%
  select_if(!(colnames(.) %in% non_marine_sp)) %>%
  select_if(!(colnames(.) %in% deep_sp)) %>%
  select_if(!(colnames(.) %in% deep_sp_2)) %>%
  select_if(!(colnames(.) %in% amphihaline_sp)) %>%
  select_if(!(colnames(.) %in% alien_sp))%>%
  select_if(!(colnames(.) %in% doubts_sp))

#      5. (R)  Creation of Presence/Absence Matrices ----

## Species matrix ----

m_edna_prab_sp <- raw_edna_data_sp %>% as.matrix() 
rownames(m_edna_prab_sp) <- m_edna_prab_sp[,1]
m_edna_prab_sp <- m_edna_prab_sp[,-1]
m_edna_prab_sp <- m_edna_prab_sp[!duplicated(rownames(m_edna_prab_sp)),] #enlever filtres en double (pk en double, erreur ?)

# Order matrix by rownames & colnames
m_edna_prab_sp <- m_edna_prab_sp[order(rownames(m_edna_prab_sp)),order(colnames(m_edna_prab_sp))]

# Remove filters without metadata
m_edna_prab_sp <- m_edna_prab_sp[(rownames(m_edna_prab_sp) %in% metadata_clean$spygen_code)|
                                             (rownames(m_edna_prab_sp) %in% metadata_clean$pool),]



# Remove Species with no occurences in our selected filters
class(m_edna_prab_sp) <- "numeric"
m_edna_prab_sp <- m_edna_prab_sp[, which(colSums(m_edna_prab_sp) != 0)]

# Create a vector of studied species (i.e species detected by eDNA)
species_name <- rep(colnames(m_edna_prab_sp), each=nrow(m_edna_prab_sp))

# List of unique studied species
species_list <- unique(species_name)


## Family matrix ----

m_edna_prab_fam <- m_edna_prab_sp 

for (i in 1:ncol(m_edna_prab_fam)){
  colnames(m_edna_prab_fam)[i] <- (worrms::wm_records_name(colnames(m_edna_prab_fam)[i], marine_only = F)[1,])$family
}

# Aggregate rows that correspond to the same family
m_edna_prab_fam <- t(apply(m_edna_prab_fam,1, function(x) tapply(x,colnames(m_edna_prab_fam),max)))

# Order matrix by rownames & colnames
m_edna_prab_fam <- m_edna_prab_fam[order(rownames(m_edna_prab_fam)),order(colnames(m_edna_prab_fam))]

# Create a vector of studied families (i.e families detected by eDNA)
family_name <- rep(colnames(m_edna_prab_fam), each=nrow(m_edna_prab_fam))

# List of unique studied families
family_list <- unique(family_name)


#      6. (R)  Metadata Cleanup ----

metadata_clean <- metadata_clean %>%
  filter(spygen_code %in% rownames(m_edna_prab_sp) |
           pool %in% rownames(m_edna_prab_sp))%>%
  arrange(spygen_code)

metadata_clean$spygen_code[metadata_clean$pool !="No" & metadata_clean$pool %in% rownames(m_edna_prab_sp)] <- 
  metadata_clean$pool[metadata_clean$pool !="No" & metadata_clean$pool %in% rownames(m_edna_prab_sp)]
metadata_clean <- metadata_clean[!duplicated(metadata_clean$spygen_code),]


#      7. (R) Saving Outputs ----

save(species_name, species_list, m_edna_prab_sp,
     family_name, family_list, m_edna_prab_fam,
     metadata_clean, file = "Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")

