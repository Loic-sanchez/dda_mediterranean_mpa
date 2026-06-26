# -------------------------------------------------------------------------
# Script for Computing Species, Family, and Functional Suitability Matrices
# -------------------------------------------------------------------------
# This script calculates site-specific suitability matrices for species, families,
# and functional groups using the method developed by Carmona and Pärtel (2021).
# The matrices provide probabilities of occurrence based on site-specific data.


#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The script loads required prab (presence-absence) matrices for
#              species, families, and functional groups.
#
#      3. (R)  Suitability Calculation: The DarkDiv package is used to compute the suitability
#              matrices. Suitability is calculated using the "Hypergeometric" method, which
#              estimates the probability of a species, family, or functional group being present
#              at each site, removing absent species from the calculation to improve accuracy.
#
#      4. (R)  Data Storage: The calculated suitability matrices are converted into both vector
#              and data frame formats for ease of downstream analysis and visualization.
#
#      5. (R)  Saving Results: The matrices are saved as RData files for future use in analyses
#              or model inputs.
  

#      1. (R) Libraries ----               

library(DarkDiv)
library(dplyr)

#      2. (R) Data Loading ----               

load("Outputs/02_analysis/01_prab_matrix.Rdata") # load m_prab_sp and m_prab_fam
load("Outputs/02_analysis/02_sp_to_FE_lolo.Rdata") # load m_prab_func

#      3. (R)  Suitability Calculation ----

suit_sp = DarkDiv::DarkDiv(x = m_prab_sp, method = "Hypergeometric", removeAbsent = TRUE)$AllProbs
suit_fam <- DarkDiv::DarkDiv(x = m_prab_fam, method = "Hypergeometric", removeAbsent = TRUE)$AllProbs
suit_func <- DarkDiv::DarkDiv(x = m_prab_func, method = "Hypergeometric", removeAbsent = TRUE)$AllProbs


calibrate_suitability <- function(suit_mat, obs_mat) {

  final_mat <- matrix(0, nrow = nrow(suit_mat), ncol = ncol(suit_mat))
  colnames(final_mat) <- colnames(suit_mat)
  rownames(final_mat) <- rownames(suit_mat)

  for (s in seq_len(ncol(suit_mat))) {
    suit_col <- suit_mat[, s]
    obs_col <- obs_mat[, s]

    min_suit <- min(suit_col, na.rm = TRUE)
    max_suit <- max(suit_col, na.rm = TRUE)

    if (max_suit == min_suit) next

    transformed <- (suit_col - min_suit) / (max_suit - min_suit)

    final_mat[obs_col == 0, s] <- transformed[obs_col == 0]
  }

  final_mat
} 

suit_sp   <- calibrate_suitability(suit_sp, m_prab_sp)
suit_fam  <- calibrate_suitability(suit_fam, m_prab_sp)
suit_func <- calibrate_suitability(suit_func, m_prab_sp)

#      4. (R)  Data Storage ----

v_suit_sp <- as.vector(suit_sp)
v_suit_fam <- as.vector(suit_fam)
v_suit_func <- as.vector(suit_func)

df_suit_sp <- suit_sp %>% as.data.frame() %>% mutate(cell = as.double(rownames(.)))
df_suit_fam <- suit_fam %>% as.data.frame() %>% mutate(cell = as.double(rownames(.)))
df_suit_func <- suit_func %>% as.data.frame() %>% mutate(cell = as.double(rownames(.)))

#      5. (R) Saving Results ----               

save(suit_sp, v_suit_sp, df_suit_sp, 
     suit_fam, v_suit_fam, df_suit_fam, 
     suit_func, v_suit_func, df_suit_func, 
     file = "Outputs/02_analysis/03_suit_matrix.Rdata")
