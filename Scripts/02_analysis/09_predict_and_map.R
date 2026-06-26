load(here::here("Outputs", "02_analysis", "06_dda_dna_all_sp_nothresh_norarity.Rdata"))
load(here::here("Outputs", "01_read_cleaning", "04_get_env_covariates.Rdata"))
load(here::here("Outputs", "02_analysis", "03_suit_matrix.Rdata"))

library(coda)
post_mat <- as.matrix(posterior.samples)

#######################

logit  <- function(p) log(p / (1 - p))
ilogit <- function(x) 1 / (1 + exp(-x))

# --- 1. Scaling identique à celui passé à JAGS ---
scale2 <- function(x) as.numeric(scale(x) / 2)  # variance = 0.5

# Espèces
BODY_SIZE    <- scale2(D_trait$Maximum_length)
TROPHIC      <- scale2(D_trait$Trophic_level)
CLIM_VULN    <- scale2(D_trait$ClimVuln_SSP585)
DISPERSAL    <- scale2(D_trait$MET_AGE_DPH_MEAN)
BEHAVIOR      <- as.integer(as.factor(D_trait$Behavior))
VERT_DISTRIB  <- as.integer(as.factor(D_trait$Vertical_Distribution))
EGGS_DISTRIB  <- as.integer(as.factor(D_trait$eggs_position))

# Sites
BATHY        <- scale2(D_ENV$bathy)
ALGAE        <- scale2(D_ENV$`Algues infralittorales`)
DEAD_MATTE   <- scale2(D_ENV$`Association matte morte P.oceanica`)
MEADOW_P     <- scale2(D_ENV$meadow_p)
CORALL       <- scale2(D_ENV$coralligenous)
FISHING      <- scale2(D_ENV$professional_fishing)
URBA         <- scale2(D_ENV$urbanization)
TRAFFIC      <- scale2(D_ENV$marine_traffic)
MPA          <- scale2(D_ENV$mpa_index)
N_BIOCE      <- scale2(D_ENV$n_bioce)
ARTIF        <- scale2(D_ENV$`Habitats artificiels`)  
MEADOW_C     <- scale2(D_ENV$meadow_c)
TEMP         <- scale2(D_ENV$Temperature)

count_mean <- mean(D_ENV$count)
count_sd   <- sd(D_ENV$count)

DNA_EFFORT_fixed <- (2 - count_mean) / count_sd / 2 

# --- 2. Reconstruire dda_sp et dda_site ---

post_mat <- as.matrix(posterior.samples)

n_iter    <- nrow(post_mat)
n_species <- nrow(D_trait)
n_site    <- nrow(D_ENV)

dda_sp_mat   <- matrix(NA, nrow = n_iter, ncol = n_species)
dda_site_mat <- matrix(NA, nrow = n_iter, ncol = n_site)

for (iter in 1:n_iter) {
  p <- post_mat[iter, ]
  
  # b3_sp, b4_sp, b5_sp : effets par niveau de facteur (sum-to-zero dans JAGS)
  b3 <- c(p[grep("^b3_sp\\[", names(p))])
  b4 <- c(p[grep("^b4_sp\\[", names(p))])
  b5 <- c(p[grep("^b5_sp\\[", names(p))])
  
  linear_sp <- p["a_sp"] +
    p["b1_sp"] * BODY_SIZE +
    p["b2_sp"] * TROPHIC +
    b3[BEHAVIOR] +
    b4[VERT_DISTRIB] +
    b5[EGGS_DISTRIB] +
    p["b6_sp"] * CLIM_VULN +
    p["b7_sp"] * DISPERSAL 
  
  dda_sp_mat[iter, ] <- ilogit(linear_sp)
  
  linear_site <- p["a_site"] +
    p["b1_site"] * BATHY +
    p["b2_site"] * ALGAE +
    p["b3_site"] * DEAD_MATTE +
    p["b4_site"] * MEADOW_P +
    p["b5_site"] * CORALL +
    p["b6_site"] * FISHING +
    p["b7_site"] * URBA +
    p["b8_site"] * TRAFFIC +
    p["b9_site"] * MPA +
    p["b10_site"] * N_BIOCE +
    p["b11_site"] * ARTIF +
    p["b12_site"] * MEADOW_C +
    p["b13_site"] * TEMP +
    p["b14_site"] * DNA_EFFORT_fixed
  
  dda_site_mat[iter, ] <- ilogit(linear_site)
}

# --- 3. Prédire la dark diversity ---
dark_div_mat <- matrix(NA, nrow = n_iter, ncol = n_site)

for (iter in 1:n_iter) {
  DDA_mat <- ilogit(
    outer(logit(dda_site_mat[iter, ]), logit(dda_sp_mat[iter, ]), "+") / 2
  )
  dark_div_mat[iter, ] <- rowSums(suit_sp * (1 - DDA_mat))
}

# --- 4. Résumé ---
dark_div_summary <- data.frame(
  site  = 1:n_site,
  mean  = colMeans(dark_div_mat),
  sd    = apply(dark_div_mat, 2, sd),
  q2.5  = apply(dark_div_mat, 2, quantile, 0.025, na.rm = T),
  q97.5 = apply(dark_div_mat, 2, quantile, 0.975, na.rm = T))

# Sp par sp

count_mean <- mean(D_ENV$count)
count_sd   <- sd(D_ENV$count)
DNA_EFFORT_fixed <- (2 - count_mean) / count_sd / 2

# Résumés directs sans stocker l'array
dark_sp_mean <- matrix(0, nrow = n_site, ncol = n_species)
dark_sp_q025 <- matrix(0, nrow = n_site, ncol = n_species)
dark_sp_q975 <- matrix(0, nrow = n_site, ncol = n_species)

dark_sp_sum  <- matrix(0, nrow = n_site, ncol = n_species)
dark_sp_sum2 <- matrix(0, nrow = n_site, ncol = n_species)

for (iter in 1:n_iter) {
  p <- post_mat[iter, ]
  
  b3 <- p[grep("^b3_sp\\[", names(p))]
  b4 <- p[grep("^b4_sp\\[", names(p))]
  b5 <- p[grep("^b5_sp\\[", names(p))]
  
  linear_sp <- p["a_sp"] +
    p["b1_sp"] * BODY_SIZE +
    p["b2_sp"] * TROPHIC +
    b3[BEHAVIOR] +
    b4[VERT_DISTRIB] +
    b5[EGGS_DISTRIB] +
    p["b6_sp"] * CLIM_VULN +
    p["b7_sp"] * DISPERSAL 

  linear_site <- p["a_site"] +
    p["b1_site"] * BATHY +
    p["b2_site"] * ALGAE +
    p["b3_site"] * DEAD_MATTE +
    p["b4_site"] * MEADOW_P +
    p["b5_site"] * CORALL +
    p["b6_site"] * FISHING +
    p["b7_site"] * URBA +
    p["b8_site"] * TRAFFIC +
    p["b9_site"] * MPA +
    p["b10_site"] * N_BIOCE +
    p["b11_site"] * ARTIF +
    p["b12_site"] * MEADOW_C +
    p["b13_site"] * TEMP +
    p["b14_site"] * DNA_EFFORT_fixed
  
  linear_sp   <- as.numeric(linear_sp)
  linear_site <- as.numeric(linear_site)
  
  DDA_mat <- plogis(
    outer(linear_site, linear_sp, "+") / 2
  )  # n_site × n_species
  
  contrib <- suit_sp * (1 - DDA_mat)
  dark_sp_sum  <- dark_sp_sum  + contrib 
  dark_sp_sum2 <- dark_sp_sum2 + contrib^2
}

dark_sp_mean <- dark_sp_sum / n_iter
dark_sp_sd   <- sqrt(dark_sp_sum2 / n_iter - dark_sp_mean^2)

cor(rowSums(m_prab_sp, na.rm = T), dark_div_summary$mean)


save(dark_div_summary, dark_sp_mean, dark_sp_sd, 
     file = "Outputs/02_analysis/dark_div_predicted.Rdata")

### Model richness ###

D_ENV$richness = rowSums(m_prab_sp)

D_ENV_scaled <- D_ENV %>%
  dplyr::select(-c(cell, x, y, coastal_constructions, richness, soft_bottom)) %>%
  mutate(across(where(is.numeric), ~ as.numeric(scale(.))))

D_ENV_scaled$richness = D_ENV$richness
mod = glm(richness ~ ., 
          data = D_ENV_scaled,
          family = "poisson")

mod_nb <- MASS::glm.nb(richness ~ ., 
          data = D_ENV_scaled)

1-(2072 / 3872)

cor(predict(mod_nb), D_ENV$richness)^2
performance::check_overdispersion(mod_nb)
plot(DHARMa::simulateResiduals(mod_nb))
summary(mod_nb)
hist(residuals(mod_nb))
res = residuals(mod)
plot(mod)

D_ENV_scaled_std = D_ENV_scaled
D_ENV_scaled_std$count = median(D_ENV_scaled$count)
richness_pred = predict(mod_nb, newdata = D_ENV_scaled_std, type = "response")

plot(richness_pred, dark_div_summary$mean)
cor(richness_pred, dark_div_summary$mean)

completeness2 = log(richness_pred/dark_div_summary$mean)
plot(completeness, richness_pred)

completeness = richness_pred/(dark_div_summary$mean+richness_pred)*100

dd_env = data.frame(D_ENV, 
                    rich = richness_pred,
                    dark = dark_div_summary$mean, 
                    comp = completeness)

plot(dd_env$mpa_index, completeness)
boxplot(completeness ~ (dd_env$mpa_index))

ratio_mpa = median(dd_env$rich[dd_env$mpa_index > 4]) / (median(dd_env$dark[dd_env$mpa_index > 4]) + median(dd_env$rich[dd_env$mpa_index > 4]))
ratio_lowp = median(dd_env$rich[dd_env$mpa_index <= 4]) / (median(dd_env$dark[dd_env$mpa_index <= 4]) + median(dd_env$rich[dd_env$mpa_index <= 4]))

median(dd_env$comp[dd_env$mpa_index<= 1]) 
length(dd_env$comp[dd_env$comp < 50])/length(dd_env$comp)

dd_nt = dd_env |> dplyr::filter(mpa_index > 4)
length(dd_nt$comp[dd_nt$comp < 50])/length(dd_nt$comp)

dd_un = dd_env |> dplyr::filter(mpa_index < 1)
length(dd_un$comp[dd_un$comp < 50])/length(dd_un$comp)

# Median etc

summary(dd_env$comp)

# median = 50.25
# min = 36.69 ; max = 69.99
# sd = 6.57

# Nombre de sites avec obs < dark

# en MPA > 4 = 17.64%
# tous sites confondus = 48,64%
# tous sites =< 4 = 51.21%
# tous sites 1 ou moins = 60%

###### MAP EM ######

library(tidyterra)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(gstat)
library(stars)

# Fond de carte

coast <- rnaturalearthhires::countries10 %>% st_make_valid() 
coast_med = coast %>% filter(NAME == "France")
coast_med <- st_crop(coast_med, xmin = 2.5, xmax = 10, ymin = 41, ymax = 44.5)

coast_proj <- st_transform(coast_med, 3035)  # Lambert Equal Area Europe
buffer_marine <- st_buffer(coast_proj, dist = 10000) |>
  st_difference(coast_proj) |> 
  st_transform(4326)

dd_df = as.data.frame(DD_sp)
dd_df$pred = dark_div_summary$mean
dd_df$completeness = completeness
dd_df$rich_pred = richness_pred

r_pred_rich <- terra::rast(dd_df %>% dplyr::select(x, y, rich_pred), crs = "EPSG:4326", type = "xyz")

pts_sf <- as.points(r_pred_rich) |>
  st_as_sf()

france <- coast |> filter(NAME == "France")
 
##### Richness #####

  pts_sf <- as.points(r_pred_rich) |>
    st_as_sf() |>
    st_set_crs(4326)
  
  vgm_emp <- variogram(rich_pred ~ 1, data = pts_sf)
  vgm_fit <- fit.variogram(vgm_emp, vgm("Sph"))
  
  france_proj <- st_transform(france, 3035)
  buffer_marine <- st_buffer(france_proj, dist = 10000) |>
    st_transform(4326)

  bbox_pts <- st_bbox(coast_med)
  bbox_pts[3] = 10
  bbox_pts[2] = 41.25
  
  grid_krig <- st_as_stars(bbox_pts, dx = 0.005, dy = 0.005)
  
  krig_result_rich <- krige(rich_pred ~ 1, pts_sf, grid_krig, model = vgm_fit)
  
  krig_masked_rich <- st_crop(krig_result_rich, buffer_marine)
  
map_pred = ggplot() +
    geom_stars(data = krig_masked_rich, aes(fill = var1.pred)) +
    geom_sf(data = coast, fill = "#7c888c", color = "#2A2A2A", linewidth = 0.2, alpha = 1) +
    scale_fill_viridis_c(
      name = "Predicted richness",
      option = "viridis",
      na.value = NA,
      begin = 0.1, end = 1
      ) +
    coord_sf(xlim = c(2.8, 9.8), ylim = c(41.2, 44), expand = FALSE) +
  scale_x_continuous(breaks = c(4, 6, 8)) +
  scale_y_continuous(breaks = c(42, 43)) +
    theme(
      legend.position = "none",
      panel.background = element_rect(fill = "#101b1e", 
                                      color = NA,
                                      size = 1), 
      plot.background = element_rect(fill = "white", 
                                     color = NA),  
      panel.border = element_rect(colour = "black",
                                  fill = NA,
                                  linewidth = 1),
      # legend.position = "none",
      panel.grid = element_blank(),  
      axis.text = element_text(color = "black"),  
      axis.ticks = element_line(color = "black", linewidth = 0.1),
      plot.margin = margin(l = 10, t = 10, b = 10, r = 10)) +
  labs(x = "", y = "")
  
ggsave(map_pred, filename = here::here("Outputs","03_plots", "map_rich_pred.png"), width = 6, height = 3, dpi = 300)

#### Dark ####

r_pred_dark <- terra::rast(dd_df %>% dplyr::select(x, y, pred), crs = "EPSG:4326", type = "xyz")
# terra::plot(r_pred_dark)

pts_sf <- as.points(r_pred_dark) |>
  st_as_sf() |>
  st_set_crs(4326)

vgm_emp <- variogram(pred ~ 1, data = pts_sf)
vgm_fit <- fit.variogram(vgm_emp, vgm("Sph"))

france_proj <- st_transform(france, 3035)
buffer_marine <- st_buffer(france_proj, dist = 10000) |>
  st_transform(4326)

bbox_pts <- st_bbox(coast_med)
bbox_pts[3] = 10
bbox_pts[2] = 41.25

grid_krig <- st_as_stars(bbox_pts, dx = 0.005, dy = 0.005)

# Krigeage

krig_result_dark <- krige(pred ~ 1, pts_sf, grid_krig, model = vgm_fit)

krig_masked_dark <- st_crop(krig_result_dark, buffer_marine)

map_pred_dark = ggplot() +
  geom_stars(data = krig_masked_dark, aes(fill = var1.pred)) +
  geom_sf(data = coast, fill = "#7c888c", color = "#2A2A2A", linewidth = 0.2, alpha = 1) +
  scale_fill_viridis_c(
    name = "Dark Diversity",
    option = "magma",
    na.value = NA,
    begin = 0.1, end = 1
  ) +
  coord_sf(xlim = c(2.8, 9.8), ylim = c(41.2, 44), expand = FALSE) + 
  scale_x_continuous(breaks = c(4, 6, 8)) +
  scale_y_continuous(breaks = c(42, 43)) +
  theme(
    legend.position = "none",  
    panel.background = element_rect(fill = "#101b1e", 
                                    color = NA,
                                    size = 1), 
    plot.background = element_rect(fill = "white", 
                                   color = NA),  
    panel.border = element_rect(colour = "black",
                                fill = NA,
                                linewidth =  1),
    panel.grid = element_blank(),  
    axis.text = element_text(color = "black"),  
    axis.ticks = element_line(color = "black", linewidth = 0.1),
    plot.margin = margin(l = 10, t = 10, b = 10, r = 10)) +
  labs(x = "", y = "")

ggsave(map_pred_dark, filename = here::here("Outputs","03_plots", "map_dark.png"), width = 6, height = 3, dpi = 300)

#### Completeness #### 

r_comp <- terra::rast(dd_df %>% dplyr::select(x, y, completeness), crs = "EPSG:4326", type = "xyz")
# terra::plot(r_pred_dark)

pts_sf <- as.points(r_comp) |>
  st_as_sf() |>
  st_set_crs(4326)

vgm_emp <- variogram(completeness ~ 1, data = pts_sf)
vgm_fit <- fit.variogram(vgm_emp, vgm("Sph"))

france_proj <- st_transform(france, 3035)
buffer_marine <- st_buffer(france_proj, dist = 10000) |>
  st_transform(4326)

bbox_pts <- st_bbox(coast_med)
bbox_pts[3] = 10
bbox_pts[2] = 41.25

grid_krig <- st_as_stars(bbox_pts, dx = 0.005, dy = 0.005)

# Krigeage
krig_result <- krige(completeness ~ 1, pts_sf, grid_krig, model = vgm_fit)

krig_masked <- st_crop(krig_result, buffer_marine)

map_comp = ggplot() +
  geom_stars(data = krig_masked, aes(fill = var1.pred)) +
  geom_sf(data = coast, fill = "#7c888c", color = "#2A2A2A", linewidth = 0.2, alpha = 1) +
  scale_fill_viridis_c(
    name = "Completeness",
    option = "mako",
    na.value = NA,
    begin = 0.1
  ) +
  coord_sf(xlim = c(2.8, 9.8), ylim = c(41.2, 44), expand = FALSE) +
  scale_x_continuous(breaks = c(4, 6, 8)) +
  scale_y_continuous(breaks = c(42, 43)) +
  theme(
    legend.position = "none",  
    panel.background = element_rect(fill = "#101b1e", 
                                    color = NA,
                                    size = 1), 
    plot.background = element_rect(fill = "white", 
                                   color = NA),  
    panel.border = element_rect(colour = "black",
                                fill = NA,
                                linewidth = 1),
    panel.grid = element_blank(),  
    axis.text = element_text(color = "black"),  
    axis.ticks = element_line(color = "black", linewidth = 0.1),
    plot.margin = margin(l = 10, t = 10, b = 10, r = 10)) +
  labs(x = "", y = "")

ggsave(map_comp, filename = here::here("Outputs","03_plots", "map_comp.png"), width = 6, height = 3, dpi = 300)

library(patchwork)

plot_all_maps = map_pred / map_pred_dark / map_comp
ggsave(plot_all_maps, filename = here::here("Outputs","03_plots", "Fig_3.png"), width = 6, height = 8, dpi = 300)

