# Mapa global de los 33 sitios NutNet utilizados en el analisis
# (mismo criterio de seleccion que en "2.processes.R" y "3.glmulti analysis.R":
#  series con year_trt > 9, excluyendo doane.us, gilb.za y cereep.fr)

library(tidyverse)
library(sf)
library(rnaturalearth)
library(viridis)
library(plotbiomes)
library(ggpubr)
library(patchwork)
library(ggnewscale)


# 1. datos ----

# Ajustar la ruta al archivo de metadatos por parcela de NutNet

selected_sites<-read.csv("my_data/selected_sites.csv")
metadat <- read.csv("./nutnet_data/comb-by-plot-2025-12-09.csv", sep = ";")

sites_31 <- selected_sites %>%
  left_join(
    metadat %>%
      dplyr::select(site_code, site_name, country, continent,habitat, latitude, longitude) %>%
      distinct(site_code, .keep_all = TRUE),
    by = "site_code"
  )
  
  
 
nrow(sites_33) # 33

write.csv(sites_31, "./my_data/nutnet_31sites_coords.csv", row.names = FALSE)

# 2. mapa base ----

world <- ne_countries(scale = "medium", returnclass = "sf")

# 3. biomas (MAT/MAP) ----

climdat <- read.csv("./nutnet_data/comb-by-plot-clim-soil-2025-12-09.csv")

mat_map_dat <- metadat %>%
  group_by(site_code) %>%
  summarise(max_year = max(year_trt)) %>%
  filter(max_year > 9,
         !site_code %in% c("doane.us", "gilb.za", "cereep.fr")) %>%
  left_join(
    climdat %>%
      dplyr::select(site_code, site_name, country, continent, habitat,
                    MAT_v2, MAP_v2) %>%
      distinct(site_code, .keep_all = TRUE),
    by = "site_code"
  ) %>%
  mutate(MAP_v2 = as.numeric(MAP_v2),
         MAT_v2 = as.numeric(MAT_v2))%>%
  mutate(MAP_v2 = MAP_v2/10)



whitt_plot <- whittaker_base_plot()+
  
  # 1. Reiniciamos la escala de fill para las capas siguientes
  new_scale_fill() + 
  
  # 2. Agregamos tus puntos con su propio mapeo de fill
  geom_point(data = mat_map_dat, 
             aes(x = MAT_v2, y = MAP_v2, fill = factor(max_year)),
             shape = 21, size = 4, colour = "black"#,
             #fill = "#108050"
             ) +
  
  # 3. Esta escala de viridis ahora se aplicará SOLO a los puntos
  scale_fill_viridis_d(option = "turbo",guide="none") +
  
  # El resto de tu configuración original
  scale_x_continuous(name = "Temperatura Anual Media (°C)", 
                     limits = c(-15, 30), expand = c(0, 0)) +
  scale_y_continuous(name = "Precipitación\nAnual Media (cm)", 
                     limits = c(0, 450), expand = c(0, 0)) +
  theme_pubr() + 
  theme(legend.position = "right",
        legend.title = element_blank())

whitt_plot

# 4. global_map_plot ----

map <- ggplot() +
  geom_sf(data = world, 
          color = "#808070", linewidth = 0.05,
          fill = "white")+
          #fill = "#DCE7D5", 
          #color = "#9DB08C", linewidth = 0.15) +
  geom_point(data = sites_31,
             aes(x = longitude, y = latitude,
                 fill=site_code
                 #fill = "green4",
                 #alpha=0.5
                 ),
             shape = 21, 
             size = 2, stroke = 0.8,
             #fill = "#B89942",
             #fill = "#108050",
             color = "black",alpha=0.9
             ) +
  #coord_sf(xlim = c(-170, 180), ylim = c(-58, 78), expand = F) +
  #labs(title = paste0("Sitios NutNet utilizados en el análisis (n = ", nrow(sites_33), ")")) +
  theme_void() +
  scale_fill_viridis_d(option = "turbo",direction = 1)+
  theme(
    #plot.title = element_text(face = "bold", size = 15, color = "#1B3A1C",
     #                         hjust = 0, margin = margin(b = 10)),
    #panel.background = element_rect(fill = "#F5F8F3", color = NA),
    #plot.background = element_rect(fill = "white", color = NA),
    #plot.margin = margin(10, 15, 10, 15),
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5),
    #legend.position = "bottom",
    legend.position = "bottom",
    legend.title = element_blank()
  )

print(map)

figura_final <- (map / wrap_elements(whitt_plot)) +
  plot_layout(heights = c(1.5, 1),
              guides = "collect",
              ) & 
  theme(
    #legend.position = "bottom",
    legend.box = "horizontal"
  ) & plot_annotation(tag_levels = "a")

figura_final

#ggsave("./analysis/results/nutnet_sites_map.png", figura_final,
 #      width = 13, height = 6.2, dpi = 300, bg = "white")


#ggsave("./analysis/results/nutnet_sites_map_whittaker.png", figura_final,
 #      width = 13, height = 6.2, dpi = 300, bg = "white")

## sites table


