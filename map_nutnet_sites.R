# Global map of the 31 NutNet sites used in this research


library(tidyverse)
library(sf)
library(rnaturalearth)
library(viridis)
library(plotbiomes)
library(ggpubr)
library(patchwork)
library(ggnewscale)


# 1. data ----

selected_sites<-read.csv("my_data/selected_sites.csv")
metadat <- read.csv("./nutnet_data/comb-by-plot-2025-12-09.csv", sep = ";")

sites_31 <- selected_sites %>%
  left_join(
    metadat %>%
      dplyr::select(site_code, site_name, country, continent,habitat, latitude, longitude) %>%
      distinct(site_code, .keep_all = TRUE),
    by = "site_code"
  )
  


#read.csv("./my_data/nutnet_31sites_coords.csv",row.names = F)
# 2. base map ----

world <- ne_countries(scale = "medium", returnclass = "sf")

# 3. biomes (MAT/MAP) ----

climdat <- read.csv("./nutnet_data/comb-by-plot-clim-soil-2025-12-09.csv")

mat_map_dat <- selected_sites %>%
  left_join(climdat %>%
              dplyr::select(site_code,site_name,
                            country,continent,
                            habitat,MAT_v2,MAP_v2)%>%
              distinct(site_code, .keep_all = T),
            by = "site_code") %>%
  mutate(MAP_v2 = as.numeric(MAP_v2),
         MAT_v2 = as.numeric(MAT_v2))%>%
  mutate(MAP_v2 = MAP_v2/10)
  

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


# 4. whittaker plot
whitt_plot <- whittaker_base_plot()+
  

  new_scale_fill() + 
  

  geom_point(data = mat_map_dat, 
             aes(x = MAT_v2, y = MAP_v2, fill = factor(max_year)),
             shape = 21, size = 4,
             fill = "#108050",
             color = "black",alpha=0.7
             ) +

  scale_x_continuous(#name = "Temperatura Anual Media (°C)",
                     name = "Mean Annual Temperature (°C)",
                     limits = c(-15, 30), expand = c(0, 0)) +
  scale_y_continuous(#name = "Precipitación\nAnual Media (cm)",
                     name = "Mean Annual\nPrecipitation (cm)",
                     limits = c(0, 450), expand = c(0, 0)) +
  theme_pubr() + 
  theme(legend.position = "right",
        legend.title = element_blank())

whitt_plot

# 4. global map plot ----

map <- ggplot() +
  geom_sf(data = world, 
          color = "#908070", linewidth = 0.1,
          fill = "white")+

  geom_point(data = sites_31,
             aes(x = longitude, y = latitude
                 ),
             shape = 21, 
             size = 3, #stroke = 0.8,
             fill = "#108050",
             color = "black",alpha=0.7
             ) +
  theme_void() +
  theme(
    plot.margin = margin(t = 5, r = 5, b = 5, l = 5),
    legend.position = "bottom",
    legend.title = element_blank()
  )

print(map)

# 7. final plot
final_plot <- (map / wrap_elements(whitt_plot)) +
  plot_layout(heights = c(1.5, 1),
              guides = "collect",
              ) & 
  theme(
    #legend.position = "bottom",
    legend.box = "horizontal"
  ) & plot_annotation(tag_levels = "a")

final_plot

#ggsave("./analysis/results/nutnet_sites_map.png", figura_final,
 #      width = 13, height = 6.2, dpi = 300, bg = "white")


#ggsave("./analysis/results/nutnet_sites_map_whittaker.png", figura_final,
 #      width = 13, height = 6.2, dpi = 300, bg = "white")

ggsave("./results/fig2_map-and-whittaker.png",
       final_plot,
       width = 16.03,height = 14.02,units = "cm",
       dpi = 300, bg = "white")

## sites table


