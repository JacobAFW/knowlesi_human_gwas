library(tidyverse)
library(janitor)
library(gridExtra)
library(pheatmap)
library(graph4lg)
library(maps)
library(sf)
library(rnaturalearth)
library(forcats)

# world <- ne_countries(scale = "medium", returnclass = "sf", country = c("Malaysia", "Indonesia"))
malaysia <- ne_states(country = c("malaysia", "indonesia", "thailand", "vietnam"), returnclass = "sf") %>% #nolint
    mutate(name = ifelse(name == "Johor" | name == "Negeri Sembilan" |
    name == "Kelantan" | name == "Pahang" | name == "Melaka" |
    name == "Putrajaya" | name == "Terengganu" | name == "Pulau Pinang" |
    name == "Perak" | name == "Kedah" | name == "Perlis" |
    name == "Selangor" | name == "Kuala Lumpur",
    "Peninsular group", name)) %>%
    #mutate(name = ifelse(grepl("Kalimantan", name), "Kalimantan", name)) %>%
    mutate(name = ifelse(name != "Sabah" & name != "Sarawak" & name != "Peninsular group" & name != "Aceh" & name != "Kalimantan Timur" & name != "Sumatera Utara", "Other", name)) #nolint

sf_use_s2(FALSE) # Spherical geometry (s2) switched off

map_data <- read_tsv("admix_clusters_gis.tsv") %>%
    mutate(lat = as.numeric(lat), long = as.numeric(long))

map_data_summary <- map_data %>%
  group_by(Location, Cluster) %>%
  summarise(n = n(), Lat = mean(Lat), Long = mean(Long))

# Order for legend
malaysia$name <- recode(malaysia$name,
  "Sabah" = "Sabah: Malaysia",
  "Sarawak" = "Sarawak: Malaysia",
  "Peninsular group" = "Peninsular: Malaysia",
  "Sumatera Utara" = "Sumatera Utara: Indonesia",
  "Aceh" = "Aceh: Indonesia",
  "Kalimantan Timur" = "Kalimantan Timur: Indonesia",
  "Other" = "Other"
)

malaysia$name <- factor(malaysia$name, levels = c(
  "Sabah: Malaysia",
  "Sarawak: Malaysia",
  "Peninsular: Malaysia",
  "Sumatera Utara: Indonesia",
  "Aceh: Indonesia",
  "Kalimantan Timur: Indonesia",
  "Other"
))

map_plot <- ggplot() +
    geom_sf(data = malaysia, col = "transparent", mapping = aes(fill = name)) +
    scale_x_continuous(limits = c(94, 120)) +
    scale_y_continuous(limits = c(-10, 10)) +
    coord_sf(expand = FALSE) +
    xlab("Longitude") + ylab("Latitude") +
    theme_linedraw() +
    theme_dark() +
    geom_jitter(data = map_data, aes(x = long, y = lat, colour = Cluster), width = 0.2, height = 0.2, alpha = 0.7) + #nolint
    theme(plot.title = element_text(size=15, hjust = 0.5), plot.margin = unit(c(1,1,1,1), "cm")) + #nolint
    scale_fill_manual(values = c(
        "Sabah: Malaysia" = "#238A8DFF",
        "Sarawak: Malaysia" = "#FDE725FF",
        "Peninsular: Malaysia" = "#29AF7FFF",
        "Sumatera Utara: Indonesia" = "#9e2f7f",
        "Aceh: Indonesia" = "#f98e09",
        "Kalimantan Timur: Indonesia" = "#bc3754",
        "Other" = "#CDCDCD"),
    name = "Province") +
    scale_colour_manual(values = c("#440154FF", "#73D055FF", "#39568CFF"))

ggsave("Admix_map.png", map_plot, dpi = 300, height = 10, width = 10)
