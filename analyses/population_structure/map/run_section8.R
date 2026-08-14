suppressPackageStartupMessages({
    library(tidyverse)
    library(janitor)
    library(stringr)
})

setwd("/path/to/Human_GWAS/Figures/Figure_1/map")

# Minimal data load to rebuild sabah_points
meta       <- read_tsv("gwas_metadata_extended.tsv", show_col_types = FALSE) %>% clean_names()
k_clusters <- read_tsv("admix_clusters_k4.tsv",      show_col_types = FALSE) %>% clean_names()

k_clusters_clean <- k_clusters %>%
    mutate(
        cluster_sample_raw = sample,
        sample_extracted   = str_extract(cluster_sample_raw, "[^_]+(?=\\.CEL$)"),
        sample_stripped    = str_remove(sample_extracted, "(?<=[A-Z]{2,3}\\d{3})[A-Z]$"),
        cluster            = cluster
    )

meta_join_exact <- meta %>%
    rename(sample_meta = sample) %>%
    left_join(
        k_clusters_clean %>% select(sample_extracted, cluster) %>% distinct(),
        by = c("sample_meta" = "sample_extracted")
    )

fallback_unique <- k_clusters_clean %>%
    select(sample_stripped, cluster) %>%
    distinct() %>%
    group_by(sample_stripped) %>%
    filter(n_distinct(cluster) == 1) %>%
    ungroup()

map_data <- meta_join_exact %>%
    mutate(sample_stripped = str_remove(sample_meta, "(?<=[A-Z]{2,3}\\d{3})[A-Z]$")) %>%
    left_join(fallback_unique, by = "sample_stripped", suffix = c("", "_fallback")) %>%
    mutate(
        cluster = coalesce(cluster, cluster_fallback),
        long    = as.numeric(long),
        lat     = as.numeric(lat)
    ) %>%
    filter(!is.na(long), !is.na(lat)) %>%
    distinct(sample_meta, .keep_all = TRUE)

sabah_points <- map_data %>%
    filter(long >= 115, long <= 119.5, lat >= 4, lat <= 7.5) %>%
    mutate(cluster = factor(cluster)) %>%
    filter(!is.na(cluster))

# ---- Section 8 ----
source("figure1_maps.r", local = FALSE, echo = FALSE)
