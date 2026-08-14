library(tidyverse)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(janitor)
library(stringr)

# ------------------------------------------------------------------
# 1. Read input files
# ------------------------------------------------------------------

meta <- read_tsv("gwas_metadata_extended.tsv", show_col_types = FALSE) %>%
    clean_names()

k_clusters <- read_tsv("admix_clusters_k4.tsv", show_col_types = FALSE) %>%
    clean_names()

# Inspect column names if needed
names(meta)
names(k_clusters)

# ------------------------------------------------------------------
# 2. Clean IDs in the K-cluster file before joining
# ------------------------------------------------------------------
# The cluster file has IDs like:
# 5515344484465072025599_Pk_mal-96_C09_WES12141A801_PCM271.CEL
#
# The actual sample ID appears to be the final token before ".CEL",
# e.g. PCM271, QDM1840, CCK010B, etc.
#
# Some IDs in the cluster file also have a trailing letter suffix
# (e.g. CCK010B), whereas metadata may only have CCK010.
# So we:
#   - extract the terminal ID
#   - create a second version with a trailing letter stripped
#   - join first on exact extracted ID
#   - fall back to stripped ID where useful

k_clusters_clean <- k_clusters %>%
    mutate(
        cluster_sample_raw = sample,
        sample_extracted = str_extract(cluster_sample_raw, "[^_]+(?=\\.CEL$)"),
        sample_stripped   = str_remove(sample_extracted, "(?<=[A-Z]{2,3}\\d{3})[A-Z]$"), #nolint
        # keep the original cluster name
        cluster = cluster
    )

# Quick check of how the extraction worked
k_clusters_clean %>%
    select(cluster_sample_raw, sample_extracted, sample_stripped, cluster) %>%
    slice_head(n = 10)

# ------------------------------------------------------------------
# 3. Join metadata to clusters
# ------------------------------------------------------------------
# Strategy:
#   A) join on exact extracted sample ID
#   B) for still-unmatched rows, try the stripped version

meta_join_exact <- meta %>%
    rename(sample_meta = sample) %>%
    left_join(
        k_clusters_clean %>%
            select(sample_extracted, cluster) %>%
            distinct(),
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
    left_join(
        fallback_unique,
        by = "sample_stripped",
        suffix = c("", "_fallback")
    ) %>%
    mutate(
        cluster = coalesce(cluster, cluster_fallback),
        long = as.numeric(long),
        lat  = as.numeric(lat)
    ) %>%
    filter(!is.na(long), !is.na(lat)) %>%
    distinct(sample_meta, .keep_all = TRUE)

# Check join success
map_data %>%
    summarise(
        n_samples = n(),
        n_with_cluster = sum(!is.na(cluster)),
        n_missing_cluster = sum(is.na(cluster))
    )

# Optional: inspect samples still missing cluster assignment
map_data %>%
    filter(is.na(cluster)) %>%
    select(sample_meta, district, long, lat) %>%
    arrange(sample_meta)

# ------------------------------------------------------------------
# 4. Recreate / adapt your previous map background
# ------------------------------------------------------------------

sf_use_s2(FALSE)

sea_countries <- ne_countries(
  country = c(
    "malaysia", "indonesia", "thailand", "vietnam", "philippines",
    "brunei", "singapore", "cambodia", "laos", "myanmar"
  ),
  scale = "medium",
  returnclass = "sf"
)

malaysia_states <- ne_states(
  country = "malaysia",
  returnclass = "sf"
)

sabah <- malaysia_states %>%
  filter(name == "Sabah")


# ------------------------------------------------------------------
# 5. SEA map (broad view)
# ------------------------------------------------------------------


# Check column names if needed
# names(sea_countries)

sea_map <- ggplot() +
    geom_sf(
        data = sea_countries,
        aes(fill = admin),   # <-- THIS is the correct country column
        colour = "white",
        linewidth = 0.2
    ) +
    geom_sf(
        data = sabah,
        fill = NA,
        colour = "black",
        linewidth = .5
    ) +
    coord_sf(
        xlim = c(92, 125.2),
        ylim = c(-12, 22),
        expand = FALSE
    ) +
    scale_fill_viridis_d(name = "Country", option = "viridis") + #nolint
    labs(
        x = "Longitude",
        y = "Latitude"
    ) +
    theme_bw(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 2.5), #nolint
        axis.text = element_text(colour = "black", size = 16),
        axis.title = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        legend.position = "bottom",
        axis.ticks = element_line(linewidth = 1.5),
        axis.ticks.length = unit(0.25, "cm")
    )


ggsave("sea_map.png", sea_map, width = 12, height = 12, dpi = 300)

# ------------------------------------------------------------------
# 6. Zoomed Sabah map with all sample GIS points
# ------------------------------------------------------------------


# Sabah polygon
sabah <- sea_states %>%
    filter(name == "Sabah")

# Keep only points that fall roughly within Sabah bounds
sabah_points <- map_data %>%
    filter(
        long >= 115,
        long <= 119.5,
        lat  >= 4,
        lat  <= 7.5
    ) %>%
    mutate(cluster = factor(cluster)) %>%
    filter(!is.na(cluster))

sabah_map <- ggplot() +
    geom_sf(
        data = sabah,
        fill = "grey95",
        colour = "black",
        linewidth = 0.8
    ) +
    geom_point(
        data = sabah_points,
        aes(x = long, y = lat, colour = cluster),
        size = 2.2,
        alpha = 0.75,
        position = position_jitter(width = 0.03, height = 0.03)
    ) +
    coord_sf(
        xlim = c(113.8, 120.5),
        ylim = c(3.95, 7.55),
        expand = FALSE,
        label_axes = list(
            bottom = "E",  # longitude labels on bottom
            right  = "N"   # latitude labels on right
        )
    ) +
    scale_colour_viridis_d(
        name = "Population",
        option = "inferno",
        begin = 0.2,
        end = 0.9
    ) +
    labs(
        x = "Longitude",
        y = "Latitude"
    ) +
    scale_y_continuous(position = "right") +
    theme_bw(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 2.5), #nolint
        axis.text = element_text(colour = "black", size = 16),
        axis.title = element_text(size = 18),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        legend.position = "bottom",
        axis.ticks = element_line(linewidth = 1.5),
        axis.ticks.length = unit(0.25, "cm")
    )

ggsave("sabah_map.png", sabah_map, width = 10, height = 8, dpi = 300)





sabah_map <- ggplot() +
    geom_sf(
        data = sea_countries,
        aes(fill = admin),
        colour = "white",
        linewidth = 0.2
    ) +
    #geom_sf(
    #    data = sabah,
    #    fill = NA,
    #    colour = "black",
    #    linewidth = 0.8
    #) +
    geom_point(
        data = sabah_points #%>%
            #filter(coord_source != "District") #nolint
        ,
        aes(x = long, y = lat, colour = cluster),
        size = 2.2,
        alpha = 0.75,
        position = position_jitter(width = 0.03, height = 0.03)
    ) +
    coord_sf(
        xlim = c(113.8, 120.5),
        ylim = c(3.95, 7.55),
        expand = FALSE,
        label_axes = list(
            bottom = "E",
            right = "N"
        )
    ) +
    scale_fill_viridis_d(
        name = "Country",
        option = "viridis",
        guide = "none"
    ) +
    scale_colour_viridis_d(
        name = "Population",
        option = "inferno",
        begin = 0.2,
        end = 0.9
    ) +
    labs(
        x = "Longitude",
        y = "Latitude"
    ) +
    theme_bw(base_size = 14) +
    theme(
        panel.grid = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 2.5), #nolint
        axis.text = element_text(colour = "black", size = 16),
        axis.title.x = element_text(size = 18),
        axis.title.y.right = element_text(size = 18),
        axis.title.y.left = element_blank(),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        legend.position = "bottom",
        axis.ticks = element_line(linewidth = 1.5),
        axis.ticks.length = unit(0.25, "cm")
    )

ggsave("sabah_map.png", sabah_map, width = 10, height = 8, dpi = 300)


# Is district associated with K cluster? (e.g. do we see geographic clustering of K clusters?) #nolint


# Prepare data (ensure factors, remove missing)
test_data <- sabah_points %>%
  filter(!is.na(cluster), !is.na(district)) %>%
  mutate(
    cluster = factor(cluster),
    district = factor(district)
  )

# Contingency table
tab <- table(test_data$district, test_data$cluster)

# Chi-square test (with simulation fallback if needed)
chisq_res <- suppressWarnings(chisq.test(tab))
if (any(chisq_res$expected < 5)) {
  chisq_res <- chisq.test(tab, simulate.p.value = TRUE, B = 10000)
}

# Print main result
print(chisq_res)

# Standardised residuals (enrichment / depletion)
std_res <- chisq.test(tab)$stdres

# Print residuals
print(std_res)

write.csv(
    round(as.data.frame.matrix(std_res), 3),
    "cluster_res_by_district.csv"
)

# Optional: proportions within district
prop_tab <- prop.table(tab, margin = 1)
print(prop_tab)

write.csv(
    round(as.data.frame.matrix(prop_tab), 3),
    "cluster_proportions_by_district.csv"
)


# ==================================================================
# 8. Geographic confounding analysis
#    Q: Is the K3-parasitemia association driven by district?
#    Logic: if geography is the real driver, non-K3 samples in Kudat
#    should be equally elevated. If ancestry is the driver, K3 should
#    be elevated regardless of which district samples come from.
# ==================================================================

# ---- 8.1 Build analysis dataset ----------------------------------

analysis_data <- sabah_points %>%
    filter(!is.na(parasitemia), parasitemia > 0, !is.na(district)) %>%
    mutate(
        is_k3    = cluster == "K3",
        log_para = log10(parasitemia),
        in_kudat = district == "Kudat"
    )

cat("\nSample counts by cluster and district:\n")
print(table(analysis_data$district, analysis_data$cluster))

# ---- 8.2 Overall K3 vs non-K3 (baseline) ------------------------

cat("\n--- Overall: K3 vs non-K3 ---\n")
analysis_data %>%
    group_by(is_k3) %>%
    summarise(
        n          = n(),
        median_para = round(median(parasitemia)),
        q25        = round(quantile(parasitemia, .25)),
        q75        = round(quantile(parasitemia, .75)),
        .groups    = "drop"
    ) %>%
    print()
wt_overall <- wilcox.test(log_para ~ is_k3, data = analysis_data)
cat(sprintf("Wilcoxon p = %.4f\n", wt_overall$p.value))

# ---- 8.3 Stratified: K3 vs non-K3 within each district ----------

strat_results <- analysis_data %>%
    group_by(district) %>%
    filter(sum(is_k3) >= 5, sum(!is_k3) >= 5) %>%
    summarise(
        n_k3      = sum(is_k3),
        n_nonk3   = sum(!is_k3),
        med_k3    = round(median(parasitemia[is_k3])),
        med_nonk3 = round(median(parasitemia[!is_k3])),
        p_val     = tryCatch(
            wilcox.test(log_para[is_k3], log_para[!is_k3])$p.value,
            error = function(e) NA_real_
        ),
        .groups = "drop"
    ) %>%
    mutate(
        direction = ifelse(med_k3 > med_nonk3, "K3 higher", "K3 lower/equal"),
        p_adj     = round(p.adjust(p_val, method = "BH"), 4),
        p_val     = round(p_val, 4)
    )

cat("\n--- K3 vs non-K3 stratified by district (BH-corrected) ---\n")
print(strat_results)
write.csv(strat_results, "stratified_k3_by_district.csv", row.names = FALSE)

# ---- 8.4 Kudat x K3 decomposition --------------------------------
# Four comparisons that separate geography from ancestry:

cat("\n--- Kudat x K3 decomposition ---\n")
cat("Median parasitemia by group:\n")
analysis_data %>%
    group_by(in_kudat, is_k3) %>%
    summarise(n = n(), median_para = round(median(parasitemia)), .groups = "drop") %>%
    print()

geo_tests <- tibble(
    comparison = c(
        "Non-K3: Kudat vs outside Kudat",
        "K3: Kudat vs outside Kudat",
        "Within Kudat: K3 vs non-K3",
        "Outside Kudat: K3 vs non-K3"
    ),
    p_value = c(
        wilcox.test(log_para ~ in_kudat, data = filter(analysis_data, !is_k3))$p.value, #nolint
        wilcox.test(log_para ~ in_kudat, data = filter(analysis_data,  is_k3))$p.value, #nolint
        wilcox.test(log_para ~ is_k3,    data = filter(analysis_data,  in_kudat))$p.value, #nolint
        wilcox.test(log_para ~ is_k3,    data = filter(analysis_data, !in_kudat))$p.value #nolint
    )
) %>%
    mutate(p_value = round(p_value, 4))

print(geo_tests)

# ---- 8.5 Linear model: does K3 effect survive district adjustment?

mod_unadj <- lm(log_para ~ is_k3,           data = analysis_data)
mod_adj   <- lm(log_para ~ is_k3 + district, data = analysis_data)

extract_k3 <- function(mod) {
    s <- coef(summary(mod))["is_k3TRUE", , drop = FALSE]
    data.frame(estimate = round(s[, 1], 3), se = round(s[, 2], 3),
               p_value  = round(s[, 4], 4))
}

cat("\n--- Linear model: K3 coefficient on log10(parasitemia) ---\n")
cat("Unadjusted:\n");            print(extract_k3(mod_unadj))
cat("Adjusted for district:\n"); print(extract_k3(mod_adj))

# ---- 8.6 Plots ---------------------------------------------------

# Faceted boxplot by district (districts with >= 15 samples)
top_districts <- analysis_data %>%
    count(district) %>%
    filter(n >= 15) %>%
    pull(district)

p_strat <- analysis_data %>%
    filter(district %in% top_districts) %>%
    ggplot(aes(x = cluster, y = log_para, fill = is_k3)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.8) +
    facet_wrap(~district) +
    scale_fill_manual(
        values = c("FALSE" = "#4477AA", "TRUE" = "#CC3311"),
        labels = c("Non-K3", "K3"),
        name   = NULL
    ) +
    labs(
        x     = "Cluster",
        y     = expression(log[10](Parasitemia)),
        title = "Parasitemia by cluster, stratified by district"
    ) +
    theme_bw(base_size = 13) +
    theme(strip.text = element_text(size = 11), legend.position = "bottom")

ggsave("parasitemia_k3_by_district.png", p_strat, width = 14, height = 8, dpi = 300)

# 2x2: Kudat x K3
p_2x2 <- analysis_data %>%
    mutate(
        group = case_when(
             is_k3 & in_kudat  ~ "K3 · Kudat",
             is_k3 & !in_kudat ~ "K3 · Other",
            !is_k3 & in_kudat  ~ "Non-K3 · Kudat",
            !is_k3 & !in_kudat ~ "Non-K3 · Other"
        ),
        group = factor(group, levels = c(
            "K3 · Kudat", "K3 · Other", "Non-K3 · Kudat", "Non-K3 · Other"
        ))
    ) %>%
    ggplot(aes(x = group, y = log_para, fill = group)) +
    geom_boxplot(outlier.size = 0.8, alpha = 0.85) +
    scale_fill_manual(values = c(
        "K3 · Kudat"     = "#CC3311",
        "K3 · Other"     = "#EE7733",
        "Non-K3 · Kudat" = "#0077BB",
        "Non-K3 · Other" = "#77BBDD"
    ), guide = "none") +
    labs(
        x     = NULL,
        y     = expression(log[10](Parasitemia)),
        title = "Geography vs ancestry: Kudat x K3 decomposition"
    ) +
    theme_bw(base_size = 13) +
    theme(axis.text.x = element_text(angle = 15, hjust = 1))

ggsave("parasitemia_kudat_k3_decomposition.png", p_2x2, width = 7, height = 5, dpi = 300)

cat("\nOutputs written:\n")
cat("  stratified_k3_by_district.csv\n")
cat("  parasitemia_k3_by_district.png\n")
cat("  parasitemia_kudat_k3_decomposition.png\n")


# ==================================================================
# 9. Ethnicity, K populations, geography, and parasitemia
# ==================================================================

library(tidyverse)
library(broom)
library(nnet)

# ---- 9.1 Build analysis dataset ----------------------------------

eth_data <- map_data %>%
  filter(case == "Case") %>%
  filter(!is.na(cluster), !is.na(ethnicity), ethnicity != "", !is.na(district)) %>%
  mutate(
    cluster = factor(cluster),
    district = factor(district),
    ethnicity = str_trim(ethnicity)
  )

cat("\nCounts by ethnicity:\n")
print(sort(table(eth_data$ethnicity), decreasing = TRUE))

# Optional: collapse very small ethnic groups to "Other"
eth_counts <- eth_data %>%
  count(ethnicity)

eth_data <- eth_data %>%
  mutate(
    ethnicity_collapsed = if_else(
      ethnicity %in% eth_counts$ethnicity[eth_counts$n >= 10],
      ethnicity,
      "Other"
    ),
    ethnicity_collapsed = factor(ethnicity_collapsed)
  )

cat("\nCounts by collapsed ethnicity:\n")
print(sort(table(eth_data$ethnicity_collapsed), decreasing = TRUE))

# ---- 9.2 Ethnicity vs K population -------------------------------

tab_eth_k <- table(eth_data$ethnicity_collapsed, eth_data$cluster)

cat("\n--- Ethnicity vs K population ---\n")
print(tab_eth_k)

# Chi-square with simulation if sparse
chisq_eth_k <- suppressWarnings(chisq.test(tab_eth_k))
if (any(chisq_eth_k$expected < 5)) {
  chisq_eth_k <- chisq.test(tab_eth_k, simulate.p.value = TRUE, B = 10000)
}
print(chisq_eth_k)

# Standardised residuals
stdres_eth_k <- suppressWarnings(chisq.test(tab_eth_k)$stdres)
cat("\nStandardised residuals: ethnicity vs K\n")
print(round(stdres_eth_k, 2))

# Proportions within ethnicity
prop_eth_k <- prop.table(tab_eth_k, margin = 1)
write.csv(
  round(as.data.frame.matrix(prop_eth_k), 3),
  "ethnicity_by_K_proportions.csv"
)

# ---- 9.3 Ethnicity vs district -----------------------------------

tab_eth_dist <- table(eth_data$ethnicity_collapsed, eth_data$district)

cat("\n--- Ethnicity vs district ---\n")
print(tab_eth_dist)

chisq_eth_dist <- suppressWarnings(chisq.test(tab_eth_dist))
if (any(chisq_eth_dist$expected < 5)) {
  chisq_eth_dist <- chisq.test(tab_eth_dist, simulate.p.value = TRUE, B = 10000)
}
print(chisq_eth_dist)

# ---- 9.4 Parasitemia models: does ethnicity add anything? --------

para_eth_data <- map_data %>%
  filter(
    case == "Case",
    !is.na(parasitemia), parasitemia > 0,
    !is.na(cluster),
    !is.na(ethnicity), ethnicity != "",
    !is.na(district),
    !is.na(age),
    !is.na(sex)
  ) %>%
  mutate(
    log10_parasitemia = log10(parasitemia),
    cluster = factor(cluster),
    district = factor(district),
    ethnicity = str_trim(ethnicity),
    ethnicity_collapsed = if_else(
      ethnicity %in% eth_counts$ethnicity[eth_counts$n >= 10],
      ethnicity,
      "Other"
    ),
    ethnicity_collapsed = factor(ethnicity_collapsed),
    sex = factor(sex)
  )

cat("\n--- Parasitemia models ---\n")

# Ethnicity alone
mod_eth_only <- lm(log10_parasitemia ~ ethnicity_collapsed, data = para_eth_data) #nolint

# Ethnicity + age + sex
mod_eth_adj <- lm(log10_parasitemia ~ ethnicity_collapsed + age + sex, data = para_eth_data) #nolint

# Ethnicity + district
mod_eth_dist <- lm(log10_parasitemia ~ ethnicity_collapsed + district, data = para_eth_data) #nolint

# Ethnicity + K + district + age + sex
mod_full <- lm(log10_parasitemia ~ ethnicity_collapsed + cluster + district + age + sex, data = para_eth_data) #nolint

cat("\nANOVA: ethnicity only\n")
print(anova(mod_eth_only))

cat("\nANOVA: ethnicity + age + sex\n")
print(anova(mod_eth_adj))

cat("\nANOVA: ethnicity + district\n")
print(anova(mod_eth_dist))

cat("\nANOVA: full model (ethnicity + K + district + age + sex)\n")
print(anova(mod_full))

write_tsv(tidy(mod_eth_only, conf.int = TRUE), "parasitemia_ethnicity_only.tsv")
write_tsv(tidy(mod_eth_adj, conf.int = TRUE), "parasitemia_ethnicity_age_sex.tsv") #nolint
write_tsv(tidy(mod_eth_dist, conf.int = TRUE), "parasitemia_ethnicity_district.tsv") #nolint
write_tsv(tidy(mod_full, conf.int = TRUE), "parasitemia_ethnicity_full_model.tsv") #nolint

# ---- 9.5 Optional: multinomial model for K ~ ethnicity + district

# This asks whether ethnicity predicts K after accounting for district
multinom_fit <- multinom(cluster ~ ethnicity_collapsed + district, data = eth_data, trace = FALSE) #nolint
write_tsv(tidy(multinom_fit, conf.int = TRUE), "K_on_ethnicity_and_district_multinom.tsv") #nolint

# ==================================================================
# 9.6 Which ethnic groups are associated with parasitemia, and in what direction?
# Builds on para_eth_data from the previous chunk
# ==================================================================

library(tidyverse)
library(broom)
library(emmeans)

# Check counts by ethnicity in the analysis set
eth_counts_para <- para_eth_data %>%
  count(ethnicity_collapsed, sort = TRUE)

print(eth_counts_para)

# Set the most common ethnicity as the reference group
ref_eth <- eth_counts_para %>%
  slice_max(n, n = 1) %>%
  pull(ethnicity_collapsed) %>%
  as.character()

cat("\nReference ethnicity:", ref_eth, "\n")

para_eth_data <- para_eth_data %>%
  mutate(
    ethnicity_collapsed = forcats::fct_relevel(ethnicity_collapsed, ref_eth)
  )

# Fit the same fully adjusted model
mod_eth_detail <- lm(
  log10_parasitemia ~ ethnicity_collapsed + cluster + district + age + sex,
  data = para_eth_data
)

# 1) Regression coefficients for ethnicity terms vs reference
eth_coef <- tidy(mod_eth_detail, conf.int = TRUE) %>%
  filter(str_detect(term, "^ethnicity_collapsed")) %>%
  mutate(
    ethnicity = str_remove(term, "^ethnicity_collapsed"),
    fold_change = 10^estimate,
    fold_change_low = 10^conf.low,
    fold_change_high = 10^conf.high
  ) %>%
  select(
    ethnicity, estimate, conf.low, conf.high, p.value,
    fold_change, fold_change_low, fold_change_high
  ) %>%
  arrange(p.value)

cat("\n--- Ethnicity coefficients vs reference group ---\n")
print(eth_coef)

write_tsv(eth_coef, "parasitemia_ethnicity_coefficients_vs_reference.tsv")

# 2) Adjusted mean log10 parasitemia for each ethnicity
emm_eth <- emmeans(mod_eth_detail, ~ ethnicity_collapsed)

emm_eth_df <- as.data.frame(emm_eth) %>%
  mutate(
    adjusted_parasitemia = 10^emmean,
    adjusted_parasitemia_low = 10^lower.CL,
    adjusted_parasitemia_high = 10^upper.CL
  ) %>%
  arrange(desc(emmean))

cat("\n--- Adjusted mean parasitemia by ethnicity ---\n")
print(emm_eth_df)

write_tsv(emm_eth_df, "parasitemia_ethnicity_adjusted_means.tsv")

# 3) Pairwise comparisons between ethnicities (BH-adjusted)
emm_pairs <- pairs(emm_eth, adjust = "BH") %>%
  as.data.frame() %>%
  arrange(p.value)

cat("\n--- Pairwise ethnicity comparisons (BH-adjusted) ---\n")
print(emm_pairs)

write_tsv(emm_pairs, "parasitemia_ethnicity_pairwise_BH.tsv")

# 4) Nice summary table: direction relative to reference
eth_summary <- emm_eth_df %>%
  transmute(
    ethnicity = ethnicity_collapsed,
    adjusted_mean_log10_parasitemia = round(emmean, 3),
    adjusted_mean_parasitemia = round(adjusted_parasitemia, 0),
    lower_95 = round(adjusted_parasitemia_low, 0),
    upper_95 = round(adjusted_parasitemia_high, 0),
    direction_vs_reference = case_when(
      ethnicity == ref_eth ~ "Reference",
      emmean > emm_eth_df$emmean[emm_eth_df$ethnicity_collapsed == ref_eth] ~ "Higher", #nolint
      emmean < emm_eth_df$emmean[emm_eth_df$ethnicity_collapsed == ref_eth] ~ "Lower", #nolint
      TRUE ~ "Similar"
    )
  )

cat("\n--- Summary of adjusted parasitemia by ethnicity ---\n")
print(eth_summary)

write_tsv(eth_summary, "parasitemia_ethnicity_summary.tsv")


# ==================================================================
# 9.7 Ethnicity, parasitemia, and severity
# Focus: are there ethnic groups with high parasitemia but low severity?
# Builds on map_data / para_eth_data objects from previous chunks
# ==================================================================

library(tidyverse)
library(broom)
library(emmeans)
library(forcats)

# ---- 9.7.1 Build severity analysis dataset -----------------------

sev_eth_data <- map_data %>%
  filter(
    case == "Case",
    sevemal %in% c("Um", "Sm"),
    !is.na(ethnicity), ethnicity != "",
    !is.na(age),
    !is.na(sex)
  ) %>%
  mutate(
    ethnicity = str_trim(ethnicity),
    sevemal = factor(sevemal, levels = c("Um", "Sm")),
    severe = if_else(sevemal == "Sm", 1, 0),
    sex = factor(sex)
  )

# Collapse rare ethnicities using the same rule as before
eth_counts_sev <- sev_eth_data %>%
  count(ethnicity, sort = TRUE)

sev_eth_data <- sev_eth_data %>%
  mutate(
    ethnicity_collapsed = if_else(
      ethnicity %in% eth_counts_sev$ethnicity[eth_counts_sev$n >= 10],
      ethnicity,
      "Other"
    ),
    ethnicity_collapsed = factor(ethnicity_collapsed)
  )

# Set most common ethnicity as reference
ref_eth_sev <- sev_eth_data %>%
  count(ethnicity_collapsed, sort = TRUE) %>%
  slice(1) %>%
  pull(ethnicity_collapsed) %>%
  as.character()

sev_eth_data <- sev_eth_data %>%
  mutate(
    ethnicity_collapsed = fct_relevel(ethnicity_collapsed, ref_eth_sev)
  )

cat("\nReference ethnicity for severity models:", ref_eth_sev, "\n")

cat("\nCounts by ethnicity (severity dataset):\n")
print(sev_eth_data %>% count(ethnicity_collapsed, sort = TRUE))

cat("\nSeverity counts by ethnicity:\n")
print(table(sev_eth_data$ethnicity_collapsed, sev_eth_data$sevemal))

# ---- 9.7.2 Ethnicity vs severity ---------------------------------

# Unadjusted
mod_sev_eth_only <- glm(
  severe ~ ethnicity_collapsed,
  data = sev_eth_data,
  family = binomial()
)

# Adjusted for age + sex
mod_sev_eth_adj <- glm(
  severe ~ ethnicity_collapsed + age + sex,
  data = sev_eth_data,
  family = binomial()
)

# Adjusted for age + sex + parasitemia
sev_eth_para_data <- sev_eth_data %>%
  filter(!is.na(parasitemia), parasitemia > 0) %>%
  mutate(log10_parasitemia = log10(parasitemia))

mod_sev_eth_para <- glm(
  severe ~ ethnicity_collapsed + age + sex + log10_parasitemia,
  data = sev_eth_para_data,
  family = binomial()
)

cat("\n--- Likelihood ratio tests ---\n")
cat("Ethnicity only:\n")
print(drop1(mod_sev_eth_only, test = "Chisq"))

cat("\nEthnicity + age + sex:\n")
print(drop1(mod_sev_eth_adj, test = "Chisq"))

cat("\nEthnicity + age + sex + parasitemia:\n")
print(drop1(mod_sev_eth_para, test = "Chisq"))

# Coefficients for ethnicity terms
sev_eth_coef <- tidy(mod_sev_eth_para, conf.int = TRUE, exponentiate = TRUE) %>%
  filter(str_detect(term, "^ethnicity_collapsed")) %>%
  mutate(
    ethnicity = str_remove(term, "^ethnicity_collapsed")
  ) %>%
  select(ethnicity, estimate, conf.low, conf.high, p.value) %>%
  arrange(p.value)

cat("\n--- Ethnicity odds ratios for severity (fully adjusted) ---\n")
print(sev_eth_coef)

write_tsv(sev_eth_coef, "severity_ethnicity_fully_adjusted_OR.tsv")

# ---- 9.7.3 Severity summaries by ethnicity -----------------------

severity_summary <- sev_eth_data %>%
  group_by(ethnicity_collapsed) %>%
  summarise(
    n_total = n(),
    n_severe = sum(severe),
    prop_severe = n_severe / n_total,
    .groups = "drop"
  )

cat("\n--- Raw severity summary by ethnicity ---\n")
print(severity_summary)

write_tsv(severity_summary, "severity_ethnicity_summary.tsv")

# ---- 9.7.4 Join with parasitemia summaries -----------------------

# Use the adjusted parasitemia means from the earlier model if available;
# otherwise re-fit quickly here for consistency
if (!exists("emm_eth_df")) {
  mod_eth_detail <- lm(
    log10_parasitemia ~ ethnicity_collapsed + cluster + district + age + sex,
    data = para_eth_data
  )
  
  emm_eth <- emmeans(mod_eth_detail, ~ ethnicity_collapsed)
  
  emm_eth_df <- as.data.frame(emm_eth) %>%
    mutate(
      adjusted_parasitemia = 10^emmean,
      adjusted_parasitemia_low = 10^lower.CL,
      adjusted_parasitemia_high = 10^upper.CL
    )
}

ethnicity_para_sev_summary <- emm_eth_df %>%
  select(
    ethnicity_collapsed,
    adjusted_mean_log10_parasitemia = emmean,
    adjusted_parasitemia,
    adjusted_parasitemia_low,
    adjusted_parasitemia_high
  ) %>%
  left_join(severity_summary, by = "ethnicity_collapsed") %>%
  mutate(
    parasitemia_rank = rank(-adjusted_parasitemia, ties.method = "min"),
    severity_rank = rank(prop_severe, ties.method = "min"),
    pattern = case_when(
      parasitemia_rank <= 3 & severity_rank <= 3 ~ "High parasitemia / low severity",
      parasitemia_rank <= 3 & severity_rank >= (n() - 2) ~ "High parasitemia / high severity",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(desc(adjusted_parasitemia))

cat("\n--- Ethnicity summary: adjusted parasitemia + raw severity ---\n")
print(ethnicity_para_sev_summary)

write_tsv(
  ethnicity_para_sev_summary,
  "ethnicity_parasitemia_severity_summary.tsv"
)

# ---- 9.7.5 Optional adjusted severity probabilities by ethnicity -

emm_sev <- emmeans(mod_sev_eth_para, ~ ethnicity_collapsed, type = "response")

emm_sev_df <- as.data.frame(emm_sev) %>%
  rename(
    adjusted_severe_prob = prob,
    adjusted_severe_prob_low = asymp.LCL,
    adjusted_severe_prob_high = asymp.UCL
  )

ethnicity_para_sev_adjusted <- emm_eth_df %>%
  select(
    ethnicity_collapsed,
    adjusted_mean_log10_parasitemia = emmean,
    adjusted_parasitemia
  ) %>%
  left_join(emm_sev_df, by = "ethnicity_collapsed") %>%
  arrange(desc(adjusted_parasitemia))

cat("\n--- Ethnicity summary: adjusted parasitemia + adjusted severe probability ---\n")
print(ethnicity_para_sev_adjusted)

write_tsv(
  ethnicity_para_sev_adjusted,
  "ethnicity_parasitemia_adjusted_severity_summary.tsv"
)