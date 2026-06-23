#!/usr/bin/env Rscript
# ============================================================================
# figure1_analyses.R
# ----------------------------------------------------------------------------
# Consolidated Figure 1 analyses for:
#   Westaway et al. "Human genetic risk factors of severe Plasmodium knowlesi
#   malaria" (Nature Genetics submission)
#
# This single script reproduces every numerical value cited in the Results
# section before Figure 1, and assembles the Figure 1 PDF.
#
# Sections:
#   0. Setup and configuration
#   1. Load and merge metadata + ADMIXTURE K=4 cluster assignments
#   2. Clinical epidemiology analyses (Results Paragraph A)
#   3. Host population-structure analyses (Results Paragraph B)
#   4. Host-parasite concordance (Results Paragraph C)
#   5. Figure 1 panels (a-g)
#   6. Figure 1 assembly and export
#
# Input files (paths configured in the CONFIG block below):
#   data/gwas_metadata_extended.tsv  One row per case sample with severity,
#                                    parasitemia, age, sex, ethnicity, district,
#                                    long, lat, coord_source.
#   data/admix_clusters_k4.tsv       ADMIXTURE K=4 posterior cluster per Axiom
#                                    sample ID.
#   data/overlapping_samples.tsv     The 217 paired host-parasite samples
#                                    (host_sample_original, human_cluster,
#                                    parasite_sample_name, parasite_cluster).
#   data/Pk_autosomes.eigenvec       PLINK2 PCA output (space-delimited FID IID
#                                    PC1..PC10); matches the autosomal QC+LD
#                                    pipeline used for the GWAS GRM.
#   data/Pk_autosomes.eigenval       Corresponding eigenvalues (one per line).
#
# Outputs:
#   outputs/*.tsv                    One tsv per statistical model, with
#                                    tidy() output and model label.
#   outputs/summary_stats.txt        Human-readable summary of headline values.
#   figures/figure1.pdf              Composite 7-panel Figure 1.
#   figures/figure1_*.png            Individual panel exports.
#
# All code is vectorised base R + tidyverse; no hardcoded paths outside of the
# CONFIG block. Run with:  Rscript figure1_analyses.R
# ============================================================================

# ---- 0. SETUP ---------------------------------------------------------------

suppressPackageStartupMessages({
    library(tidyverse)
    library(broom)
    library(janitor)
    library(car)           # Anova(type = "II")
    library(emmeans)
    library(sf)
    library(rnaturalearth)
    library(rnaturalearthdata)
    library(patchwork)
})

# ---- CONFIG ----
DATA_DIR    <- "data"
OUTPUT_DIR  <- "outputs"
FIGURES_DIR <- "figures"
ETHNICITY_MIN_N <- 10   # ethnic groups with fewer than this are collapsed to "Other"
KUDAT_LABEL <- "Kudat"  # district label used for Kudat-specific tests
REFERENCE_K <- "K1"     # reference ADMIXTURE cluster (alphabetical default)

dir.create(OUTPUT_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(FIGURES_DIR, showWarnings = FALSE, recursive = TRUE)

# Severity and sex palettes (match manuscript Figure 1)
severity_cols <- c("Non-severe" = "#d44842", "Severe" = "#22a884")
sex_cols      <- c("Female"     = "#f57d15", "Male"   = "#414487")

# Convenience: write tidy output with a model label column
write_tidy <- function(df, path, label = NULL) {
    if (!is.null(label)) df <- df %>% mutate(model = label, .before = 1)
    readr::write_tsv(df, file.path(OUTPUT_DIR, path))
    invisible(df)
}

# Global summary log (appended throughout the script)
summary_log <- character()
log_line <- function(...) {
    line <- paste0(sprintf(...))
    message(line)
    summary_log <<- c(summary_log, line)
}

sf_use_s2(FALSE)
set.seed(42)

# ---- 1. LOAD AND MERGE DATA -------------------------------------------------

meta <- read_tsv(file.path(DATA_DIR, "gwas_metadata_extended.tsv"),
                 show_col_types = FALSE) %>% clean_names()
k_clusters <- read_tsv(file.path(DATA_DIR, "admix_clusters_k4.tsv"),
                       show_col_types = FALSE) %>% clean_names()

# The K-cluster file has Axiom IDs like
#   5515344484465072025599_Pk_mal-96_C09_WES12141A801_PCM271.CEL
# Strategy:
#   1. Extract the terminal token before .CEL (e.g. "PCM271", "CCK180B")
#   2. Create a fallback where a trailing capital letter is stripped
#      (e.g. "CCK180B" -> "CCK180"), used only when the exact match fails.
k_clusters_clean <- k_clusters %>%
    mutate(
        sample_extracted = str_extract(sample, "[^_]+(?=\\.CEL$)"),
        sample_stripped  = str_remove(sample_extracted,
                                      "(?<=[A-Z]{2,3}\\d{3})[A-Z]$")
    )

# Exact join first
meta_join <- meta %>%
    rename(sample_meta = sample) %>%
    left_join(
        k_clusters_clean %>% distinct(sample_extracted, cluster),
        by = c("sample_meta" = "sample_extracted")
    ) %>%
    mutate(sample_stripped = str_remove(sample_meta,
                                        "(?<=[A-Z]{2,3}\\d{3})[A-Z]$"))

# Fallback join: only use stripped matches that are themselves unique
fallback <- k_clusters_clean %>%
    distinct(sample_stripped, cluster) %>%
    group_by(sample_stripped) %>%
    filter(n_distinct(cluster) == 1) %>%
    ungroup()

cases <- meta_join %>%
    left_join(fallback, by = "sample_stripped", suffix = c("", "_fb")) %>%
    mutate(
        cluster = coalesce(cluster, cluster_fb),
        cluster = factor(cluster, levels = c("K1", "K2", "K3", "K4"))
    ) %>%
    filter(case == "Case") %>%
    mutate(
        severity = factor(
            case_when(sevemal == "Sm" ~ "Severe",
                      sevemal == "Um" ~ "Non-severe",
                      TRUE ~ NA_character_),
            levels = c("Non-severe", "Severe")
        ),
        severe_bin        = if_else(severity == "Severe", 1L, 0L),
        sex               = factor(str_trim(sex),
                                   levels = c("F", "M"),
                                   labels = c("Female", "Male")),
        parasitemia       = suppressWarnings(as.numeric(parasitemia)),
        log10_parasitemia = if_else(!is.na(parasitemia) & parasitemia > 0,
                                    log10(parasitemia), NA_real_),
        age               = suppressWarnings(as.numeric(age)),
        long              = suppressWarnings(as.numeric(long)),
        lat               = suppressWarnings(as.numeric(lat))
    )

log_line("Cases loaded: %d (K1=%d, K2=%d, K3=%d, K4=%d, NA=%d)",
         nrow(cases),
         sum(cases$cluster == "K1", na.rm = TRUE),
         sum(cases$cluster == "K2", na.rm = TRUE),
         sum(cases$cluster == "K3", na.rm = TRUE),
         sum(cases$cluster == "K4", na.rm = TRUE),
         sum(is.na(cases$cluster)))
log_line("  Severe = %d   Non-severe = %d",
         sum(cases$severe_bin == 1, na.rm = TRUE),
         sum(cases$severe_bin == 0, na.rm = TRUE))
log_line("  Parasitemia available: %d",
         sum(!is.na(cases$log10_parasitemia)))

para_cases <- cases %>% filter(!is.na(log10_parasitemia))

# ============================================================================
# 2. CLINICAL EPIDEMIOLOGY  (Results Paragraph A)
# ============================================================================

log_line("\n===== Paragraph A: Clinical epidemiology =====")

# 2.1  Severity ~ log10(parasitemia), unadjusted and adjusted for age + sex
m_sev_paras       <- glm(severe_bin ~ log10_parasitemia,
                         data = para_cases, family = binomial())
m_sev_paras_adj   <- glm(severe_bin ~ log10_parasitemia + age + sex,
                         data = para_cases, family = binomial())
write_tidy(
    bind_rows(
        tidy(m_sev_paras,     conf.int = TRUE, exponentiate = TRUE) %>%
            filter(term == "log10_parasitemia") %>% mutate(model = "unadj"),
        tidy(m_sev_paras_adj, conf.int = TRUE, exponentiate = TRUE) %>%
            filter(term == "log10_parasitemia") %>% mutate(model = "adj_age_sex")
    ),
    "01_severity_on_parasitemia.tsv"
)
log_line("Severity ~ log10(parasitemia):  OR = %.2f  P = %.2e  (n = %d)",
         exp(coef(m_sev_paras)["log10_parasitemia"]),
         summary(m_sev_paras)$coefficients["log10_parasitemia", "Pr(>|z|)"],
         nobs(m_sev_paras))

# 2.2  log10(parasitemia) ~ age  (univariate)
m_age_paras <- lm(log10_parasitemia ~ age, data = para_cases)
write_tidy(tidy(m_age_paras, conf.int = TRUE),
           "02_parasitemia_on_age.tsv", label = "age_only")
log_line("log10(parasitemia) ~ age:       beta = %.5f  P = %.2e",
         coef(m_age_paras)["age"],
         summary(m_age_paras)$coefficients["age", "Pr(>|t|)"])

# 2.3  Severity ~ age (univariate; uses ALL cases, not parasitemia-subsetted)
#      and Severity ~ age + parasitemia (mediation check, parasitemia subset)
m_age_sev       <- glm(severe_bin ~ age,
                       data = cases, family = binomial())
m_age_paras_sev <- glm(severe_bin ~ age + log10_parasitemia,
                       data = para_cases, family = binomial())
write_tidy(
    bind_rows(
        tidy(m_age_sev,       conf.int = TRUE, exponentiate = TRUE) %>%
            filter(term == "age") %>% mutate(model = "unadj"),
        tidy(m_age_paras_sev, conf.int = TRUE, exponentiate = TRUE) %>%
            filter(term == "age") %>% mutate(model = "parasitemia_adj")
    ),
    "03_severity_on_age.tsv"
)
log_line("Severity ~ age (unadj):         OR(age) = %.4f   P = %.2e",
         exp(coef(m_age_sev)["age"]),
         summary(m_age_sev)$coefficients["age", "Pr(>|z|)"])
log_line("Severity ~ age + parasitemia:   OR(age) = %.4f   (attenuated)",
         exp(coef(m_age_paras_sev)["age"]))

# 2.4  Severity ~ sex, and Severity ~ sex + age (uses ALL cases to match the
#      x_chrom_analysis_v2.Rmd specification)
m_sex_sev      <- glm(severe_bin ~ sex,
                      data = cases, family = binomial())
m_sex_age_sev  <- glm(severe_bin ~ sex + age,
                      data = cases, family = binomial())
write_tidy(
    bind_rows(
        tidy(m_sex_sev,     conf.int = TRUE, exponentiate = TRUE) %>%
            filter(str_detect(term, "sex")) %>% mutate(model = "unadj"),
        tidy(m_sex_age_sev, conf.int = TRUE, exponentiate = TRUE) %>%
            filter(str_detect(term, "sex")) %>% mutate(model = "age_adj")
    ),
    "04_severity_on_sex.tsv"
)
log_line("Severity ~ sex (unadj):         P(sexM) = %.3f",
         summary(m_sex_sev)$coefficients[grep("sex", rownames(summary(m_sex_sev)$coefficients)), "Pr(>|z|)"])
log_line("Severity ~ sex + age:           OR(Male) = %.3f   P = %.3f",
         exp(coef(m_sex_age_sev)[grep("sex", names(coef(m_sex_age_sev)))]),
         summary(m_sex_age_sev)$coefficients[grep("sex", rownames(summary(m_sex_age_sev)$coefficients)), "Pr(>|z|)"])

# ============================================================================
# 3. HOST POPULATION STRUCTURE  (Results Paragraph B)
# ============================================================================

log_line("\n===== Paragraph B: Host population structure =====")

# 3.1  Severity ~ cluster  (chi-square and logistic per-cluster)
sev_cluster_tab    <- table(cases$cluster, cases$severe_bin)
sev_cluster_chisq  <- chisq.test(sev_cluster_tab)
m_sev_cluster      <- glm(severe_bin ~ cluster,
                          data = cases %>% filter(!is.na(cluster)),
                          family = binomial())
log_line("chi^2 severity x cluster:       P = %.3f", sev_cluster_chisq$p.value)
write_tidy(
    tidy(m_sev_cluster, conf.int = TRUE, exponentiate = TRUE) %>%
        filter(str_detect(term, "cluster")),
    "05_severity_on_cluster.tsv", label = "logistic_perK"
)

# 3.2  log10(parasitemia) ~ cluster  (marginal ANOVA + per-cluster coefficients)
m_paras_cluster <- lm(log10_parasitemia ~ cluster,
                      data = para_cases %>% filter(!is.na(cluster)))
aov_paras_cluster <- anova(m_paras_cluster)  # Type I; single-predictor so == Type II
write_tidy(tidy(aov_paras_cluster),
           "06a_parasitemia_cluster_ANOVA.tsv", label = "marginal_ANOVA")
write_tidy(
    tidy(m_paras_cluster, conf.int = TRUE) %>% filter(str_detect(term, "cluster")),
    "06b_parasitemia_cluster_coefs.tsv", label = "marginal_coefs"
)
log_line("ANOVA parasitemia ~ cluster:     F = %.3f  P = %.3f",
         aov_paras_cluster$`F value`[1], aov_paras_cluster$`Pr(>F)`[1])
for (k in c("clusterK2", "clusterK3", "clusterK4")) {
    b   <- coef(m_paras_cluster)[k]
    pv  <- summary(m_paras_cluster)$coefficients[k, "Pr(>|t|)"]
    log_line("  %s:  beta = %.3f  P = %.4f  (fold = %.3f)",
             k, b, pv, 10^b)
}

# 3.3  Kudat x K3 stratified Wilcoxon tests (matches the authoritative
#      stratified_k3_by_district.csv idiom)
stratified <- para_cases %>%
    filter(!is.na(cluster), !is.na(district)) %>%
    mutate(is_k3    = cluster == "K3",
           in_kudat = district == KUDAT_LABEL)

geo_tests <- tibble(
    comparison = c("K3 vs non-K3 within Kudat",
                   "K3 vs non-K3 outside Kudat",
                   "Non-K3: Kudat vs outside",
                   "K3: Kudat vs outside"),
    p_value = c(
        wilcox.test(log10_parasitemia ~ is_k3,
                    data = filter(stratified,  in_kudat))$p.value,
        wilcox.test(log10_parasitemia ~ is_k3,
                    data = filter(stratified, !in_kudat))$p.value,
        wilcox.test(log10_parasitemia ~ in_kudat,
                    data = filter(stratified, !is_k3))$p.value,
        wilcox.test(log10_parasitemia ~ in_kudat,
                    data = filter(stratified,  is_k3))$p.value
    )
) %>% mutate(p_value = round(p_value, 4))
write_tsv(geo_tests, file.path(OUTPUT_DIR, "07_kudat_k3_stratified_wilcoxon.tsv"))

for (i in seq_len(nrow(geo_tests))) {
    log_line("  %-30s  P = %.4f",
             geo_tests$comparison[i], geo_tests$p_value[i])
}

# 3.4  Multivariable log10(parasitemia) model with Type II ANOVA
eth_counts_tbl <- cases %>%
    filter(!is.na(ethnicity), ethnicity != "") %>%
    count(ethnicity)
keep_eth <- eth_counts_tbl %>% filter(n >= ETHNICITY_MIN_N) %>% pull(ethnicity)

para_multi <- cases %>%
    filter(
        !is.na(log10_parasitemia), !is.na(cluster), !is.na(district),
        !is.na(ethnicity), ethnicity != "",
        !is.na(age), !is.na(sex)
    ) %>%
    mutate(
        ethnicity_collapsed = if_else(ethnicity %in% keep_eth,
                                      ethnicity, "Other"),
        ethnicity_collapsed = factor(ethnicity_collapsed)
    )

m_full <- lm(log10_parasitemia ~ ethnicity_collapsed + cluster + district +
                                 age + sex,
             data = para_multi)
type2 <- Anova(m_full, type = "II")
write_tidy(tidy(type2),  "08a_parasitemia_full_typeII.tsv",
           label = "type_II")
write_tidy(tidy(m_full, conf.int = TRUE),
           "08b_parasitemia_full_coefs.tsv",
           label = "full_model_coefs")
log_line("Multivariable Type II ANOVA (parasitemia):")
for (term in rownames(type2)) {
    p <- type2[term, "Pr(>F)"]
    if (!is.na(p)) log_line("  %-22s  P = %.3g", term, p)
}

# 3.5  Adjusted means by ethnicity (for supplementary reporting)
emm_eth <- emmeans(m_full, ~ ethnicity_collapsed)
write_tsv(
    as_tibble(emm_eth) %>%
        mutate(adj_parasitemia = 10^emmean,
               adj_parasitemia_low = 10^lower.CL,
               adj_parasitemia_high = 10^upper.CL) %>%
        arrange(desc(emmean)),
    file.path(OUTPUT_DIR, "09_parasitemia_ethnicity_emmeans.tsv")
)

# ============================================================================
# 4. HOST-PARASITE CONCORDANCE  (Results Paragraph C)
# ============================================================================

log_line("\n===== Paragraph C: Host-parasite concordance =====")

overlap <- read_tsv(file.path(DATA_DIR, "overlapping_samples.tsv"),
                    show_col_types = FALSE) %>% clean_names()

hp_tab <- table(overlap$parasite_cluster, overlap$human_cluster)
hp_chi <- suppressWarnings(chisq.test(hp_tab))
hp_fisher <- fisher.test(hp_tab, simulate.p.value = TRUE, B = 20000)
cramers_v <- as.numeric(sqrt(hp_chi$statistic /
                             (sum(hp_tab) * (min(dim(hp_tab)) - 1))))

log_line("n paired samples = %d", sum(hp_tab))
log_line("chi^2 P = %.4f   Fisher's P = %.4f   Cramer's V = %.3f",
         hp_chi$p.value, hp_fisher$p.value, cramers_v)

# K3 x Mf odds ratio with and without district adjustment
# Join the paired samples back to case metadata to pick up district.
# overlap$human_sample_original is the full Axiom CEL ID, so extract the
# terminal short sample token (e.g. PCM265) to match cases$sample_meta.
overlap_meta <- overlap %>%
    mutate(
        human_short = str_extract(human_sample_original, "[^_]+(?=\\.CEL$)"),
        human_short = str_remove(human_short,
                                 "(?<=[A-Z]{2,3}\\d{3})[A-Z]$")
    ) %>%
    left_join(cases %>% select(sample_meta, district),
              by = c("human_short" = "sample_meta")) %>%
    mutate(parasite_binary = if_else(parasite_cluster == "Mf", 1, 0),
           human_cluster   = factor(human_cluster,
                                    levels = c("K1", "K2", "K3", "K4")))

# Use the same subset for unadjusted and adjusted models (complete cases on
# district) so the effect comparison is apples-to-apples and matches the
# authoritative confounding_analysis_results.csv.
overlap_cc <- overlap_meta %>% filter(!is.na(district))
m_hp_unadj <- glm(parasite_binary ~ human_cluster,
                  data = overlap_cc, family = binomial())
m_hp_adj   <- glm(parasite_binary ~ human_cluster + district,
                  data = overlap_cc, family = binomial())
hp_res <- bind_rows(
    tidy(m_hp_unadj, conf.int = TRUE, exponentiate = TRUE) %>%
        filter(str_detect(term, "human_cluster")) %>%
        mutate(model = "No District"),
    tidy(m_hp_adj,   conf.int = TRUE, exponentiate = TRUE) %>%
        filter(str_detect(term, "human_cluster")) %>%
        mutate(model = "With District")
)
write_tsv(hp_res, file.path(OUTPUT_DIR, "10_host_parasite_OR.tsv"))

or_k3_unadj <- hp_res %>% filter(model == "No District",
                                 term == "human_clusterK3") %>% pull(estimate)
p_k3_unadj  <- hp_res %>% filter(model == "No District",
                                 term == "human_clusterK3") %>% pull(p.value)
or_k3_adj   <- hp_res %>% filter(model == "With District",
                                 term == "human_clusterK3") %>% pull(estimate)
p_k3_adj    <- hp_res %>% filter(model == "With District",
                                 term == "human_clusterK3") %>% pull(p.value)
log_line("K3 -> Mf odds ratio:")
log_line("  unadjusted:   OR = %.2f  P = %.3f", or_k3_unadj, p_k3_unadj)
log_line("  + district:   OR = %.2f  P = %.3f", or_k3_adj,   p_k3_adj)

# Parasite cluster x district chi^2 with simulation (for Paragraph C)
para_dist_tab <- overlap_meta %>%
    filter(!is.na(district)) %>%
    { table(.$parasite_cluster, .$district) }
para_dist_chi <- suppressWarnings(
    chisq.test(para_dist_tab, simulate.p.value = TRUE, B = 20000)
)
log_line("Parasite cluster x district chi^2 (sim): P = %.2e",
         para_dist_chi$p.value)

# ============================================================================
# 5. FIGURE 1 PANELS
# ============================================================================

log_line("\n===== Figure 1 panels =====")

# 5.a  Panel A: SEA country map
sea_countries <- ne_countries(
    country = c("malaysia", "indonesia", "thailand", "vietnam", "philippines",
                "brunei", "singapore", "cambodia", "laos", "vietnam", "myanmar"),
    scale   = "medium",
    returnclass = "sf"
)
sabah_poly <- ne_states(country = "malaysia", returnclass = "sf") %>%
    filter(name == "Sabah")

p_A <- ggplot() +
    geom_sf(data = sea_countries, aes(fill = admin),
            colour = "white", linewidth = 0.2) +
    geom_sf(data = sabah_poly, fill = NA, colour = "black", linewidth = 0.5) +
    coord_sf(xlim = c(92, 125.2), ylim = c(-12, 22), expand = FALSE) +
    scale_fill_viridis_d(name = "Country") +
    labs(x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "bottom")

# 5.b  Panel B: Sabah inset with K colouring
sabah_points <- cases %>%
    filter(!is.na(long), !is.na(lat), !is.na(cluster),
           long >= 115, long <= 119.5, lat >= 4, lat <= 7.5)

p_B <- ggplot() +
    geom_sf(data = sabah_poly, fill = "grey95", colour = "black",
            linewidth = 0.6) +
    geom_point(data = sabah_points,
               aes(x = long, y = lat, colour = cluster),
               size = 1.8, alpha = 0.75,
               position = position_jitter(width = 0.03, height = 0.03)) +
    coord_sf(xlim = c(115, 119.5), ylim = c(3.95, 7.55), expand = FALSE) +
    scale_colour_viridis_d(name = "Population", option = "inferno",
                           begin = 0.2, end = 0.9) +
    labs(x = "Longitude", y = "Latitude") +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "bottom")

# 5.c / 5.d  PCA panels (require PLINK2 --pca output)
pca_path  <- file.path(DATA_DIR, "Pk_autosomes.eigenvec")
eval_path <- file.path(DATA_DIR, "Pk_autosomes.eigenval")
if (file.exists(pca_path) && file.exists(eval_path)) {
    pca <- read_table(pca_path, col_names = FALSE, show_col_types = FALSE)
    pca_colnames <- c("FID", "IID", paste0("PC", seq_len(ncol(pca) - 2)))
    names(pca)   <- pca_colnames
    eig <- as.numeric(readLines(eval_path))
    pc_var <- round(100 * eig / sum(eig), 1)

    pca_ck <- pca %>%
        left_join(k_clusters_clean %>% distinct(sample_extracted, cluster),
                  by = c("IID" = "sample_extracted")) %>%
        filter(!is.na(cluster))

    pca_theme <- theme_bw(base_size = 11) +
        theme(panel.grid = element_blank(), legend.position = "bottom")

    p_C <- ggplot(pca_ck, aes(PC1, PC2, colour = cluster)) +
        geom_point(size = 1.5, alpha = 0.8) +
        scale_colour_viridis_d(name = "Population", option = "inferno",
                               begin = 0.2, end = 0.9) +
        labs(x = sprintf("PC1 (%.1f%%)", pc_var[1]),
             y = sprintf("PC2 (%.1f%%)", pc_var[2])) +
        pca_theme
    p_D <- ggplot(pca_ck, aes(PC1, PC3, colour = cluster)) +
        geom_point(size = 1.5, alpha = 0.8) +
        scale_colour_viridis_d(name = "Population", option = "inferno",
                               begin = 0.2, end = 0.9) +
        labs(x = sprintf("PC1 (%.1f%%)", pc_var[1]),
             y = sprintf("PC3 (%.1f%%)", pc_var[3])) +
        pca_theme
} else {
    log_line("!! PCA eigenvec/eigenval not found at %s; skipping panels c/d.",
             pca_path)
    p_C <- plot_spacer()
    p_D <- plot_spacer()
}

# 5.e  Panel E: log10(parasitemia) violin by severity
plot_df_sev <- para_cases %>% filter(!is.na(severity))
p_E <- ggplot(plot_df_sev, aes(severity, log10_parasitemia, fill = severity)) +
    geom_violin(alpha = 0.5, colour = NA, width = 0.9) +
    geom_jitter(shape = 21, colour = "black", stroke = 0.4,
                alpha = 0.5, size = 1.8, width = 0.12) +
    scale_fill_manual(values = severity_cols, guide = "none") +
    labs(x = "Severity",
         y = expression(log[10]*" parasitemia (parasites/"*mu*"L)")) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank())

# 5.f  Panel F: severity logistic regression vs log10(parasitemia)
p_F <- ggplot(plot_df_sev, aes(log10_parasitemia, severe_bin)) +
    geom_jitter(aes(fill = severity), shape = 21, colour = "black",
                stroke = 0.4, alpha = 0.5, size = 1.8,
                height = 0.05, width = 0) +
    geom_smooth(method = "glm", method.args = list(family = "binomial"),
                colour = "black", linewidth = 1.1, se = TRUE) +
    scale_fill_manual(values = severity_cols, guide = "none") +
    scale_y_continuous("Probability of severe malaria",
                       breaks = c(0, 1), labels = c("Non-severe", "Severe"),
                       limits = c(-0.05, 1.05)) +
    labs(x = expression(log[10]*" parasitemia (parasites/"*mu*"L)")) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank())

# 5.g  Panel G: log10(parasitemia) vs age, coloured by sex
p_G <- ggplot(para_cases %>% filter(!is.na(sex)),
              aes(age, log10_parasitemia)) +
    geom_point(aes(fill = sex), shape = 21, colour = "black",
               stroke = 0.4, alpha = 0.55, size = 1.8) +
    geom_smooth(method = "lm", colour = "black", linewidth = 1.1, se = TRUE) +
    scale_fill_manual(values = sex_cols, name = "Sex") +
    labs(x = "Age (years)",
         y = expression(log[10]*" parasitemia (parasites/"*mu*"L)")) +
    theme_bw(base_size = 11) +
    theme(panel.grid = element_blank(), legend.position = "bottom")

# ============================================================================
# 6. FIGURE 1 ASSEMBLY
# ============================================================================

# Three-row layout:
#   row 1: SEA map (wide) + Sabah inset
#   row 2: PC1/PC2, PC1/PC3
#   row 3: parasitemia~severity violin, severity logistic, parasitemia~age
fig1 <- (p_A + p_B) /
        (p_C + p_D) /
        (p_E + p_F + p_G) +
        plot_layout(heights = c(1.3, 1.0, 1.0)) +
        plot_annotation(tag_levels = "a") &
        theme(plot.tag = element_text(face = "bold", size = 14))

ggsave(file.path(FIGURES_DIR, "figure1.pdf"), fig1,
       width = 16, height = 16, dpi = 300)
ggsave(file.path(FIGURES_DIR, "figure1.png"), fig1,
       width = 16, height = 16, dpi = 300)

# Individual panels for reuse
ggsave(file.path(FIGURES_DIR, "figure1_A_sea.png"),   p_A,
       width = 8, height = 8, dpi = 300)
ggsave(file.path(FIGURES_DIR, "figure1_B_sabah.png"), p_B,
       width = 8, height = 6, dpi = 300)
if (inherits(p_C, "ggplot")) {
    ggsave(file.path(FIGURES_DIR, "figure1_C_pca12.png"), p_C,
           width = 6, height = 5, dpi = 300)
    ggsave(file.path(FIGURES_DIR, "figure1_D_pca13.png"), p_D,
           width = 6, height = 5, dpi = 300)
}
ggsave(file.path(FIGURES_DIR, "figure1_E_parasitemia_by_severity.png"), p_E,
       width = 6, height = 5, dpi = 300)
ggsave(file.path(FIGURES_DIR, "figure1_F_severity_logistic.png"), p_F,
       width = 6, height = 5, dpi = 300)
ggsave(file.path(FIGURES_DIR, "figure1_G_parasitemia_by_age_sex.png"), p_G,
       width = 7, height = 5, dpi = 300)

# Human-readable summary of all headline values
writeLines(c("figure1_analyses.R — summary log",
             format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             "",
             summary_log),
           file.path(OUTPUT_DIR, "summary_stats.txt"))

cat("\nAll outputs written to:\n  ",
    normalizePath(OUTPUT_DIR, mustWork = FALSE), "\n  ",
    normalizePath(FIGURES_DIR, mustWork = FALSE), "\n",
    sep = "")
cat("\n---- sessionInfo() ----\n")
print(sessionInfo())
