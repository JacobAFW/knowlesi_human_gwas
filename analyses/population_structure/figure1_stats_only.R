#!/usr/bin/env Rscript
# ============================================================================
# figure1_stats_only.R
# ----------------------------------------------------------------------------
# Stats-only re-run of sections 0-4 of scripts/figure1_analyses.R.
#
# All model code (glm/lm/anova/Anova/emmeans, filters, factor levels, join
# strategy) is copied verbatim from the canonical script. No mapping libraries
# and no figure/panel code are loaded. Adds a section-11 writer that emits the
# parasite-cluster x district contingency table and its simulated chi-square as
# outputs/11_parasite_by_district_chisq.tsv. The canonical script is not
# touched.
# ============================================================================

suppressPackageStartupMessages({
    library(tidyverse)
    library(broom)
    library(janitor)
    library(car)           # Anova(type = "II")
    library(emmeans)
})

# ---- CONFIG ----
DATA_DIR    <- "/path/to/Human_GWAS/Figures/Figure_1_&_ass_analyses/map"
OUTPUT_DIR  <- "/path/to/Human_GWAS/Figures/Figure_1_&_ass_analyses/outputs"
OVERLAP_TSV <- "/path/to/Human_GWAS/Figures/Figure_1_&_ass_analyses/overlapping_samples.tsv"
ETHNICITY_MIN_N <- 10
KUDAT_LABEL <- "Kudat"
REFERENCE_K <- "K1"

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

write_tidy <- function(df, path, label = NULL) {
    if (!is.null(label)) df <- df %>% mutate(model = label, .before = 1)
    readr::write_tsv(df, file.path(OUTPUT_DIR, path))
    invisible(df)
}

summary_log <- character()
log_line <- function(...) {
    line <- paste0(sprintf(...))
    message(line)
    summary_log <<- c(summary_log, line)
}

set.seed(42)

# ---- 1. LOAD AND MERGE DATA -------------------------------------------------

meta <- read_tsv(file.path(DATA_DIR, "gwas_metadata_extended.tsv"),
                 show_col_types = FALSE) %>% clean_names()
k_clusters <- read_tsv(file.path(DATA_DIR, "admix_clusters_k4.tsv"),
                       show_col_types = FALSE) %>% clean_names()

k_clusters_clean <- k_clusters %>%
    mutate(
        sample_extracted = str_extract(sample, "[^_]+(?=\\.CEL$)"),
        sample_stripped  = str_remove(sample_extracted,
                                      "(?<=[A-Z]{2,3}\\d{3})[A-Z]$")
    )

meta_join <- meta %>%
    rename(sample_meta = sample) %>%
    left_join(
        k_clusters_clean %>% distinct(sample_extracted, cluster),
        by = c("sample_meta" = "sample_extracted")
    ) %>%
    mutate(sample_stripped = str_remove(sample_meta,
                                        "(?<=[A-Z]{2,3}\\d{3})[A-Z]$"))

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

m_age_paras <- lm(log10_parasitemia ~ age, data = para_cases)
write_tidy(tidy(m_age_paras, conf.int = TRUE),
           "02_parasitemia_on_age.tsv", label = "age_only")
log_line("log10(parasitemia) ~ age:       beta = %.5f  P = %.2e",
         coef(m_age_paras)["age"],
         summary(m_age_paras)$coefficients["age", "Pr(>|t|)"])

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

m_paras_cluster <- lm(log10_parasitemia ~ cluster,
                      data = para_cases %>% filter(!is.na(cluster)))
aov_paras_cluster <- anova(m_paras_cluster)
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

overlap <- read_tsv(OVERLAP_TSV, show_col_types = FALSE) %>% clean_names()

hp_tab <- table(overlap$parasite_cluster, overlap$human_cluster)
hp_chi <- suppressWarnings(chisq.test(hp_tab))
hp_fisher <- fisher.test(hp_tab, simulate.p.value = TRUE, B = 20000)
cramers_v <- as.numeric(sqrt(hp_chi$statistic /
                             (sum(hp_tab) * (min(dim(hp_tab)) - 1))))

log_line("n paired samples = %d", sum(hp_tab))
log_line("chi^2 P = %.4f   Fisher's P = %.4f   Cramer's V = %.3f",
         hp_chi$p.value, hp_fisher$p.value, cramers_v)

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

para_dist_tab <- overlap_meta %>%
    filter(!is.na(district)) %>%
    { table(.$parasite_cluster, .$district) }
para_dist_chi <- suppressWarnings(
    chisq.test(para_dist_tab, simulate.p.value = TRUE, B = 20000)
)
log_line("Parasite cluster x district chi^2 (sim): P = %.2e",
         para_dist_chi$p.value)

# 4.x  Parasite cluster x district contingency + simulated chi-square, written
#      as outputs/11_parasite_by_district_chisq.tsv (the canonical script only
#      logs this). Contingency counts first, then a blank line, then the test
#      summary.
out_path_11 <- file.path(OUTPUT_DIR, "11_parasite_by_district_chisq.tsv")
para_dist_df <- as.data.frame.matrix(para_dist_tab)
para_dist_df <- tibble::rownames_to_column(para_dist_df, "parasite_cluster")
write_tsv(para_dist_df, out_path_11)
cat("\n", file = out_path_11, append = TRUE)
chisq_summary <- tibble(
    test        = "Pearson chi-square with simulated P-value",
    X_squared   = as.numeric(para_dist_chi$statistic),
    B           = 20000,
    p_value_sim = as.numeric(para_dist_chi$p.value),
    n_total     = sum(para_dist_tab),
    n_rows      = nrow(para_dist_tab),
    n_cols      = ncol(para_dist_tab)
)
suppressWarnings(
    write_tsv(chisq_summary, out_path_11, append = TRUE, col_names = TRUE)
)

writeLines(c("figure1_stats_only.R — summary log",
             format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             "",
             summary_log),
           file.path(OUTPUT_DIR, "summary_stats.txt"))

cat("\nAll outputs written to:\n  ",
    normalizePath(OUTPUT_DIR, mustWork = FALSE), "\n", sep = "")
cat("\n---- sessionInfo() ----\n")
print(sessionInfo())
