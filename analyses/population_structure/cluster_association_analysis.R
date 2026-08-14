library(tidyverse)
library(broom)

# Load the overlapping samples data we generated
overlapping_samples <- read_tsv("overlapping_samples.tsv")

# Also load additional metadata if available to include geographic and demographic variables
# Based on what I saw in figure1_maps.r, let's try to load the extended metadata
if(file.exists("map/gwas_metadata_extended.tsv")) {
    meta_extended <- read_tsv("map/gwas_metadata_extended.tsv") %>%
        janitor::clean_names()
} else {
    cat("Extended metadata file not found, proceeding with basic analysis\n")
    meta_extended <- NULL
}

cat("=== PARASITE vs HUMAN CLUSTER ASSOCIATION ANALYSIS ===\n\n")

# =============================================================================
# 1. BASIC ASSOCIATION TESTING: Parasite vs Human Clusters
# =============================================================================

cat("1. BASIC ASSOCIATION TESTS\n")
cat("---------------------------\n")

# Create contingency table
contingency_table <- table(overlapping_samples$parasite_cluster, 
                          overlapping_samples$human_cluster)
cat("Contingency Table (Raw Counts):\n")
print(contingency_table)
cat("\n")

# Create proportion table
prop_table_row <- prop.table(contingency_table, margin = 1) # Row proportions (within parasite cluster)
prop_table_col <- prop.table(contingency_table, margin = 2) # Column proportions (within human cluster)

cat("Proportion Table (Row %)- Within each Parasite cluster:\n")
print(round(prop_table_row * 100, 1))
cat("\n")

cat("Proportion Table (Col %) - Within each Human cluster:\n") 
print(round(prop_table_col * 100, 1))
cat("\n")

# Save tables as CSV files
write.csv(contingency_table, "contingency_table_human_parasite_clusters.csv", row.names = TRUE)
write.csv(round(prop_table_row * 100, 1), "proportion_table_by_parasite_cluster.csv", row.names = TRUE)
write.csv(round(prop_table_col * 100, 1), "proportion_table_by_human_cluster.csv", row.names = TRUE)

# Chi-square test of independence
chi_test <- chisq.test(contingency_table)
cat("Chi-square Test of Independence:\n")
cat(sprintf("Chi-square = %.3f, df = %d, p-value = %.6f\n", 
            chi_test$statistic, chi_test$parameter, chi_test$p.value))

# Effect size (Cramer's V)
cramers_v <- sqrt(chi_test$statistic / (sum(contingency_table) * (min(dim(contingency_table)) - 1)))
cat(sprintf("Cramer's V (effect size) = %.3f\n\n", cramers_v))

# Fisher's exact test (more conservative, doesn't assume large sample sizes)
if(min(contingency_table) >= 5) {
    cat("All cells have ≥5 counts, Chi-square is appropriate\n")
} else {
    cat("Some cells have <5 counts, using Fisher's exact test:\n")
    fisher_test <- fisher.test(contingency_table, simulate.p.value = TRUE)
    cat(sprintf("Fisher's exact test p-value = %.6f\n", fisher_test$p.value))
}
cat("\n")

# =============================================================================
# 2. DETAILED PAIRWISE COMPARISONS 
# =============================================================================

cat("2. PAIRWISE CLUSTER COMPARISONS\n")
cat("--------------------------------\n")

# Function to perform pairwise comparisons between specific clusters
pairwise_cluster_test <- function(data, cluster1, cluster2, test_type = "fisher") {
    subset_data <- data %>%
        filter(parasite_cluster %in% cluster1, human_cluster %in% cluster2)
    
    if(nrow(subset_data) < 5) {
        return(list(n = nrow(subset_data), p_value = NA, test = "insufficient_data"))
    }
    
    tab <- table(subset_data$parasite_cluster, subset_data$human_cluster)
    
    if(test_type == "fisher") {
        test_result <- fisher.test(tab, simulate.p.value = TRUE)
        return(list(n = nrow(subset_data), p_value = test_result$p.value, 
                   test = "fisher", table = tab))
    } else {
        test_result <- chisq.test(tab)
        return(list(n = nrow(subset_data), p_value = test_result$p.value, 
                   test = "chisq", table = tab))
    }
}

# Key comparisons of interest
cat("Key pairwise comparisons:\n")

# Mf vs Mn (parasite) across all human clusters
mf_vs_mn <- overlapping_samples %>%
    filter(parasite_cluster %in% c("Mf", "Mn")) %>%
    group_by(human_cluster) %>%
    summarise(
        n_total = n(),
        n_mf = sum(parasite_cluster == "Mf"),
        n_mn = sum(parasite_cluster == "Mn"),
        prop_mf = n_mf / n_total,
        .groups = "drop"
    )

print(mf_vs_mn)

# Test Mf vs Mn preference for specific human clusters
for(k_cluster in unique(overlapping_samples$human_cluster)) {
    subset_data <- overlapping_samples %>%
        filter(human_cluster == k_cluster, parasite_cluster %in% c("Mf", "Mn"))
    
    if(nrow(subset_data) >= 10) {  # Only test if we have sufficient data
        tab <- table(subset_data$parasite_cluster)
        if(length(tab) == 2) {  # Both Mf and Mn present
            prop_test <- prop.test(tab["Mf"], sum(tab))
            cat(sprintf("%s: %d Mf, %d Mn, prop.test p = %.4f\n", 
                       k_cluster, tab["Mf"], tab["Mn"], prop_test$p.value))
        }
    }
}
cat("\n")

# =============================================================================
# 3. ASSOCIATION STRENGTH AND ODDS RATIOS
# =============================================================================

cat("3. ODDS RATIOS AND ASSOCIATION STRENGTH\n")
cat("----------------------------------------\n")

# Calculate odds ratios for each parasite-human cluster combination
or_results <- expand_grid(
    parasite_cluster = unique(overlapping_samples$parasite_cluster),
    human_cluster = unique(overlapping_samples$human_cluster)
) %>%
    mutate(
        odds_ratio = map2_dbl(parasite_cluster, human_cluster, function(pc, hc) {
            # Create 2x2 table: target combination vs all others
            target_yes <- sum(overlapping_samples$parasite_cluster == pc & 
                             overlapping_samples$human_cluster == hc)
            target_no <- sum(overlapping_samples$parasite_cluster == pc & 
                            overlapping_samples$human_cluster != hc)
            other_yes <- sum(overlapping_samples$parasite_cluster != pc & 
                            overlapping_samples$human_cluster == hc)
            other_no <- sum(overlapping_samples$parasite_cluster != pc & 
                           overlapping_samples$human_cluster != hc)
            
            # Calculate OR (with continuity correction if needed)
            if(any(c(target_yes, target_no, other_yes, other_no) == 0)) {
                # Add 0.5 to all cells if any are 0
                or <- ((target_yes + 0.5) * (other_no + 0.5)) / 
                      ((target_no + 0.5) * (other_yes + 0.5))
            } else {
                or <- (target_yes * other_no) / (target_no * other_yes)
            }
            return(or)
        }),
        log_or = log(odds_ratio),
        n_observed = map2_dbl(parasite_cluster, human_cluster, function(pc, hc) {
            sum(overlapping_samples$parasite_cluster == pc & 
                overlapping_samples$human_cluster == hc)
        })
    ) %>%
    arrange(desc(abs(log_or)))

print(or_results)

# =============================================================================
# 4. INCLUDE GEOGRAPHIC AND DEMOGRAPHIC VARIABLES
# =============================================================================

cat("\n4. ASSOCIATION ANALYSIS WITH GEOGRAPHIC/DEMOGRAPHIC VARIABLES\n")
cat("--------------------------------------------------------------\n")

if(!is.null(meta_extended)) {
    # Join with extended metadata
    enriched_data <- overlapping_samples %>%
        left_join(meta_extended, by = c("parasite_sample_name" = "sample"))
    
    cat("Variables available in extended metadata:\n")
    cat(paste(names(enriched_data), collapse = ", "), "\n\n")
    
    # Test if geographic variables confound the cluster associations
    if("district" %in% names(enriched_data)) {
        cat("Testing association with district:\n")
        
        # Remove samples with missing district data
        district_data <- enriched_data %>% filter(!is.na(district))
        
        if(nrow(district_data) > 0) {
            # Three-way table: parasite cluster x human cluster x district
            district_table <- table(district_data$parasite_cluster, 
                                   district_data$human_cluster, 
                                   district_data$district)
            
            # Mantel-Haenszel test (tests association between parasite and human clusters
            # controlling for district)
            if(length(dim(district_table)) == 3 && all(dim(district_table) > 1)) {
                # Check if we have sufficient data in each stratum
                stratum_sizes <- apply(district_table, 3, sum)
                if(all(stratum_sizes > 5) && length(stratum_sizes) > 1) {
                    tryCatch({
                        mh_test <- mantelhaen.test(district_table)
                        cat(sprintf("Mantel-Haenszel test (controlling for district):\n"))
                        cat(sprintf("Chi-square = %.3f, p-value = %.6f\n", 
                                   mh_test$statistic, mh_test$p.value))
                        cat(sprintf("Common odds ratio = %.3f (95%% CI: %.3f - %.3f)\n\n",
                                   mh_test$estimate, mh_test$conf.int[1], mh_test$conf.int[2]))
                    }, error = function(e) {
                        cat("Cannot perform Mantel-Haenszel test due to sparse data\n")
                    })
                } else {
                    cat("Insufficient data for Mantel-Haenszel test (small stratum sizes)\n")
                }
            }
            
            # Show district distribution
            cat("District distribution by cluster combinations:\n")
            district_summary <- district_data %>%
                count(parasite_cluster, human_cluster, district) %>%
                group_by(parasite_cluster, human_cluster) %>%
                mutate(prop = n / sum(n)) %>%
                ungroup() %>%
                arrange(parasite_cluster, human_cluster, desc(n))
            print(district_summary)
        }
    }
    
    # Test other demographic variables if available
    demographic_vars <- c("age", "sex", "ethnicity", "village")
    available_vars <- intersect(demographic_vars, names(enriched_data))
    
    if(length(available_vars) > 0) {
        cat(sprintf("\nTesting associations with available demographic variables: %s\n", 
                   paste(available_vars, collapse = ", ")))
        
        for(var in available_vars) {
            clean_data <- enriched_data %>% 
                filter(!is.na(.data[[var]]))
            
            if(nrow(clean_data) > 20) {  # Sufficient data for testing
                cat(sprintf("\n%s associations:\n", str_to_title(var)))
                
                # Test association between parasite cluster and demographic variable
                if(is.numeric(clean_data[[var]])) {
                    # Continuous variable - use ANOVA
                    anova_result <- aov(as.formula(paste(var, "~ parasite_cluster")), 
                                      data = clean_data)
                    anova_summary <- summary(anova_result)
                    cat(sprintf("Parasite cluster ~ %s: F = %.3f, p = %.4f\n",
                               var, anova_summary[[1]][["F value"]][1], 
                               anova_summary[[1]][["Pr(>F)"]][1]))
                } else {
                    # Categorical variable - use chi-square
                    var_table <- table(clean_data$parasite_cluster, clean_data[[var]])
                    if(min(var_table) >= 5) {
                        chi_result <- chisq.test(var_table)
                        cat(sprintf("Parasite cluster ~ %s: Chi-sq = %.3f, p = %.4f\n",
                                   var, chi_result$statistic, chi_result$p.value))
                    }
                }
                
                # Test association between human cluster and demographic variable
                if(is.numeric(clean_data[[var]])) {
                    anova_result <- aov(as.formula(paste(var, "~ human_cluster")), 
                                      data = clean_data)
                    anova_summary <- summary(anova_result)
                    cat(sprintf("Human cluster ~ %s: F = %.3f, p = %.4f\n",
                               var, anova_summary[[1]][["F value"]][1], 
                               anova_summary[[1]][["Pr(>F)"]][1]))
                } else {
                    var_table <- table(clean_data$human_cluster, clean_data[[var]])
                    if(min(var_table) >= 5) {
                        chi_result <- chisq.test(var_table)
                        cat(sprintf("Human cluster ~ %s: Chi-sq = %.3f, p = %.4f\n",
                                   var, chi_result$statistic, chi_result$p.value))
                    }
                }
            }
        }
    }
} else {
    cat("Extended metadata not available - focusing on cluster associations only\n")
}

# =============================================================================
# 4.5. CONFOUNDING ANALYSIS: parasite_cluster ~ human_cluster + district
# =============================================================================

if(!is.null(meta_extended)) {
    cat("\n4.5. CONFOUNDING ANALYSIS WITH DISTRICT\n")
    cat("----------------------------------------\n")
    
    # Create dataset for logistic regression with district
    model_data_confound <- enriched_data %>%
        filter(!is.na(district), !is.na(parasite_cluster), !is.na(human_cluster)) %>%
        mutate(
            # Create binary outcome for parasite cluster (if exactly 2 clusters)
            parasite_binary = case_when(
                parasite_cluster == "Mf" ~ 1,
                parasite_cluster == "Mn" ~ 0,
                TRUE ~ NA_real_
            ),
            human_cluster = factor(human_cluster),
            district = factor(district)
        ) %>%
        filter(!is.na(parasite_binary))
    
    if(nrow(model_data_confound) > 20) {
        cat(sprintf("Sample size for confounding analysis: %d\n", nrow(model_data_confound)))
        cat("Districts included:", paste(unique(model_data_confound$district), collapse = ", "), "\n")
        cat("Human clusters included:", paste(levels(model_data_confound$human_cluster), collapse = ", "), "\n\n")
        
        # Model 1: Without district (baseline)
        model_no_district <- glm(parasite_binary ~ human_cluster, 
                               data = model_data_confound, family = binomial)
        
        # Model 2: With district as covariate  
        model_with_district <- glm(parasite_binary ~ human_cluster + district, 
                                 data = model_data_confound, family = binomial)
        
        cat("Model WITHOUT district adjustment:\n")
        model1_summary <- summary(model_no_district)
        print(model1_summary)
        
        cat("\nModel WITH district adjustment:\n")  
        model2_summary <- summary(model_with_district)
        print(model2_summary)
        
        # Compare models using likelihood ratio test
        lrt <- anova(model_no_district, model_with_district, test = "Chisq")
        cat("\nLikelihood Ratio Test (does adding district improve the model?):\n")
        print(lrt)
        
        # Extract and compare coefficients
        coef_no_district <- broom::tidy(model_no_district, conf.int = TRUE, exponentiate = TRUE) %>%
            mutate(model = "No District") %>%
            filter(str_detect(term, "human_cluster"))
        
        coef_with_district <- broom::tidy(model_with_district, conf.int = TRUE, exponentiate = TRUE) %>%
            mutate(model = "With District") %>%
            filter(str_detect(term, "human_cluster"))
        
        comparison_table <- bind_rows(coef_no_district, coef_with_district) %>%
            select(model, term, estimate, conf.low, conf.high, p.value) %>%
            arrange(term, model)
        
        cat("\nComparison of Human Cluster Effects (Odds Ratios):\n")
        print(comparison_table)
        
        # Calculate percentage change in estimates
        if(nrow(coef_no_district) == nrow(coef_with_district)) {
            pct_changes <- ((coef_with_district$estimate - coef_no_district$estimate) / coef_no_district$estimate) * 100
            
            cat("\nPercentage change in odds ratios after district adjustment:\n")
            for(i in seq_along(pct_changes)) {
                cat(sprintf("%s: %.1f%% change\n", 
                           coef_no_district$term[i], pct_changes[i]))
            }
            
            # Interpretation
            cat("\nInterpretation:\n")
            if(any(abs(pct_changes) > 20)) {
                cat("*** SUBSTANTIAL CONFOUNDING DETECTED (>20% change in estimates) ***\n")
                cat("District appears to confound the human cluster - parasite association\n")
            } else if(any(abs(pct_changes) > 10)) {
                cat("** Moderate confounding detected (10-20% change in estimates) **\n")
                cat("District has some influence on the association\n")
            } else {
                cat("* Minimal confounding detected (<10% change in estimates) *\n")  
                cat("The human cluster - parasite association appears robust to district adjustment\n")
            }
        }
        
        # Save results
        write_csv(comparison_table, "confounding_analysis_results.csv")
        
    } else {
        cat("Insufficient data for confounding analysis\n")
    }
}

# =============================================================================
# 5. LOGISTIC REGRESSION MODELS  
# =============================================================================

cat("\n5. LOGISTIC REGRESSION MODELS\n")
cat("------------------------------\n")

# Model 1: Predict parasite cluster from human cluster
if(length(unique(overlapping_samples$parasite_cluster)) == 2) {
    # Binary outcome - can use logistic regression
    para_clusters <- unique(overlapping_samples$parasite_cluster)
    
    model_data <- overlapping_samples %>%
        filter(parasite_cluster %in% para_clusters) %>%
        mutate(
            parasite_binary = as.numeric(parasite_cluster == para_clusters[1]),
            human_cluster = factor(human_cluster)
        )
    
    model1 <- glm(parasite_binary ~ human_cluster, data = model_data, family = binomial)
    cat("Model 1: Predict parasite cluster from human cluster\n")
    print(summary(model1))
    
    # Calculate predicted probabilities and confidence intervals
    model1_results <- broom::tidy(model1, conf.int = TRUE, exponentiate = TRUE)
    cat("\nOdds ratios with 95% confidence intervals:\n")
    print(model1_results)
}

# Model 2: Predict human cluster from parasite cluster (multinomial if >2 human clusters)
human_clusters <- unique(overlapping_samples$human_cluster)
if(length(human_clusters) == 2) {
    model_data2 <- overlapping_samples %>%
        mutate(
            human_binary = as.numeric(human_cluster == human_clusters[1]),
            parasite_cluster = factor(parasite_cluster)
        )
    
    model2 <- glm(human_binary ~ parasite_cluster, data = model_data2, family = binomial)
    cat("\nModel 2: Predict human cluster from parasite cluster\n")
    print(summary(model2))
}

# =============================================================================
# 6. SAVE RESULTS
# =============================================================================

# Save detailed results
association_results <- list(
    contingency_table = contingency_table,
    chi_square = chi_test,
    cramers_v = cramers_v,
    odds_ratios = or_results,
    sample_size = nrow(overlapping_samples)
)

# Save as structured output
write_tsv(or_results, "parasite_human_cluster_odds_ratios.tsv")

cat("\n=== SUMMARY ===\n")
cat(sprintf("Total overlapping samples analyzed: %d\n", nrow(overlapping_samples)))
cat(sprintf("Chi-square test p-value: %.6f\n", chi_test$p.value))
cat(sprintf("Effect size (Cramer's V): %.3f\n", cramers_v))
cat("Interpretation of Cramer's V: 0.1=small, 0.3=medium, 0.5=large effect\n")

if(chi_test$p.value < 0.05) {
    cat("\n*** SIGNIFICANT ASSOCIATION between parasite and human clusters detected! ***\n")
} else {
    cat("\n--- No significant association between parasite and human clusters ---\n")
}
