library(tidyverse)
library(readxl)

# Function to extract sample names and convert sequencing provider names back to original names
# Note: This function uses stringr functions (str_detect, str_extract, str_remove) from tidyverse
convert_sample_names <- function(sample_name) {
    # Vectorized function - handle each element
    sapply(sample_name, function(x) {
        # Extract the sample name from various patterns
        if (stringr::str_detect(x, "^PK_SB_DNA_\\d+_")) {
            # For PK_SB_DNA_XXX_ pattern, extract the PK_SB_DNA_XXX part
            extracted_name <- stringr::str_extract(x, "^PK_SB_DNA_\\d+")
            return(extracted_name)
        } else if (stringr::str_detect(x, "_Pk_mal-96_.*_([A-Z]+\\d+)\\.CEL$")) {
            # For human data with complex sequencing names, extract the final sample ID (e.g., PCM271, QDM1840)
            extracted_name <- stringr::str_extract(x, "([A-Z]+\\d+)\\.CEL$")
            extracted_name <- stringr::str_remove(extracted_name, "\\.CEL$")
            return(extracted_name)
        } else if (stringr::str_detect(x, "^[A-Z]+\\d+")) {
            # For simple sample names like PCM271, QDM1840, etc.
            return(x)
        } else {
            # For other patterns (like ERR numbers), return as is
            return(x)
        }
    }, USE.NAMES = FALSE)
}

# Read in the two admix files
parasite <- read_tsv("admix_clusters.tsv")
human <- read_tsv("map/admix_clusters_k4.tsv")

# Read the sample name mapping file to handle PK_* sequencing provider names
original_metadata <- read_xlsx("PK_Sabah_Sample_naming_indexes.xlsx") %>%
    select(1:3) %>%
    mutate(subjectid = ifelse(str_length(subjectid) == 1, paste0("00", subjectid), # if subjectid length = 1 paste 00
        ifelse(str_length(subjectid) == 2, paste0("0", subjectid), # if not, then if subjectid length = 2 paste 0
        .$subjectid))) %>%
    unite(original_sample, c("group", "subjectid"), sep ="") %>% 
    rename(sequencing_name = sampleid)

# Convert parasite sample names
# For PK_* samples, we need to map them back to their original names using the xlsx file
# For other samples, we need to remove sequencing provider suffixes
parasite_cleaned <- parasite %>%
    mutate(
        sample_clean = case_when(
            # Handle PK_ samples by extracting just the PK_SB_DNA_XXX part
            str_detect(Sample, "^PK_SB_DNA_\\d+") ~ str_extract(Sample, "^PK_SB_DNA_\\d+"),
            # For regular samples, remove sequencing suffixes (anything after _DKDN or _DKDL)
            str_detect(Sample, "_DK(DN|DL)") ~ str_extract(Sample, "^[^_]+"),
            # Otherwise use as is
            TRUE ~ Sample
        )
    ) %>%
    # Join with original metadata to get the original sample names for PK_ samples
    left_join(original_metadata, by = c("sample_clean" = "sequencing_name")) %>%
    # Use original sample name if available, otherwise use the cleaned sample name
    mutate(
        final_sample_name = case_when(
            !is.na(original_sample) ~ original_sample,
            TRUE ~ sample_clean
        )
    ) %>%
    select(Sample, final_sample_name, Sample2, Ancestry, Proportion, Cluster) %>%
    rename(parasite_sample_original = Sample, 
           parasite_sample_name = final_sample_name)

# Convert human sample names
human_cleaned <- human %>%
    mutate(
        sample_clean = convert_sample_names(Sample)
    ) %>%
    select(Sample, sample_clean, Cluster) %>%
    rename(human_sample_original = Sample, 
           human_sample_name = sample_clean, 
           human_cluster = Cluster)

# Find overlapping samples
# Join by the cleaned/converted sample names
overlapping_samples <- parasite_cleaned %>%
    inner_join(human_cleaned, by = c("parasite_sample_name" = "human_sample_name")) %>%
    select(
        parasite_sample_original,
        parasite_sample_name, 
        parasite_cluster = Cluster,
        human_sample_original,
        human_cluster,
        parasite_ancestry = Ancestry,
        parasite_proportion = Proportion,
        sample2 = Sample2
    )

# DEBUG: Let's examine the human sample name extraction more carefully
cat("\n=== DETAILED HUMAN SAMPLE NAME ANALYSIS ===\n")

# Show original human sample names vs extracted names
human_debug <- human %>%
    mutate(sample_clean = convert_sample_names(Sample)) %>%
    select(Sample, sample_clean, Cluster)

cat("Examples of human sample name conversion:\n")
print(head(human_debug, 20))

# Check specifically for samples that might match parasite samples
cat("\nLooking for human samples that might match parasite samples...\n")
sample_parasite_names <- unique(parasite_cleaned$parasite_sample_name)

# Look for any human samples that contain parasite sample patterns
potential_human_matches <- human_debug %>%
    filter(str_detect(Sample, paste(sample_parasite_names[1:20], collapse = "|")))

cat(sprintf("Human samples containing first 20 parasite sample patterns: %d\n", nrow(potential_human_matches)))
if(nrow(potential_human_matches) > 0) {
    print(potential_human_matches)
}

# Let's also manually check some extraction patterns
cat("\nManual pattern testing:\n")
test_samples <- c(
    "5515344484465072025599_Pk_mal-96_C09_WES12141A801_PCM271.CEL",
    "5515344484465072025599_Pk_mal-96_G01_WES12141A841_PCM113.CEL",
    "QEM530_something",
    "PCM271",
    "QDM1840"
)

for(sample in test_samples) {
    extracted <- convert_sample_names(sample)
    cat(sprintf("%s -> %s\n", sample, extracted))
}

# Check if extraction is losing samples
cat(sprintf("\nTotal human samples in original data: %d\n", nrow(human)))
cat(sprintf("Total human samples after cleaning: %d\n", nrow(human_cleaned)))

# Let's do a more detailed comparison of specific samples
cat("\n=== DETAILED SAMPLE COMPARISON ===\n")

# Get samples by prefix for both datasets
get_samples_by_prefix <- function(sample_names, prefix) {
    samples <- sample_names[str_detect(sample_names, paste0("^", prefix))]
    return(sort(samples))
}

# Compare samples by prefix
prefixes <- c("QEM", "QDM", "PCM", "KK", "MK")
for(prefix in prefixes) {
    cat(sprintf("\n--- %s SAMPLES ---\n", prefix))
    
    parasite_samples <- get_samples_by_prefix(parasite_cleaned$parasite_sample_name, prefix)
    human_samples <- get_samples_by_prefix(human_cleaned$human_sample_name, prefix)
    
    cat(sprintf("Parasite %s samples (%d): ", prefix, length(parasite_samples)))
    if(length(parasite_samples) > 0) {
        cat(paste(head(parasite_samples, 10), collapse = ", "))
        if(length(parasite_samples) > 10) cat("...")
        cat("\n")
    }
    
    cat(sprintf("Human %s samples (%d): ", prefix, length(human_samples)))
    if(length(human_samples) > 0) {
        cat(paste(head(human_samples, 10), collapse = ", "))
        if(length(human_samples) > 10) cat("...")
        cat("\n")
    }
    
    # Find exact matches
    exact_matches <- intersect(parasite_samples, human_samples)
    cat(sprintf("Exact matches (%d): ", length(exact_matches)))
    if(length(exact_matches) > 0) {
        cat(paste(head(exact_matches, 10), collapse = ", "))
        if(length(exact_matches) > 10) cat("...")
    }
    cat("\n")
}

# Also check if there are any pattern differences (like leading zeros)
cat("\n=== CHECKING FOR LEADING ZERO ISSUES ===\n")
# Let's see if any samples might be missing leading zeros or have different numbering
parasite_numbers <- parasite_cleaned$parasite_sample_name %>%
    str_extract("\\d+$") %>%
    na.omit() %>%
    as.numeric() %>%
    sort()

human_numbers <- human_cleaned$human_sample_name %>%
    str_extract("\\d+$") %>%
    na.omit() %>%
    as.numeric() %>%
    sort()

cat(sprintf("Parasite sample number range: %d to %d\n", min(parasite_numbers, na.rm=TRUE), max(parasite_numbers, na.rm=TRUE)))
cat(sprintf("Human sample number range: %d to %d\n", min(human_numbers, na.rm=TRUE), max(human_numbers, na.rm=TRUE)))

# Check overlap in number ranges
number_overlap <- intersect(parasite_numbers, human_numbers)
cat(sprintf("Overlapping numbers: %d\n", length(number_overlap)))
cat("First 20 overlapping numbers:", paste(head(number_overlap, 20), collapse = ", "), "\n")

# Look at sample names in both datasets
cat("First 10 parasite sample names:\n")
print(head(parasite_cleaned$parasite_sample_name, 10))
cat("\nFirst 10 human sample names:\n") 
print(head(human_cleaned$human_sample_name, 10))

# Look specifically at PK_ samples and their conversion
pk_samples <- parasite_cleaned %>% filter(str_detect(parasite_sample_original, "^PK_"))
cat(sprintf("\nPK_ samples found: %d\n", nrow(pk_samples)))
cat("Examples of PK_ sample conversion:\n")
print(pk_samples %>% select(parasite_sample_original, parasite_sample_name) %>% head(10))

# Look at original metadata structure
cat("\nOriginal metadata sample names structure:\n")
print(head(original_metadata, 10))

# Check for exact matches in both datasets
unique_parasite_names <- unique(parasite_cleaned$parasite_sample_name)
unique_human_names <- unique(human_cleaned$human_sample_name)

cat(sprintf("\nUnique parasite sample names: %d\n", length(unique_parasite_names)))
cat(sprintf("Unique human sample names: %d\n", length(unique_human_names)))

# Check for potential matches with case differences or formatting issues
potential_matches <- intersect(toupper(unique_parasite_names), toupper(unique_human_names))
cat(sprintf("Potential matches (case-insensitive): %d\n", length(potential_matches)))

# Check for matches with underscores vs no underscores
parasite_no_underscore <- str_replace_all(unique_parasite_names, "_", "")
human_no_underscore <- str_replace_all(unique_human_names, "_", "")
matches_no_underscore <- intersect(parasite_no_underscore, human_no_underscore)
cat(sprintf("Matches without underscores: %d\n", length(matches_no_underscore)))

# Check for matches with dashes vs underscores
parasite_dash_to_underscore <- str_replace_all(unique_parasite_names, "-", "_")
human_dash_to_underscore <- str_replace_all(unique_human_names, "-", "_")
matches_dash_underscore <- intersect(parasite_dash_to_underscore, human_dash_to_underscore)
cat(sprintf("Matches converting dashes to underscores: %d\n", length(matches_dash_underscore)))

cat("\n=== CURRENT OVERLAP ANALYSIS ===\n")
# Summary of the overlap
cat("Summary of sample overlap analysis:\n")
cat("Total parasite samples:", nrow(parasite_cleaned), "\n")
cat("Total human samples:", nrow(human_cleaned), "\n") 
cat("Overlapping samples:", nrow(overlapping_samples), "\n")
cat("Overlap percentage (parasite):", round(nrow(overlapping_samples)/nrow(parasite_cleaned)*100, 2), "%\n")
cat("Overlap percentage (human):", round(nrow(overlapping_samples)/nrow(human_cleaned)*100, 2), "%\n")

# Show some examples of the overlap
cat("\nFirst few overlapping samples:\n")
print(head(overlapping_samples, 10))

# Summary by cluster
cat("\nCluster distribution in overlapping samples:\n")
cluster_summary <- overlapping_samples %>%
    count(parasite_cluster, human_cluster) %>%
    arrange(desc(n))
print(cluster_summary)

# Save the results
write_tsv(overlapping_samples, "overlapping_samples.tsv")
write_tsv(cluster_summary, "cluster_overlap_summary.tsv")