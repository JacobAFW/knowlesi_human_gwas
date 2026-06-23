#!/usr/bin/env Rscript
#
# Merge cs-QTL host + parasite annotations into the leads tables.
# ----------------------------------------------------------------
# Host annotation source: bcftools view + grep on recommended_annotated.vcf.gz.
#   VCF column 3 contains Axiom probe IDs (AX-...), NOT rsIDs.
#   The rsID is in the INFO field as RSID=...
#   Gene annotation is in the custom INFO field `associated_gene` formatted as:
#     <feature_id> // <location> // <distance_bp> // <strand> // <gene_symbol> // <gene_id> // <description>
#   with multiple transcript annotations separated by " /// ".
#
# Parasite annotation source: csqtl_parasite_genes.tsv from annotate_csqtl_parasite.R.
#
# Inputs (all in OUT_DIR by default):
#   csqtl_host_annotation.txt        — bcftools view + grep output
#   csqtl_parasite_genes.tsv         — closest-gene-per-parasite-SNP
#   $CSQTL_DIR_A/host_anchored_sig_clumped_leads.tsv
#   $CSQTL_DIR_B/parasite_anchored_sig_clumped_leads.tsv
#
# Outputs (in OUT_DIR):
#   host_anchored_sig_clumped_leads_annotated.tsv
#   parasite_anchored_sig_clumped_leads_annotated.tsv
#   csqtl_top_hits_annotated.tsv

suppressPackageStartupMessages({
  library(tidyverse)
})

# ---- Paths -----------------------------------------------------------------
CSQTL_DIR_A <- Sys.getenv(
  "CSQTL_DIR_A",
  unset = "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl/host_anchored"
)
CSQTL_DIR_B <- Sys.getenv(
  "CSQTL_DIR_B",
  unset = "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl/parasite_anchored"
)
OUT_DIR <- Sys.getenv(
  "OUT_DIR",
  unset = "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl"
)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

host_anno_file <- file.path(OUT_DIR, "csqtl_host_annotation.txt")
para_anno_file <- file.path(OUT_DIR, "csqtl_parasite_genes.tsv")
stopifnot("Host annotation file missing"      = file.exists(host_anno_file))
stopifnot("Parasite annotation file missing"  = file.exists(para_anno_file))

# ---- Parser for the Axiom annotation VCF's INFO field ---------------------
# Pull RSID, extended_rsid, biomedical, annotation_notes, and the best
# associated_gene record (closest distance, or within-gene if applicable).
parse_associated_gene <- function(ag) {
  if (is.na(ag) || ag == "NA" || ag == "" || ag == "---") {
    return(list(host_gene = NA_character_,
                host_consequence = NA_character_,
                host_distance_bp = NA_integer_))
  }
  transcripts <- str_split(ag, " /// ", simplify = FALSE)[[1]]
  parsed <- map_dfr(transcripts, function(t) {
    parts <- str_split(t, " // ", simplify = FALSE)[[1]]
    if (length(parts) < 7) {
      return(tibble(distance = NA_integer_, location = NA_character_,
                    gene = NA_character_))
    }
    dist_raw <- parts[3]
    dist <- suppressWarnings(as.integer(dist_raw))
    if (is.na(dist) && str_detect(dist_raw, "^---$|^$|^NA$")) dist <- NA_integer_
    tibble(distance = dist,
           location = parts[2],
           gene     = parts[5])
  })

  # Prefer within-gene annotations (CDS or intragenic regulatory)
  intragenic_keys <- "synonymous|missense|nonsense|stop|exon|intron|UTR|splice|coding|frameshift"
  intragenic <- parsed %>%
    filter(!is.na(location), str_detect(str_to_lower(location), intragenic_keys))
  if (nrow(intragenic) > 0) {
    best <- intragenic %>% slice(1)
    return(list(host_gene = best$gene,
                host_consequence = best$location,
                host_distance_bp = 0L))
  }

  # Else: closest flanking annotation (smallest distance)
  flanking <- parsed %>% filter(!is.na(distance))
  if (nrow(flanking) == 0) {
    return(list(host_gene = NA_character_, host_consequence = NA_character_,
                host_distance_bp = NA_integer_))
  }
  best <- flanking %>% slice_min(distance, n = 1, with_ties = FALSE)
  list(host_gene = best$gene,
       host_consequence = best$location,
       host_distance_bp = as.integer(best$distance))
}

# ---- Load + parse host annotation VCF -------------------------------------
host_vcf <- read_tsv(host_anno_file, comment = "##", col_names = FALSE,
                     show_col_types = FALSE,
                     col_types = cols(.default = "c"))
colnames(host_vcf)[1:8] <- c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
host_vcf <- host_vcf %>% select(CHROM, POS, axiom_id = ID, INFO)

cat(sprintf("Annotation VCF lines: %d\n", nrow(host_vcf)))

extract_info <- function(info, key) {
  m <- str_match(info, paste0("(?:^|;)", key, "=([^;]+)"))[, 2]
  ifelse(is.na(m) | m == "NA" | m == "---", NA_character_, m)
}

host_ann_parsed <- host_vcf %>%
  mutate(
    rsid              = extract_info(INFO, "RSID"),
    extended_rsid     = extract_info(INFO, "extended_rsid"),
    biomedical        = extract_info(INFO, "biomedical"),
    annotation_notes  = extract_info(INFO, "annotation_notes"),
    associated_gene   = extract_info(INFO, "associated_gene")
  )

# Apply the associated_gene parser row-by-row
ag_parsed <- map_dfr(host_ann_parsed$associated_gene, parse_associated_gene)
host_ann <- host_ann_parsed %>%
  bind_cols(ag_parsed) %>%
  select(axiom_id, rsid, extended_rsid, host_gene, host_consequence,
         host_distance_bp, biomedical, annotation_notes)

cat(sprintf("Parsed annotations: %d with rsid, %d with gene call, %d biomedical-flagged\n",
            sum(!is.na(host_ann$rsid)),
            sum(!is.na(host_ann$host_gene)),
            sum(!is.na(host_ann$biomedical) & host_ann$biomedical != "NA")))

# Build a long lookup table — one row per (host_id_token, gene_info) where
# host_id_token can be rsid OR extended_rsid (some variants only have one).
host_lookup <- bind_rows(
  host_ann %>% filter(!is.na(rsid)) %>%
    transmute(host_id = rsid,
              host_gene, host_consequence, host_distance_bp,
              host_biomedical = biomedical, host_annotation_notes = annotation_notes),
  host_ann %>% filter(!is.na(extended_rsid), extended_rsid != rsid | is.na(rsid)) %>%
    transmute(host_id = extended_rsid,
              host_gene, host_consequence, host_distance_bp,
              host_biomedical = biomedical, host_annotation_notes = annotation_notes)
) %>%
  distinct(host_id, .keep_all = TRUE)

cat(sprintf("Host lookup table:   %d unique IDs\n", nrow(host_lookup)))

# ---- Load parasite gene annotations ---------------------------------------
para_genes <- read_tsv(para_anno_file, show_col_types = FALSE) %>%
  transmute(parasite_id = parasite_id,
            parasite_chr = chr_int, parasite_bp = bp,
            parasite_gene = gene_id,
            parasite_product = product,          # URL-decoded functional annotation from Icor GFF polypeptide records
            parasite_distance_bp = distance_bp,
            parasite_consequence_class = consequence_class)

cat(sprintf("Parasite gene annotations: %d entries\n", nrow(para_genes)))

# ---- Annotate Scan A leads ------------------------------------------------
scan_a <- read_tsv(file.path(CSQTL_DIR_A, "host_anchored_sig_clumped_leads.tsv"),
                   show_col_types = FALSE)

scan_a_annotated <- scan_a %>%
  mutate(host_anchor_id = str_remove(anchor, "_[ACGT]$")) %>%
  left_join(
    host_lookup %>% rename(host_anchor_id = host_id,
                           host_anchor_gene = host_gene,
                           host_anchor_consequence = host_consequence,
                           host_anchor_distance_bp = host_distance_bp,
                           host_anchor_biomedical = host_biomedical,
                           host_anchor_notes = host_annotation_notes),
    by = "host_anchor_id"
  ) %>%
  left_join(
    para_genes %>% rename(SNP = parasite_id,
                          parasite_hit_gene = parasite_gene,
                          parasite_hit_product = parasite_product,
                          parasite_hit_distance_bp = parasite_distance_bp,
                          parasite_hit_consequence_class = parasite_consequence_class),
    by = "SNP"
  )

out_a <- file.path(OUT_DIR, "host_anchored_sig_clumped_leads_annotated.tsv")
write_tsv(scan_a_annotated, out_a)
cat(sprintf("Wrote: %s  (%d rows)\n", out_a, nrow(scan_a_annotated)))

# ---- Annotate Scan B leads ------------------------------------------------
scan_b <- read_tsv(file.path(CSQTL_DIR_B, "parasite_anchored_sig_clumped_leads.tsv"),
                   show_col_types = FALSE)

scan_b_annotated <- scan_b %>%
  left_join(
    host_lookup %>% rename(SNP = host_id,
                           host_hit_gene = host_gene,
                           host_hit_consequence = host_consequence,
                           host_hit_distance_bp = host_distance_bp,
                           host_hit_biomedical = host_biomedical,
                           host_hit_notes = host_annotation_notes),
    by = "SNP"
  ) %>%
  left_join(
    para_genes %>% rename(anchor = parasite_id,
                          parasite_anchor_gene = parasite_gene,
                          parasite_anchor_product = parasite_product,
                          parasite_anchor_distance_bp = parasite_distance_bp,
                          parasite_anchor_consequence_class = parasite_consequence_class),
    by = "anchor"
  )

out_b <- file.path(OUT_DIR, "parasite_anchored_sig_clumped_leads_annotated.tsv")
write_tsv(scan_b_annotated, out_b)
cat(sprintf("Wrote: %s  (%d rows)\n", out_b, nrow(scan_b_annotated)))

# ---- Top hits table (scan-wide passing) -----------------------------------
sw_a <- scan_a_annotated %>%
  filter(passes_scan_wide) %>%
  transmute(scan = "host_anchored",
            host_id = host_anchor_id, host_gene = host_anchor_gene,
            host_consequence = host_anchor_consequence,
            host_biomedical = host_anchor_biomedical,
            parasite_id = SNP,
            parasite_chr = Chr, parasite_bp = ChrPos,
            parasite_gene = parasite_hit_gene,
            parasite_product = parasite_hit_product,
            parasite_consequence_class = parasite_hit_consequence_class,
            p_value = PValue, beta = SnpWeight,
            passes_scan_wide = passes_scan_wide)

sw_b <- scan_b_annotated %>%
  filter(passes_scan_wide) %>%
  transmute(scan = "parasite_anchored",
            host_id = SNP, host_gene = host_hit_gene,
            host_consequence = host_hit_consequence,
            host_biomedical = host_hit_biomedical,
            parasite_id = anchor,
            parasite_chr = NA_integer_,
            parasite_bp = NA_integer_,
            parasite_gene = parasite_anchor_gene,
            parasite_product = parasite_anchor_product,
            parasite_consequence_class = parasite_anchor_consequence_class,
            p_value = PValue, beta = SnpWeight,
            passes_scan_wide = passes_scan_wide)

top_hits <- bind_rows(sw_a, sw_b) %>% arrange(p_value)
out_top <- file.path(OUT_DIR, "csqtl_top_hits_annotated.tsv")
write_tsv(top_hits, out_top)
cat(sprintf("Wrote: %s  (%d rows: scan-wide-passing hits from both scans)\n",
            out_top, nrow(top_hits)))

# ---- Summary --------------------------------------------------------------
cat("\n--- Annotation summary ---\n")
cat(sprintf("Scan A host anchors annotated:    %d / %d (%.0f%%)\n",
            sum(!is.na(scan_a_annotated$host_anchor_gene)), nrow(scan_a_annotated),
            100 * mean(!is.na(scan_a_annotated$host_anchor_gene))))
cat(sprintf("Scan A parasite hits annotated:   %d / %d (%.0f%%)\n",
            sum(!is.na(scan_a_annotated$parasite_hit_gene)), nrow(scan_a_annotated),
            100 * mean(!is.na(scan_a_annotated$parasite_hit_gene))))
cat(sprintf("Scan B parasite anchors annotated: %d / %d (%.0f%%)\n",
            sum(!is.na(scan_b_annotated$parasite_anchor_gene)), nrow(scan_b_annotated),
            100 * mean(!is.na(scan_b_annotated$parasite_anchor_gene))))
cat(sprintf("Scan B host hits annotated:        %d / %d (%.0f%%)\n",
            sum(!is.na(scan_b_annotated$host_hit_gene)), nrow(scan_b_annotated),
            100 * mean(!is.na(scan_b_annotated$host_hit_gene))))

cat("\nTop 10 scan-wide-passing hits across both scans (with parasite gene function):\n")
top_hits %>%
  slice_head(n = 10) %>%
  transmute(scan = str_remove(scan, "_anchored"),
            host_id, host_gene,
            parasite_gene,
            parasite_product = str_trunc(replace_na(parasite_product, "—"), 50),
            p = sprintf("%.2e", p_value),
            beta = sprintf("%+.3f", beta)) %>%
  print(width = Inf)
