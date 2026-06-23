#!/usr/bin/env Rscript
#
# Annotate cs-QTL parasite SNPs via the Icor strain_A1_H.1 GFF3.
# ---------------------------------------------------------------
# Mirror of the parasite annotation in fastLMM_updated_framework.Rmd
# ("Annotate variants" + nearest-gene block):
#   - Pass 1 over the GFF: extract `gene` records → gene_id + chr/start/end
#   - Pass 2 over the GFF: extract `polypeptide` records → Derives_from + product
#   - Join on gene_id (strip trailing `.1` from Derives_from)
#   - For each parasite SNP, find the nearest gene; flag within-gene vs
#     intergenic; preserve the URL-decoded product (gene function) string.
#
# Run from Gadi where the GFF lives.
#
# Inputs:
#   - $CSQTL_DIR_A/host_anchored_sig_clumped_leads.tsv
#   - $CSQTL_DIR_B/parasite_anchored_sig_clumped_leads.tsv
#   - $GFF_PATH (strain_A1_H.1.Icor.gff3.gz — same GFF used by VEP in the GWAS pipeline)
#
# Outputs (in OUT_DIR, default = cs_qtl parent directory):
#   csqtl_parasite_annotation.tsv   — one row per parasite SNP × annotation
#                                     (parasite_id, chr, bp, gene_id, product,
#                                      distance_bp, consequence_class)
#   csqtl_parasite_genes.tsv        — collapsed per SNP: closest gene + product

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
# NB: the Icor GFF has both gene records AND polypeptide records (with product=
# functional annotation). The PlasmoDB-68 GFF used previously had gene records
# only without the URLencoded product field. Always use the Icor GFF here —
# same one used by the GWAS pipeline's VEP step.
GFF_PATH <- Sys.getenv(
  "GFF_PATH",
  unset = "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/data/ref_genomes/PKA1H1/gff/strain_A1_H.1.Icor.gff3.gz"
)
OUT_DIR <- Sys.getenv(
  "OUT_DIR",
  unset = "/g/data/pq84/malaria/Parasite_and_human_genetic_risk_factors_for_Pk_malaria/human_genomics/axiom_array/outdir/analyses/cs_qtl"
)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

scan_a_file <- file.path(CSQTL_DIR_A, "host_anchored_sig_clumped_leads.tsv")
scan_b_file <- file.path(CSQTL_DIR_B, "parasite_anchored_sig_clumped_leads.tsv")

stopifnot(file.exists(scan_a_file), file.exists(scan_b_file), file.exists(GFF_PATH))

message(sprintf("Scan A leads: %s", scan_a_file))
message(sprintf("Scan B leads: %s", scan_b_file))
message(sprintf("GFF (Icor):   %s", GFF_PATH))
message(sprintf("OUT_DIR:      %s", OUT_DIR))

# ---- Load + collect parasite SNPs -----------------------------------------
scan_a <- read_tsv(scan_a_file, show_col_types = FALSE)
scan_b <- read_tsv(scan_b_file, show_col_types = FALSE)

para_a <- scan_a %>%
  transmute(parasite_id = SNP,
            chr_int     = as.integer(Chr),
            bp          = as.integer(ChrPos),
            source      = "scan_a_hit")

sb_match <- str_match(scan_b$anchor, "ordered_PKNH_(\\d+)_v2_(\\d+)")
para_b <- tibble(
  parasite_id = scan_b$anchor,
  chr_int     = as.integer(sb_match[, 2]),
  bp          = as.integer(sb_match[, 3]),
  source      = "scan_b_anchor"
)

parasite_snps <- bind_rows(para_a, para_b) %>%
  distinct(parasite_id, chr_int, bp, .keep_all = TRUE) %>%
  # Construct the GFF-side chr label to match the Icor GFF format
  mutate(chr_gff = sprintf("ordered_PKNH_%02d_v2", chr_int))

message(sprintf("Unique parasite SNPs to annotate: %d", nrow(parasite_snps)))

# ---- Load Icor GFF (two passes: gene records + polypeptide records) -------
# Pattern lifted from fastLMM_updated_framework.Rmd "Annotate variants" block.

gff_raw <- read_tsv(GFF_PATH, comment = "#", col_names = FALSE,
                    show_col_types = FALSE,
                    col_types = cols(.default = "c"))
colnames(gff_raw) <- c("chr", "source", "feature", "start", "end",
                       "score", "strand", "frame", "attribute")

genes <- gff_raw %>%
  filter(feature == "gene") %>%
  transmute(
    chr_gff    = chr,
    gene_start = as.integer(start),
    gene_end   = as.integer(end),
    gene_id    = str_extract(attribute, "(?<=ID=)[^;]+")
  )

products <- gff_raw %>%
  filter(feature == "polypeptide") %>%
  transmute(
    derives_from = str_extract(attribute, "(?<=Derives_from=)[^;]+"),
    product_raw  = str_match(attribute, "product=([^;]+)")[, 2]
  ) %>%
  mutate(
    gene_id = str_remove(derives_from, "\\.1$"),
    product = vapply(product_raw,
                     function(x) if (is.na(x)) NA_character_ else URLdecode(x),
                     character(1))
  ) %>%
  select(gene_id, product)

gff <- genes %>%
  left_join(products, by = "gene_id")

message(sprintf("Loaded %d gene records (with %d products attached)",
                nrow(gff), sum(!is.na(gff$product))))

# ---- For each parasite SNP, find the nearest gene + within-gene flag ------
annotate_one <- function(chr_gff_i, bp_pos) {
  cands <- gff %>% filter(chr_gff == !!chr_gff_i)
  if (nrow(cands) == 0) {
    return(tibble(gene_id = NA_character_, product = NA_character_,
                  gene_start = NA_integer_, gene_end = NA_integer_,
                  distance_bp = NA_integer_, consequence_class = "unmapped_chr"))
  }
  # within-gene
  within <- cands %>% filter(bp_pos >= gene_start, bp_pos <= gene_end)
  if (nrow(within) > 0) {
    pick <- within %>% slice_min(gene_end - gene_start, n = 1, with_ties = FALSE)
    return(pick %>%
             transmute(gene_id, product,
                       gene_start, gene_end,
                       distance_bp = 0L,
                       consequence_class = "within_gene"))
  }
  # nearest
  cands %>%
    mutate(distance_bp = pmin(abs(bp_pos - gene_start), abs(bp_pos - gene_end))) %>%
    slice_min(distance_bp, n = 1, with_ties = FALSE) %>%
    transmute(gene_id, product,
              gene_start, gene_end,
              distance_bp = as.integer(distance_bp),
              consequence_class = "intergenic")
}

annotations <- parasite_snps %>%
  rowwise() %>%
  mutate(ann = list(annotate_one(chr_gff, bp))) %>%
  ungroup() %>%
  unnest(ann)

# ---- Output: per-SNP (long) + closest-gene (one per SNP) ------------------
write_tsv(annotations, file.path(OUT_DIR, "csqtl_parasite_annotation.tsv"))

closest <- annotations %>%
  group_by(parasite_id, chr_int, bp) %>%
  slice_min(distance_bp, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(parasite_id, chr_int, bp, gene_id, product, distance_bp,
         consequence_class, source)

write_tsv(closest, file.path(OUT_DIR, "csqtl_parasite_genes.tsv"))

# ---- Summary --------------------------------------------------------------
n_within        <- sum(closest$consequence_class == "within_gene")
n_inter         <- sum(closest$consequence_class == "intergenic")
n_unmap         <- sum(closest$consequence_class == "unmapped_chr")
n_unique_genes  <- n_distinct(closest$gene_id, na.rm = TRUE)
n_with_product  <- sum(!is.na(closest$product))

cat("\n--- cs-QTL parasite annotation summary ---\n")
cat(sprintf("Parasite SNPs annotated:             %d\n", nrow(closest)))
cat(sprintf("  Within a gene (mRNA-overlapping):  %d\n", n_within))
cat(sprintf("  Intergenic (nearest gene):         %d\n", n_inter))
cat(sprintf("  Unmapped chromosome:               %d\n", n_unmap))
cat(sprintf("Unique parasite genes implicated:    %d\n", n_unique_genes))
cat(sprintf("Parasite SNPs with product (function): %d / %d (%.0f%%)\n",
            n_with_product, nrow(closest),
            100 * n_with_product / nrow(closest)))

cat(sprintf("\nWrote: %s\n", file.path(OUT_DIR, "csqtl_parasite_annotation.tsv")))
cat(sprintf("Wrote: %s\n", file.path(OUT_DIR, "csqtl_parasite_genes.tsv")))
