#!/usr/bin/env Rscript
# augment_with_ensembl.R
# -----------------------------------------------------------------------------
# Run AFTER annotate_csqtl_merge.R. Backfills host_gene + host_consequence for
# imputed cs-QTL SNPs whose IDs are in chr:pos:ref:alt format (so they're
# absent from the Axiom array annotation VCF used by annotate_csqtl_merge.R).
#
# The cs-QTL annotation has two intentional sources:
#   - Axiom array VCF       : genotyped rsID SNPs (handled in annotate_csqtl_merge.R)
#   - GRCh38 Ensembl VEP    : imputed chr:pos:ref:alt SNPs (this script)
#
# Reads results/ensembl_lookups.tsv (produced by run_lookups.R against GRCh38)
# and updates the three annotated tables IN PLACE:
#   - host_anchored_sig_clumped_leads_annotated.tsv     (col: host_anchor_gene)
#   - parasite_anchored_sig_clumped_leads_annotated.tsv (col: host_hit_gene)
#   - csqtl_top_hits_annotated.tsv                      (col: host_gene)
#
# Idempotent: only fills rows whose gene call is NA or "---", so re-running is
# a no-op. rsID rows already annotated from the Axiom VCF are left untouched.
# The pre-GRCh38 versions of these tables are preserved as *.grch37.bak.
#
# Run:  Rscript scripts/augment_with_ensembl.R  (from drafts/cs_qtl_v2)

suppressPackageStartupMessages({library(tidyverse)})

R <- "/Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/drafts/cs_qtl_v2/results"

vep <- read_tsv(file.path(R, "ensembl_lookups.tsv"), show_col_types = FALSE) %>%
  transmute(host_id        = snp,
            vep_gene       = gene_symbol,
            vep_gene_id    = gene_id,
            vep_consequence = consequence,
            vep_biotype    = biotype,
            # intergenic rows have no gene_symbol -> fall back to Ensembl gene_id
            vep_gene_label = ifelse(!is.na(gene_symbol), gene_symbol, gene_id))

# Fill `gene_col` and `csq_col` from VEP for rows joined by `id_col`, but only
# where the existing value is NA or "---" (idempotent + leaves Axiom calls alone).
backfill <- function(df, id_col, gene_col, csq_col) {
  df %>%
    left_join(vep, by = setNames("host_id", id_col)) %>%
    mutate(
      !!gene_col := ifelse(
        is.na(.data[[gene_col]]) | .data[[gene_col]] == "---",
        vep_gene_label,
        .data[[gene_col]]),
      !!csq_col := ifelse(
        is.na(.data[[csq_col]]) | .data[[csq_col]] == "---",
        vep_consequence,
        .data[[csq_col]])
    ) %>%
    select(-vep_gene, -vep_gene_id, -vep_consequence, -vep_biotype, -vep_gene_label)
}

filled_count <- function(x) sum(!is.na(x) & x != "---")

# Scan A — host_anchor_id is the host SNP key
a_file <- file.path(R, "host_anchored_sig_clumped_leads_annotated.tsv")
a      <- read_tsv(a_file, show_col_types = FALSE)
a_new  <- backfill(a, "host_anchor_id", "host_anchor_gene", "host_anchor_consequence")
write_tsv(a_new, a_file)
cat(sprintf("Scan A   : %d rows; host_anchor_gene filled %d -> %d\n",
            nrow(a_new), filled_count(a$host_anchor_gene),
            filled_count(a_new$host_anchor_gene)))

# Scan B — SNP column carries the host SNP key (rsID or chr:pos:ref:alt)
b_file <- file.path(R, "parasite_anchored_sig_clumped_leads_annotated.tsv")
b      <- read_tsv(b_file, show_col_types = FALSE)
b_new  <- backfill(b, "SNP", "host_hit_gene", "host_hit_consequence")
write_tsv(b_new, b_file)
cat(sprintf("Scan B   : %d rows; host_hit_gene filled %d -> %d\n",
            nrow(b_new), filled_count(b$host_hit_gene),
            filled_count(b_new$host_hit_gene)))

# Combined top-hits table — host_id is the host SNP key
t_file <- file.path(R, "csqtl_top_hits_annotated.tsv")
t      <- read_tsv(t_file, show_col_types = FALSE)
t_new  <- backfill(t, "host_id", "host_gene", "host_consequence")
write_tsv(t_new, t_file)
cat(sprintf("top_hits : %d rows; host_gene filled %d -> %d\n",
            nrow(t_new), filled_count(t$host_gene),
            filled_count(t_new$host_gene)))
