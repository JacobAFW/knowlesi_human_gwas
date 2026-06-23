#!/usr/bin/env Rscript
#
# Live lookups: PlasmoDB ortholog/function + Ensembl VEP for imputed host SNPs.
# Run this locally on your Mac — these APIs need outbound HTTP which the
# workspace sandbox doesn't have.
#
# Outputs:
#   results/plasmodb_lookups.tsv   — gene_id, product, falciparum_ortholog, ortholog_product
#   results/ensembl_lookups.tsv    — snp_id, chr, pos, ref, alt, gene_symbol, consequence

suppressPackageStartupMessages({
  library(tidyverse)
  library(httr2)
  library(jsonlite)
})

OUT_DIR <- "/Users/jacobwestaway/Desktop/Menzies/Publications/Human_GWAS/drafts/cs_qtl_v2/results"

# ---- PlasmoDB lookups ------------------------------------------------------
# PlasmoDB has a REST/JSON service. Each gene record is at:
#   https://plasmodb.org/plasmo/service/record-types/gene/records/{gene_id}
# We pull product description + orthologs.

plasmodb_genes <- c(
  # Scan A SW leads (all currently "unknown function")
  "PKA1H_140026800", "PKA1H_030007700", "PKA1H_140043700",
  "PKA1H_080038200", "PKA1H_140019400",
  # Scan B SW dominant anchor (unknown function)
  "PKA1H_140027000",
  # Scan B SW characterised gene families
  "PKA1H_070007900",  # dynein heavy chain
  "PKA1H_070009100",  # dynein light intermediate chain
  "PKA1H_130007100",  # dynein heavy chain
  "PKA1H_090022200",  # myosin light chain B
  "PKA1H_080037600",  # DEAD box helicase
  "PKA1H_140008900",  # peptidase
  "PKA1H_120024600",  # valyl-tRNA ligase
  "PKA1H_100018700",  # CCR4
  "PKA1H_100030100",  # GEF
  "PKA1H_020019100",  # RBP
  "PKA1H_050018200",  # zinc finger
  "PKA1H_120056200",  # TKL
  "PKA1H_090014800",  # endo/exo/phosphatase
  # Scan B SW unknown function
  "PKA1H_070012600", "PKA1H_090045800", "PKA1H_090024100",
  "PKA1H_100027300", "PKA1H_120029300", "PKA1H_130053900",
  "PKA1H_090010300"
)

fetch_plasmodb <- function(gene_id) {
  url <- sprintf("https://plasmodb.org/plasmo/service/record-types/gene/records/%s", gene_id)
  cat(sprintf("  %s ... ", gene_id))
  out <- tryCatch({
    resp <- request(url) %>%
      req_headers(Accept = "application/json") %>%
      req_perform()
    j <- resp_body_json(resp)
    # PlasmoDB returns rich JSON; extract product + orthologs defensively
    attrs <- j$attributes %||% list()
    product <- attrs$product %||% attrs$gene_product %||% NA_character_
    syntenic <- NA_character_
    # Look for ortholog table
    if (!is.null(j$tables)) {
      ortho <- j$tables$Orthologs %||% j$tables$SyntenicOrthologs
      if (!is.null(ortho) && length(ortho$rows) > 0) {
        # Pull PF orthologs
        pf_rows <- keep(ortho$rows,
          ~ str_detect(.x$organism %||% "", regex("falciparum", ignore_case = TRUE)))
        if (length(pf_rows) > 0) {
          syntenic <- pf_rows[[1]]$source_id %||% NA_character_
        }
      }
    }
    cat("ok\n")
    tibble(gene_id = gene_id, product = product, pf_ortholog = syntenic,
           status = "ok", url = url)
  }, error = function(e) {
    cat(sprintf("FAILED (%s)\n", conditionMessage(e)))
    tibble(gene_id = gene_id, product = NA, pf_ortholog = NA,
           status = paste("error:", conditionMessage(e)),
           url = url)
  })
  Sys.sleep(0.3)  # be polite
  out
}

cat("Fetching PlasmoDB records...\n")
plasmodb_out <- map_dfr(plasmodb_genes, fetch_plasmodb)
write_tsv(plasmodb_out, file.path(OUT_DIR, "plasmodb_lookups.tsv"))
cat(sprintf("Wrote %s (%d rows)\n",
            file.path(OUT_DIR, "plasmodb_lookups.tsv"), nrow(plasmodb_out)))
cat(sprintf("  ok: %d   failed: %d\n",
            sum(plasmodb_out$status == "ok"),
            sum(plasmodb_out$status != "ok")))


# ---- Ensembl VEP lookups for imputed host SNPs ----------------------------
# GRCh38: the host data are GRCh38 (CONTEXT-project.md GRCh38.p14; GRCh38 1000G
# panel; cs-QTL host hits put NLRP3 at chr1:247,444,671 = GRCh38). The earlier
# GRCh37 endpoint was incorrect for these GRCh38 positions — RE-RUN and diff the
# gene calls against any annotations already used in the manuscript.

imputed_snps <- tribble(
  ~snp, ~chr, ~pos, ~ref, ~alt,
  "2:135847832:A:T",  "2",  135847832, "A", "T",
  "4:173946728:T:A",  "4",  173946728, "T", "A",
  "9:108884245:T:C",  "9",  108884245, "T", "C",
  "7:155104155:A:G",  "7",  155104155, "A", "G",
  "3:115773220:T:A",  "3",  115773220, "T", "A",
  "8:41043699:G:A",   "8",  41043699,  "G", "A",
  "16:69203138:C:T",  "16", 69203138,  "C", "T",
  "1:176679261:T:G",  "1",  176679261, "T", "G",
  "3:38342747:T:C",   "3",  38342747,  "T", "C",
  "11:24866866:T:C",  "11", 24866866,  "T", "C",
  "5:174050964:C:T",  "5",  174050964, "C", "T",
  "19:771114:C:G",    "19", 771114,    "C", "G",
  "5:58995381:C:T",   "5",  58995381,  "C", "T",
  "20:15527268:C:A",  "20", 15527268,  "C", "A",
  "4:7780788:T:C",    "4",  7780788,   "T", "C",
  "12:2038197:C:A",   "12", 2038197,   "C", "A",
  "22:20070751:C:A",  "22", 20070751,  "C", "A",
  "21:46480281:C:T",  "21", 46480281,  "C", "T",
  "2:200487298:A:G",  "2",  200487298, "A", "G",
  "6:31563096:G:A",   "6",  31563096,  "G", "A",   # may already be rsID territory
  "19:17803306:A:C",  "19", 17803306,  "A", "C",
  "16:82107856:C:A",  "16", 82107856,  "C", "A"
)

fetch_vep <- function(chr, pos, ref, alt) {
  url <- sprintf("https://rest.ensembl.org/vep/human/region/%s:%s-%s:1/%s",
                 chr, pos, pos, alt)
  cat(sprintf("  %s:%s ... ", chr, pos))
  out <- tryCatch({
    resp <- request(url) %>%
      req_headers(Accept = "application/json") %>%
      req_perform()
    j <- resp_body_json(resp)
    if (length(j) == 0) {
      cat("no hit\n")
      return(tibble(gene_symbol = NA, gene_id = NA, consequence = NA,
                    distance_bp = NA, biotype = NA, status = "no_hit"))
    }
    # Take the most-severe transcript consequence
    tc <- j[[1]]$transcript_consequences
    if (is.null(tc) || length(tc) == 0) {
      # Try intergenic
      ic <- j[[1]]$intergenic_consequences
      if (!is.null(ic) && length(ic) > 0) {
        cat("intergenic\n")
        return(tibble(gene_symbol = NA, gene_id = NA,
                      consequence = paste(ic[[1]]$consequence_terms,
                                          collapse = ";"),
                      distance_bp = NA, biotype = "intergenic", status = "ok"))
      }
      cat("no_consequence\n")
      return(tibble(gene_symbol = NA, gene_id = NA, consequence = NA,
                    distance_bp = NA, biotype = NA, status = "no_consequence"))
    }
    # Pick the most severe (use first — Ensembl pre-sorts by severity)
    best <- tc[[1]]
    cat("ok\n")
    tibble(gene_symbol = best$gene_symbol %||% NA_character_,
           gene_id     = best$gene_id %||% NA_character_,
           consequence = paste(best$consequence_terms %||% NA, collapse = ";"),
           distance_bp = best$distance %||% 0L,
           biotype     = best$biotype %||% NA_character_,
           status      = "ok")
  }, error = function(e) {
    cat(sprintf("FAILED (%s)\n", conditionMessage(e)))
    tibble(gene_symbol = NA, gene_id = NA, consequence = NA,
           distance_bp = NA, biotype = NA, status = paste("error:", conditionMessage(e)))
  })
  Sys.sleep(0.2)
  out
}

cat("\nFetching Ensembl VEP records (GRCh38)...\n")
ensembl_out <- imputed_snps %>%
  rowwise() %>%
  mutate(ann = list(fetch_vep(chr, pos, ref, alt))) %>%
  ungroup() %>%
  unnest(ann)

write_tsv(ensembl_out, file.path(OUT_DIR, "ensembl_lookups.tsv"))
cat(sprintf("Wrote %s (%d rows)\n",
            file.path(OUT_DIR, "ensembl_lookups.tsv"), nrow(ensembl_out)))
cat(sprintf("  ok: %d   no_hit/no_consequence: %d   error: %d\n",
            sum(ensembl_out$status == "ok"),
            sum(ensembl_out$status %in% c("no_hit", "no_consequence", "intergenic")),
            sum(str_starts(ensembl_out$status, "error"))))

cat("\nDone. Paste the two TSVs back to Claude or share them — I'll then\n")
cat("update the cs_qtl_biology.xlsx with the resolved gene names + functions.\n")
