#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# LDproxy_EAS.R
# Populate East-Asian LD proxies (r2 > 0.8) for the PheWAS input variant list.
#
# Cohort is Austronesian (Sabah); nearest 1000G refs are East/SE Asian.
# We query the EAS super-population (CHB, JPT, CHS, CDX, KHV). KHV (Kinh
# Vietnamese) and CDX (Dai) are the closest mainland-SE-Asian panels.
#
# Token: get a free LDlink personal access token at
#   https://ldlink.nih.gov/?tab=apiaccess
# Then expose it WITHOUT writing it into any file:
#   Sys.setenv(LDLINK_TOKEN = "xxxx")   # in your R session, or
#   export LDLINK_TOKEN=xxxx            # in your shell before running
#
# Run:  Rscript LDproxy_EAS.R
# ---------------------------------------------------------------------------

suppressMessages({
  if (!requireNamespace("LDlinkR", quietly = TRUE)) install.packages("LDlinkR", repos = "https://cloud.r-project.org")
  if (!requireNamespace("readxl",  quietly = TRUE)) install.packages("readxl",  repos = "https://cloud.r-project.org")
  library(LDlinkR); library(readxl)
})

token <- Sys.getenv("LDLINK_TOKEN")
if (token == "") stop("Set LDLINK_TOKEN (see header). Do not hard-code it.")

infile  <- "PheWAS_input_variants.xlsx"
pop     <- "EAS"        # or a vector: c("KHV","CDX","CHB") for SE-Asian-weighted
r2_min  <- 0.8
window  <- 500000       # +/- bp
genome  <- "grch38"     # your variants are GRCh38

vars <- read_excel(infile, sheet = "Input_variants")
rsids <- unique(vars$rsID[grepl("^rs", vars$rsID)])
message(sprintf("Querying %d variants in %s (r2 > %.2f) ...", length(rsids), pop, r2_min))

results <- list()
for (rs in rsids) {
  out <- tryCatch(
    LDproxy(snp = rs, pop = pop, r2d = "r2", token = token,
            genome_build = genome, win_size = window),
    error = function(e) { message("  ", rs, ": ", conditionMessage(e)); NULL })
  if (is.null(out) || !"RS_Number" %in% names(out)) next
  prox <- out[out$R2 > r2_min & out$RS_Number != ".", ]
  prox <- prox[prox$RS_Number != rs, ]
  if (nrow(prox) == 0) { message("  ", rs, ": no proxy > r2 ", r2_min, " (or absent in ", pop, ")"); next }
  prox <- prox[order(-prox$R2), ]
  results[[rs]] <- data.frame(
    lead_rsID = rs,
    proxy_rsID = prox$RS_Number,
    proxy_r2 = prox$R2,
    proxy_Coord = prox$Coord,
    proxy_added_via = paste0("LDlink/", pop),
    stringsAsFactors = FALSE)
  Sys.sleep(0.4)  # be polite to the API
}

proxy_tbl <- do.call(rbind, results)
write.csv(proxy_tbl, "phewas_proxies_EAS.csv", row.names = FALSE)
message(sprintf("Done. %d proxy rows for %d leads -> phewas_proxies_EAS.csv",
                nrow(proxy_tbl), length(results)))
message("Leads with NO EAS proxy (look up European-only, flag transferability): ",
        paste(setdiff(rsids, names(results)), collapse = ", "))
