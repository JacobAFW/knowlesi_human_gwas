#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# lookup_phenoscanner.R  — PheWAS lookup of the 57 leads via PhenoScanner V2.
# PhenoScanner expands LD proxies INTERNALLY (1000G), so we set proxies="EAS",
# r2=0.8 — ancestry-matched to the cohort, no need to pre-supply proxies.
# Run locally (needs internet). Writes two TSVs back into this folder.
# ---------------------------------------------------------------------------
if (!requireNamespace("phenoscanner", quietly = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = "https://cloud.r-project.org")
  remotes::install_github("phenoscanner/phenoscanner")
}
library(phenoscanner)

rsids <- readLines("leads_rsid.txt")
rsids <- unique(rsids[grepl("^rs", rsids)])
message("Querying ", length(rsids), " leads (PhenoScanner caps at 100/query).")

# catalogue="GWAS" = published GWAS associations; pvalue floor 1e-5;
# proxies in 1000G EAS at r2>0.8. (Swap catalogue to "mQTL"/"pQTL"/"eQTL" for those layers.)
res <- phenoscanner(snpquery = rsids, catalogue = "GWAS",
                    pvalue = 1e-5, proxies = "EAS", r2 = 0.8)

write.table(res$results, "phenoscanner_results.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.table(res$snps,    "phenoscanner_snps.tsv",    sep = "\t", row.names = FALSE, quote = FALSE)
message("Wrote phenoscanner_results.tsv (", nrow(res$results), " rows) and phenoscanner_snps.tsv")
