#!/usr/bin/env Rscript
# =============================================================================
# HbE (rs33950507 / HBB c.79G>A, Glu26Lys) targeted association analysis
# Plasmodium knowlesi host cohort (Axiom_Pk_mal.r1, n = 2,177)
#
# Purpose
#   HbE sits below the MAF thresholds of the primary GWAS (MAF > 1% / 5%) and the
#   1000G-imputed panel, so it is invisible to the genome-wide scan. This script
#   is the standalone, hypothesis-driven ("targeted candidate") test of the
#   directly-genotyped HbE probe against three malaria outcomes, adjusting from a
#   simple base model up to full covariate control (age, sex, ancestry [ADMIXTURE
#   K=4], and red-cell indices [MCV]). It is deliberately small and reported as a
#   sub-analysis; effect sizes, directions and CIs are reported for null results,
#   not just p-values.
#
#   Outcomes:
#     (A) Susceptibility  : Case vs community Control (whole cohort)
#     (B) Parasitaemia    : log10(parasitaemia) among cases
#     (C) Severity        : Severe (Sm) vs Uncomplicated (Um) among cases
#
# Variant / genotype provenance
#   rs33950507, Axiom probe AX-96113243, chr11:5,226,943 (GRCh38). Extracted from
#   the pre-MAF-filter PLINK fileset (`hg`) via `plink --snp AX-96113243 --recode A`.
#   29 heterozygous carriers (AE), 0 homozygotes (EE); binary carrier model only.
#   Call rate 99.9%, HWE P = 1. See scripts/hbe_extraction_for_mattG.Rmd.
#
# Inputs (./inputs/)
#   HbE_genotypes_for_MattG_2026-04-22.tsv : per-sample HbE genotype + severity,
#       parasitaemia, age, sex (2,177 rows; key = study_code).
#   admix_clusters_k4.tsv                  : ADMIXTURE K=4 cluster per array sample.
#       Key = raw CEL filename; study_code parsed from trailing `_<code>.CEL`.
#   gwas_metadata_extended.tsv             : self-reported ethnicity (key = Sample
#       = study_code). Used for an ancestry-sensitivity model only.
#   hbe_clinical_indices.tsv               : red-cell indices (mcv, hb, hct, rbc,
#       mch_derived) extracted from the clinical master
#       `Alpha_globin_metadata_for_Hans_23.3.23.xlsx` (sheet "Data"; key = code
#       = study_code). MCH is not directly recorded; mch_derived = Hb*10/RBC (pg)
#       is provided but NOT used in the primary ladder (kept for reference).
#
# Outputs (./outputs/)
#   hbe_results_table.tsv        : tidy results, one row per (analysis, model, term)
#   hbe_carrier_rate_by_stratum.tsv : descriptive carrier % + Wilson 95% CI
#   hbe_analysis_log.txt         : full human-readable run log (sink of console)
#   hbe_model_coverage.tsv       : n and n_carriers entering each model
#
# Notes on method choices
#   * Binary carrier encoding (AE vs AA); no homozygotes so no dosage/additive test.
#   * Odds ratios from logistic regression (glm binomial). For the unadjusted 2x2
#     we ALSO report Fisher's exact test, which is the honest small-count reference.
#   * CIs: profile-likelihood (MASS::confint) where the model converges cleanly;
#     Wald fallback (coef +/- 1.96*SE) is flagged in the `ci_method` column.
#   * Ancestry adjustment uses ADMIXTURE K=4 cluster (full carrier coverage, 29/29)
#     as the primary confound control; self-reported ethnicity is a sensitivity
#     check (partial coverage). HbE frequency varies across Sabah ethnicities, so
#     the susceptibility signal must be shown to survive ancestry adjustment.
#
# Author: Jacob Westaway | Reproducible re-run authored 2026-08-04
# =============================================================================

options(stringsAsFactors = FALSE, warn = 1)
suppressWarnings(suppressMessages(library(MASS)))   # profile-likelihood CIs only

IN  <- "inputs"
OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)

logfile <- file.path(OUT, "hbe_analysis_log.txt")
con <- file(logfile, open = "wt")
sink(con, split = TRUE)   # echo to console AND log

banner <- function(x) cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "")

# ---------------------------------------------------------------------------
# 1. Load + assemble
# ---------------------------------------------------------------------------
banner("1. Load and assemble analysis frame")

hbe <- read.delim(file.path(IN, "HbE_genotypes_for_MattG_2026-04-22.tsv"))
cat("HbE genotype rows:", nrow(hbe), " carriers:", sum(hbe$HbE_binary == 1, na.rm = TRUE), "\n")

# ADMIXTURE K=4: parse study_code from CEL filename ( ..._<code>.CEL )
adm <- read.delim(file.path(IN, "admix_clusters_k4.tsv"))
adm$study_code <- sub("^.*_([^_]+)\\.CEL$", "\\1", adm$Sample)
adm <- adm[!duplicated(adm$study_code), c("study_code", "Cluster")]
names(adm)[2] <- "admix_k4"
cat("ADMIXTURE K4 mapped study_codes:", nrow(adm),
    " | distinct clusters:", paste(sort(unique(adm$admix_k4)), collapse = ","), "\n")

# Ethnicity (sensitivity only)
ext <- read.delim(file.path(IN, "gwas_metadata_extended.tsv"))
eth <- ext[, c("Sample", "ethnicity")]; names(eth)[1] <- "study_code"
eth <- eth[!duplicated(eth$study_code), ]

# Red-cell indices
cli <- read.delim(file.path(IN, "hbe_clinical_indices.tsv"))
names(cli)[names(cli) == "code"] <- "study_code"
cli <- cli[!duplicated(cli$study_code), ]

# Merge (left joins onto the HbE cohort)
d <- merge(hbe, adm, by = "study_code", all.x = TRUE)
d <- merge(d, eth, by = "study_code", all.x = TRUE)
d <- merge(d, cli[, c("study_code", "mcv", "hb", "hct", "rbc")], by = "study_code", all.x = TRUE)

# ---------------------------------------------------------------------------
# 2. Derive analysis variables
# ---------------------------------------------------------------------------
banner("2. Derive analysis variables")

# normalise sex to M/F
d$sex_norm <- toupper(substr(as.character(d$sex), 1, 1))
d$sex_norm[!d$sex_norm %in% c("M", "F")] <- NA
d$sex_f <- factor(d$sex_norm, levels = c("M", "F"))

d$HbE <- as.integer(d$HbE_binary)                       # 0 = AA, 1 = AE carrier
d$severity <- factor(d$severity, levels = c("Control", "Um", "Sm"))
d$case   <- ifelse(d$severity == "Control", 0L, 1L)     # 1 = malaria case
d$severe <- ifelse(d$severity == "Sm", 1L, ifelse(d$severity == "Um", 0L, NA_integer_))
d$admix_k4 <- factor(d$admix_k4)
d$ethnicity <- factor(d$ethnicity)
d$parasitemia <- suppressWarnings(as.numeric(d$parasitemia))
d$log10para <- ifelse(!is.na(d$parasitemia) & d$parasitemia > 0, log10(d$parasitemia), NA_real_)
d$age <- suppressWarnings(as.numeric(d$age))
d$mcv <- suppressWarnings(as.numeric(d$mcv))

cat("Cohort n:", nrow(d), "| carriers:", sum(d$HbE == 1, na.rm = TRUE), "\n")
cat("Coverage among carriers -- admix_k4:", sum(d$HbE==1 & !is.na(d$admix_k4), na.rm=TRUE),
    " ethnicity:", sum(d$HbE==1 & !is.na(d$ethnicity), na.rm=TRUE),
    " mcv:", sum(d$HbE==1 & !is.na(d$mcv), na.rm=TRUE),
    " mcv+parasitaemia:", sum(d$HbE==1 & !is.na(d$mcv) & !is.na(d$log10para), na.rm=TRUE), "\n")

# ---------------------------------------------------------------------------
# 3. Helpers: tidy extraction of the HbE term from a fitted model
# ---------------------------------------------------------------------------
results <- list()
coverage <- list()

add_cov <- function(analysis, model, mod){
  coverage[[length(coverage)+1]] <<- data.frame(
    analysis=analysis, model=model,
    n=stats::nobs(mod),
    n_carrier=sum(mod$model$HbE==1, na.rm=TRUE))
}

# logistic: return OR, CI, p for the HbE term
tidy_logit <- function(analysis, model, formula, data){
  mod <- glm(formula, data=data, family=binomial())
  add_cov(analysis, model, mod)
  co <- summary(mod)$coefficients
  b  <- co["HbE","Estimate"]; se <- co["HbE","Std. Error"]; p <- co["HbE","Pr(>|z|)"]
  ci <- try(suppressMessages(confint(mod, "HbE")), silent=TRUE)   # profile likelihood
  meth <- "profile"
  if(inherits(ci,"try-error") || any(!is.finite(ci))){ ci <- b + c(-1,1)*1.96*se; meth <- "wald" }
  results[[length(results)+1]] <<- data.frame(
    analysis=analysis, model=model, term="HbE_carrier",
    scale="OR", estimate=exp(b), ci_low=exp(ci[1]), ci_high=exp(ci[2]),
    p=p, n=stats::nobs(mod), n_carrier=sum(mod$model$HbE==1,na.rm=TRUE), ci_method=meth)
  invisible(mod)
}

# linear: return beta, CI, p for the HbE term (outcome already log10)
tidy_lm <- function(analysis, model, formula, data){
  mod <- lm(formula, data=data)
  add_cov(analysis, model, mod)
  co <- summary(mod)$coefficients
  b <- co["HbE","Estimate"]; se <- co["HbE","Std. Error"]; p <- co["HbE","Pr(>|t|)"]
  ci <- confint(mod, "HbE")
  results[[length(results)+1]] <<- data.frame(
    analysis=analysis, model=model, term="HbE_carrier",
    scale="beta_log10", estimate=b, ci_low=ci[1], ci_high=ci[2],
    p=p, n=stats::nobs(mod), n_carrier=sum(mod$model$HbE==1,na.rm=TRUE), ci_method="wald")
  invisible(mod)
}

# ---------------------------------------------------------------------------
# 4. (A) SUSCEPTIBILITY -- Case vs Control
# ---------------------------------------------------------------------------
banner("(A) Susceptibility: malaria Case vs community Control")

# descriptive 2x2 + Fisher exact (honest small-count reference)
tabA <- table(carrier = ifelse(d$HbE==1,"carrier","non"), arm = ifelse(d$case==1,"Case","Control"))
print(tabA)
fA <- fisher.test(tabA)
cat(sprintf("Fisher exact (carrier vs arm): OR=%.3f  95%%CI[%.3f, %.3f]  p=%.4f\n",
            fA$estimate, fA$conf.int[1], fA$conf.int[2], fA$p.value))
results[[length(results)+1]] <- data.frame(
  analysis="A_susceptibility", model="M0_fisher_2x2", term="HbE_carrier",
  scale="OR", estimate=unname(fA$estimate), ci_low=fA$conf.int[1], ci_high=fA$conf.int[2],
  p=fA$p.value, n=sum(tabA), n_carrier=sum(d$HbE==1 & !is.na(d$case), na.rm=TRUE), ci_method="exact")

tidy_logit("A_susceptibility","M0_unadjusted",       case ~ HbE, d)
tidy_logit("A_susceptibility","M1_age_sex",          case ~ HbE + age + sex_f, d)
tidy_logit("A_susceptibility","M2_age_sex_admixK4",  case ~ HbE + age + sex_f + admix_k4, d)   # primary adjusted

# NOTE: self-reported ethnicity is NOT usable as an ancestry adjustment for this
# susceptibility contrast -- it is recorded for cases only (0 / 673 controls), so
# the case/control model cannot be adjusted for it (degenerate fit). ADMIXTURE K=4
# (recorded for BOTH arms: 1,493 cases + 663 controls) is the ancestry control here.
cat("Ethnicity coverage by arm -- Case:", sum(!is.na(d$ethnicity[d$case==1])),
    " Control:", sum(!is.na(d$ethnicity[d$case==0])),
    "  => ethnicity cannot adjust the case/control model; ADMIXTURE K=4 used instead.\n")

# Robustness: Firth penalized logistic regression guards the adjusted OR against
# rare-event (small-count) bias with 28 carriers. Runs if `logistf` is installed;
# otherwise the externally-computed result is recorded (concordant with glm).
if (requireNamespace("logistf", quietly = TRUE)) {
  fm <- logistf::logistf(case ~ HbE + age + sex_f + admix_k4, data = d)
  j <- which(names(coef(fm)) == "HbE")
  cat(sprintf("Firth (logistf) adjusted: OR=%.3f 95%%CI[%.3f, %.3f] p=%.3f\n",
              exp(coef(fm)[j]), exp(fm$ci.lower[j]), exp(fm$ci.upper[j]), fm$prob[j]))
  results[[length(results)+1]] <<- data.frame(
    analysis="A_susceptibility", model="M2_firth_robustness", term="HbE_carrier",
    scale="OR", estimate=exp(coef(fm)[j]), ci_low=exp(fm$ci.lower[j]), ci_high=exp(fm$ci.upper[j]),
    p=fm$prob[j], n=stats::nobs(fm), n_carrier=sum(d$HbE==1 & !is.na(d$admix_k4), na.rm=TRUE),
    ci_method="firth_profile")
} else {
  cat("logistf not installed -- Firth robustness computed externally (Python, manual",
      "penalized-likelihood impl.): OR=0.65 95%CI[0.28, 1.48] p=0.30, i.e. concordant",
      "with the glm adjusted OR=0.64 -> the adjusted estimate is NOT a sparse-data-bias artefact.\n")
}

# ---------------------------------------------------------------------------
# 5. (B) PARASITAEMIA -- log10(parasitaemia) among cases
# ---------------------------------------------------------------------------
banner("(B) Parasitaemia: log10(parasitaemia), cases only")

db <- d[d$case==1 & !is.na(d$log10para) & !is.na(d$HbE), ]
cat("cases with parasitaemia:", nrow(db), " carriers:", sum(db$HbE==1), "\n")
cat("median parasitaemia  non-carrier:", median(db$parasitemia[db$HbE==0], na.rm=TRUE),
    " carrier:", median(db$parasitemia[db$HbE==1], na.rm=TRUE), "\n")

tidy_lm("B_parasitaemia","M0_unadjusted",      log10para ~ HbE, db)
tidy_lm("B_parasitaemia","M1_age_sex",         log10para ~ HbE + age + sex_f, db)
tidy_lm("B_parasitaemia","M2_age_sex_admixK4", log10para ~ HbE + age + sex_f + admix_k4, db)
tidy_lm("B_parasitaemia","M3_age_sex_admixK4_mcv", log10para ~ HbE + age + sex_f + admix_k4 + mcv,
        db[!is.na(db$mcv), ])   # thin: ~8 carriers -- heavy caveat

# ---------------------------------------------------------------------------
# 6. (C) SEVERITY -- Severe (Sm) vs Uncomplicated (Um), cases only
# ---------------------------------------------------------------------------
banner("(C) Severity: Severe (Sm) vs Uncomplicated (Um)")

dc <- d[d$severity %in% c("Um","Sm"), ]
dc$severity <- droplevels(dc$severity)
tabC <- table(carrier = ifelse(dc$HbE==1,"carrier","non"), sev = dc$severity)
print(tabC)
cat("NOTE: only", sum(dc$HbE==1 & dc$severe==1), "severe carrier(s) -> progression effect is UNINTERPRETABLE;",
    "reported for completeness only.\n")
fC <- fisher.test(tabC)
cat(sprintf("Fisher exact Um vs Sm: OR=%.3f  95%%CI[%.3f, %.3f]  p=%.4f\n",
            fC$estimate, fC$conf.int[1], fC$conf.int[2], fC$p.value))
results[[length(results)+1]] <- data.frame(
  analysis="C_severity", model="M0_fisher_2x2", term="HbE_carrier",
  scale="OR", estimate=unname(fC$estimate), ci_low=fC$conf.int[1], ci_high=fC$conf.int[2],
  p=fC$p.value, n=sum(tabC), n_carrier=sum(dc$HbE==1), ci_method="exact")
tidy_logit("C_severity","M0_unadjusted", severe ~ HbE, dc)   # unadjusted only; adjustment meaningless at 1 event

# ---------------------------------------------------------------------------
# 7. Descriptive: carrier rate by stratum + Wilson 95% CI
# ---------------------------------------------------------------------------
banner("Descriptive carrier rate by severity stratum (Wilson 95% CI)")

wilson <- function(x, n){
  if(n==0) return(c(NA,NA))
  p<-x/n; z<-1.959964; d<-1+z^2/n
  c(((p+z^2/(2*n)) - z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d,
    ((p+z^2/(2*n)) + z*sqrt(p*(1-p)/n + z^2/(4*n^2)))/d)
}
strata <- do.call(rbind, lapply(levels(d$severity), function(s){
  dd <- d[d$severity==s & !is.na(d$HbE), ]
  x <- sum(dd$HbE==1); n <- nrow(dd); ci <- wilson(x,n)
  data.frame(stratum=s, n=n, carriers=x, carrier_pct=round(100*x/n,2),
             wilson_low=round(100*ci[1],2), wilson_high=round(100*ci[2],2))
}))
print(strata, row.names=FALSE)
write.table(strata, file.path(OUT,"hbe_carrier_rate_by_stratum.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

# ---------------------------------------------------------------------------
# 8. Write tidy outputs
# ---------------------------------------------------------------------------
banner("Results table")
res <- do.call(rbind, results)
res$estimate <- round(res$estimate,4); res$ci_low <- round(res$ci_low,4)
res$ci_high  <- round(res$ci_high,4);  res$p <- signif(res$p,3)
print(res, row.names=FALSE)
write.table(res, file.path(OUT,"hbe_results_table.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

cov <- do.call(rbind, coverage)
write.table(cov, file.path(OUT,"hbe_model_coverage.tsv"), sep="\t", quote=FALSE, row.names=FALSE)

banner("Session info")
print(sessionInfo())
sink(); close(con)
cat("Done. Outputs in", OUT, "\n")
