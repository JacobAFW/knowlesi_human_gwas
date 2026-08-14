# fastlmm_subpheno.py — sub-phenotype variant of fastlmm_hg_updated.py
# ---------------------------------------------------------------------------
# IDENTICAL to fastlmm_hg_updated.py's COVAR model (age+sex, linreg + K0 mixed
# model), with the basic (no-covar) and hba blocks REMOVED — the severity
# sub-phenotype scans are one model per phenotype (Sm-with-criterion vs Um,
# age+sex covariates), matching the main covar severity scan exactly.
#
# Input filenames are the SAME fixed names the original expects, so the outer
# loop (severity_subphenotype_gwas.Rmd §5) stages each phenotype's files under
# these names, runs this script, then archives the outputs per phenotype:
#   fastLMM_covar.bed / .bim / .fam      test SNPs
#   fastLMM_covar_clean.fam              FID/IID/pheno  (pheno: 3=case, 2=Um)
#   fastLMM_covar_ld.bed                 LD-pruned k0 (kinship) SNPs
#   multi_column_covar.fam               FID/IID/age/sex  (reused from main run)
# Output filenames are UNCHANGED from the original (so downstream is untouched):
#   testing_covar.tsv        (linreg)
#   testing_K0_ld_covar.tsv  (mixed model — the one the manuscript reports)
import pandas as pd  # type: ignore
from fastlmm.association import single_snp, single_snp_linreg  # type: ignore

bed_path_covar   = 'fastLMM_covar.bed'
pheno_path_covar = 'fastLMM_covar_clean.fam'
ld_bed_covar     = 'fastLMM_covar_ld.bed'
covar_path_covar = 'multi_column_covar.fam'

# Covariate model (age + sex) — identical calls/outputs to fastlmm_hg_updated.py
print("# Model: Linear Regression with Covariates")
gwas_results = single_snp_linreg(bed_path_covar, pheno_path_covar, covar=covar_path_covar, count_A1=True)
gwas_results.to_csv('testing_covar.tsv', sep='\t')

print("# Model: Mixed Model (Distance Matrix) with Covariates")
gwas_results = single_snp(bed_path_covar, pheno_path_covar, K0=ld_bed_covar, covar=covar_path_covar,
                          count_A1=True).sort_values('PValue')
gwas_results.to_csv('testing_K0_ld_covar.tsv', sep='\t')
