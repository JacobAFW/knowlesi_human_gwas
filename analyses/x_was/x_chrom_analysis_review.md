# x-WAS Script Review
## x_chrom_analysis.Rmd → x_chrom_analysis_v2.Rmd
**Reviewed:** April 2026  
**Reviewer:** Claude (pre-run audit, not HPC execution)

---

## What was done

Read the full script and cross-referenced against: (1) the autosomal imputation pipeline (`imputation_1000G.Rmd`) to understand the Minimac4/DosageConvertor/PLINK conventions already established; (2) REGENIE documentation for step 1/2 requirements and X chromosome model flags; (3) SHAPEIT5 documentation for reference panel and sex-aware phasing requirements; (4) Minimac4 documentation for reference compression and output format.

The R epidemiology and figure sections are correct and unchanged in v2.

---

## Issue Summary

Issues are graded: **Critical** (will fail or produce wrong results), **Major** (degrades analysis quality meaningfully), **Minor** (best practice / clarity).

---

### CRITICAL

**C1. `{bash,eval}` — missing `=F` (QC section, line 589)**  
The QC chunk header was `{bash,eval}` rather than `{bash,eval=F}`. As written, this chunk would execute when knitting the document, fail immediately on non-existent files, and halt the render. Fixed in v2.

---

**C2. REGENIE step 1 run on X chromosome only**  
This is the most important methodological error. REGENIE's two-step design uses step 1 to compute a leave-one-chromosome-out (LOCO) whole-genome ridge regression — its purpose is to estimate the polygenic background and correct for population stratification using all genomic data. Running step 1 on only the X chromosome (~5% of the genome) is architecturally wrong: the LOCO prediction will be near-meaningless, and population structure correction will be inadequate. Step 1 must use the full autosomal LD-pruned PLINK dataset from the main GWAS pipeline (the `fastLMM_ld` or equivalent bed/bim/fam files). **Fixed in v2** — step 1 now uses the `$AUTOSOMAL_PLINK` variable pointing to the existing autosomal data. You will need to confirm the correct prefix.

---

**C3. REGENIE missing `--bt` (binary trait) flag**  
Without `--bt`, REGENIE runs a linear model for both steps. The phenotype here is binary case-control (severe vs non-severe malaria), for which linear modelling is methodologically inappropriate. `--bt` is required in step 1 and step 2. **Fixed in v2.**

---

**C4. DosageConvertor outputs PLINK1 format; REGENIE `--pgen` expects PLINK2**  
The script ran DosageConvertor with `--type plink --format 1`, which produces a `.plink.dosage.gz` + `.fam` + `.map` (PLINK1 dosage format), then passed `--pgen imputed_1000g_chrX` directly to REGENIE. REGENIE's `--pgen` flag requires PLINK2 binary format (`.pgen/.psam/.pvar`). This would cause REGENIE to fail with a file format error. The autosomal pipeline correctly handles this with an intermediate `plink2 --import-dosage ... --make-pgen` step (line 500 of `imputation_1000G.Rmd`) — the same step was absent from the X-WAS script. **Fixed in v2** — `plink2 --import-dosage ... --make-pgen` added after DosageConvertor.

---

**C5. SHAPEIT5 missing `--reference` flag across all three regions**  
All three SHAPEIT5 calls (PAR1, nonPAR, PAR2) were missing the `--reference` argument. Without a reference panel, SHAPEIT5 phases study-only samples. For a cohort of likely N=300–500 individuals, reference-free phasing will produce substantially lower-quality haplotypes — particularly for low-MAF variants that are sparse in a small cohort. Since imputation quality is directly downstream of phasing quality, this error would degrade the entire x-WAS (worst case: many imputed variants with R² <0.3 that slip through if there's also no R² filter). The reference VCFs were already correctly extracted for all three regions in the script (`chrX_PAR1.ref.vcf.gz` etc.) but never connected to SHAPEIT5. **Fixed in v2** — `--reference chrX_REGION.ref.vcf.gz` added to all three calls.

---

**C6. Reference panel BCF never created for Minimac4**  
The Minimac4 reference compression commands used `1000g_phasing/phased_chrX_PAR1.bcf` (and equivalent for nonPAR and PAR2) as input. These files do not exist and are never created in the script. The extracted 1000G reference VCFs (`chrX_PAR1.ref.vcf.gz` etc.) need to be converted to BCF format first — the 1000G data is already phased, so no re-phasing is needed, just a format conversion. **Fixed in v2** — added `bcftools convert -Ob` steps to produce the BCF files before Minimac4 compression.

---

### MAJOR

**M1. No imputation R² filter before GWAS**  
After merging the three imputed regions, there was no quality filter on imputation accuracy. Minimac4 outputs an `R2` field in the INFO column; standard practice is to filter to R²≥0.3 before any GWAS, and R²≥0.8 for a stringent discovery analysis. Without this, poorly imputed variants will be tested and inflate false positive rates, particularly in the PAR regions where the reference panel coverage relative to the array may be lower. **Fixed in v2** — `bcftools filter -i 'INFO/R2 >= 0.3'` step added post-merge; `--r2Filter 0.3` also added to DosageConvertor as a second-pass filter.

---

**M2. `males.txt` and `females.txt` never created**  
The sex-stratified REGENIE step 2 runs reference `--keep males.txt` and `--keep females.txt`, but these files are never generated in the script. REGENIE will fail on those runs with a "file not found" error. **Fixed in v2** — `awk` commands added to extract male/female sample IDs from the `.psam` file into these lists.

---

**M3. `--xchr-model 1` missing from REGENIE step 2**  
For non-PAR X variants in males, hemizygous genotypes have a dosage of 0 or 1, while diploid female genotypes have dosage 0, 1, or 2. Without `--xchr-model 1`, REGENIE applies its default diploid model to all samples, which misscales male dosage by a factor of 2 relative to females. `--xchr-model 1` scales male non-PAR dosage to the 0–1 range (halved), making it comparable to the female 0–2 scale in a per-allele model. This flag is specifically designed for X chromosome GWAS and affects the validity of the test statistics for non-PAR variants. **Fixed in v2** — added to both combined and sex-stratified step 2 commands.

---

**M4. Sex as covariate in sex-stratified models**  
The covariate file includes sex (`FID IID age sex PC1..PC5`). In the combined analysis this is correct. In the males-only and females-only stratified runs, including sex as a covariate adds a constant column (all 1 or all 2), which will cause a rank deficiency error or silent covariate removal in REGENIE. **Fixed in v2** — sex-stratified runs now reference `covariates_nosex.txt` (to be created by you: FID IID age PC1..PC5). Added a `[USER ACTION REQUIRED]` note.

---

### MINOR

**m1. Input VCF placeholder `input.vcf.gz`**  
The original had a visible `**WHAT IS THE INPUT VCF HERE?**` note and `input.vcf.gz` placeholder. Replaced in v2 with `$STUDY_VCF` defined in the header using the path pattern from the main pipeline (`reccomended_annotated.vcf.gz`). Verify this is the right file — it should be the post-APT-QC normalised VCF restricted to GWAS-passing samples.

**m2. Map file path placeholder**  
`/g/data/.../chrX.b38.gmap.gz` needs the actual path. SHAPEIT5 genetic maps for GRCh38 are typically distributed with SHAPEIT5 or available from shapeit.fr. Added as `$GMAP_CHRX` in v2 header with a `[USER ACTION REQUIRED]` note.

**m3. `--firth --approx` not present in REGENIE**  
For binary traits, REGENIE recommends Firth logistic regression to handle case-control imbalance and rare variant instability. `--firth --approx` applies the approximate Firth correction efficiently. Given the x-WAS will test many imputed variants at lower MAF than the array, this is particularly relevant. **Added in v2.**

**m4. `source regenie/bin/activate` placed in wrong section**  
This was in the 1000G download section (line 546), far from where REGENIE is actually used. Easy to miss when stepping through the script. **Moved in v2** to immediately before the REGENIE section.

**m5. `--thread` missing from SHAPEIT5**  
No parallelism specified for SHAPEIT5. Added `--thread 10` in v2 to match the Minimac4 `--threads 10` convention in the rest of the script.

**m6. Redundant `bcftools index` (line 695)**  
The combined imputed VCF is indexed at line 685 and again at line 695 before DosageConvertor. The second call is harmless but unnecessary. Left as-is in v2 since it doesn't cause problems.

**m7. Male hemizygous encoding check**  
There is no verification that the APT-exported VCF correctly encodes male non-PAR X genotypes as hemizygous (`0` or `1`) rather than diploid (`0/0`, `0/1`, `1/1`). Added a `bcftools stats` check in v2 to inspect male heterozygosity in non-PAR X — if males show substantial `nHet`, a `--set-hh-missing` step will be needed in PLINK2 before REGENIE. Added note and `set-hh-missing` step.

---

## Changes Made in v2 (Section by Section)

| Section | Change |
|---|---|
| **Header** | Added `$STUDY_VCF`, `$AUTOSOMAL_PLINK`, `$GMAP_CHRX` variable definitions with `[USER ACTION REQUIRED]` notes; SHAPEIT5/REGENIE path notes |
| **1000G section** | Removed misplaced `source regenie/bin/activate` |
| **Extract chrX** | Replaced `input.vcf.gz`/`reference.vcf.gz` with `$STUDY_VCF`/`$REF_VCF_CHRX`; added `bcftools index` for split region files |
| **QC** | Fixed `{bash,eval}` → `{bash,eval=F}`; added hemizygosity check; added `--update-sex` step; added `--set-hh-missing` step |
| **SHAPEIT5** | Added `--reference` to all three calls; added `--thread 10`; added sex_file.txt generation note |
| **New section** | Added 1000G reference BCF conversion (`bcftools convert`) — was missing entirely |
| **Post-merge** | Added R² filter (`bcftools filter INFO/R2>=0.3`) |
| **DosageConvertor** | Added `--r2Filter 0.3`; changed input to R²-filtered VCF |
| **New section** | Added `plink2 --import-dosage --make-pgen` to produce pgen format; added `--update-sex` |
| **New section** | Added `males.txt`/`females.txt` creation from psam |
| **REGENIE step 1** | Changed input from X-only to `$AUTOSOMAL_PLINK` (autosomal data); added `--bt` |
| **REGENIE step 2** | Added `--bt`, `--firth --approx`, `--xchr-model 1`; moved `source regenie` here |
| **Sex-stratified step 2** | Added `--bt`, `--firth --approx`, `--xchr-model 1`; changed to `covariates_nosex.txt` |

---

## Files That Need to Be Created Before Running (User Action Required)

1. `sex_update.txt` — FID, IID, SEX (1=male, 2=female in PLINK coding) for all samples; derive from `gwas_metadata.tsv`
2. `sex_file.txt` — sample IDs + M/F for SHAPEIT5; derive from `gwas_metadata.tsv`; verify sample IDs match VCF headers exactly
3. `covariates_nosex.txt` — as `covariates.txt` but without the sex column; for sex-stratified REGENIE runs
4. `phenotype.txt` — should already exist from main GWAS pipeline; verify format matches REGENIE requirements (FID IID PHENO, coded 1=control, 2=case for `--bt`)

## Confirm Before Running

- `$AUTOSOMAL_PLINK` prefix points to the correct LD-pruned bed/bim/fam from main GWAS
- `$STUDY_VCF` is the post-QC, normalised, sample-filtered array VCF
- `$GMAP_CHRX` path exists on Gadi
- 1000G chrX VCF filename (`REF_VCF_CHRX`) — the chrX file uses `eagle2-phased` rather than `shapeit2-duohmm-phased` like the autosomes; confirm the exact filename

---

## Methods Note for Manuscript

The x-WAS methodology can be described as follows (subject to confirming the above):

> Chromosome X variants were phased separately for the pseudoautosomal (PAR1: X:10,000–2,781,479; PAR2: X:155,701,383–156,030,895) and non-pseudoautosomal (nonPAR: X:2,781,480–155,701,382) regions using SHAPEIT5 (phase_common) with the 1000 Genomes Project high-coverage phased genomes as a reference panel, and with sex-aware phasing applied in the nonPAR region. Imputation was performed region-wise with Minimac4 v4.1.6 using the same 1000 Genomes reference panel, and imputed variants with R² <0.3 were excluded. X chromosome association testing was performed using REGENIE (v[VERSION]) in a two-step design: step 1 used the full LD-pruned autosomal genotype data to estimate polygenic predictions; step 2 tested X chromosome variants against binary disease severity (severe vs. non-severe) using Firth logistic regression. Male non-pseudoautosomal dosage was scaled to the 0–1 range (--xchr-model 1) to ensure comparability with the female diploid 0–2 scale. Sex-stratified analyses were conducted separately for male and female participants.
