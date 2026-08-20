# Statistical power of the *P. knowlesi* host GWAS scans

**Analysis for:** J. Westaway — "Human genetic risk factors of severe *Plasmodium knowlesi* malaria"
**Date:** 2026-08-20
**Script:** `gwas_power_calc.py` (deterministic, seed 20260820). Running it regenerates the results tables (`power_calc_results.xlsx`, `results_*.csv`) and figures (`figures/fig1–4.png`); per this repository's code-only policy those outputs are not tracked here.

## Purpose

A retrospective power calculation for the two association scans in the manuscript: the primary continuous **parasitaemia** scan and the complementary binary **severity** scan. It reports, for each scan, the minimum effect detectable at 80% power across the allele-frequency range and the two significance thresholds used in the paper.

## Inputs (verified from the analysis data, not assumed)

The sample sizes and trait scale were taken directly from `gwas_severity_subphenotypes.tsv`:

- **Parasitaemia scan** — continuous log₁₀ parasitaemia, cases only, **N = 1,448** (cases with non-missing parasitaemia, of 1,493). The trait is analysed with a warped linear mixed model, which renders it approximately standard normal; effects are therefore expressed in **trait-SD units** (SD of raw log₁₀ parasitaemia = 0.872, used only to convert SD-units back to log₁₀ units).
- **Severity scan** — binary, **131 severe vs 1,362 non-severe** (1,493 total). Effect expressed as a per-allele (allelic, multiplicative) **odds ratio**.
- **Thresholds** — genome-wide α = 5 × 10⁻⁸ (primary) and suggestive α = 1 × 10⁻⁵.
- **MAF grid** — 0.01 to 0.50, spanning the paper's MAF ≥ 1/3/5% tiers.

## Methods (three, cross-validating)

Because the paper has two trait types, power was computed with two analytic frameworks plus a shared simulation check:

1. **Analytic quantitative-trait power** (parasitaemia). One-degree-of-freedom non-central χ²; for a per-allele effect β (SD units) at MAF *p*, non-centrality NCP = N·β²·2*p*(1−*p*), and per-SNP variance explained *R*² = β²·2*p*(1−*p*)/(1+β²·2*p*(1−*p*)).
2. **Analytic case-control power** (severity). Allelic model; case allele frequency derived from the OR, with the χ² non-centrality computed from the expected 2×2 allele-count table (131 vs 1,362 cases/controls → 262 vs 2,724 alleles).
3. **Monte-Carlo simulation** (both). Genotypes and phenotypes simulated under each model, the actual association test run per replicate (OLS Wald for parasitaemia, allelic Pearson χ² for severity), and power taken as the fraction exceeding the critical value. This is the empirical ground truth and is used both to validate the analytic numbers and, for severity, to provide the authoritative minimum detectable OR.

The analysis was **independently re-implemented from scratch** (separate code, R/Python) as a check: it reproduced every analytic MDE to ≤ 0.1% and every simulation MDE to ≤ 0.5% (**REPLICATED**), and a separate adversarial review re-derived the key values by hand and re-ran the script to byte-identical output.

## Results — genome-wide significance (α = 5 × 10⁻⁸, 80% power)

**Parasitaemia (continuous, N = 1,448).** Minimum detectable per-allele effect:

| MAF | β (SD units) | β (log₁₀ units) | Variance explained *R*² |
|-----|-------------|-----------------|--------------------------|
| 0.01 | 1.18 | 1.02 | 2.66% |
| 0.03 | 0.69 | 0.60 | 2.66% |
| 0.05 | 0.54 | 0.47 | 2.66% |
| 0.10 | 0.39 | 0.34 | 2.66% |
| 0.20 | 0.29 | 0.25 | 2.66% |
| 0.30 | 0.26 | 0.22 | 2.66% |
| 0.50 | 0.23 | 0.20 | 2.66% |

The variance-explained threshold is constant at **2.66%** — at this N and α, an SNP explaining ≥ ~2.7% of parasitaemia variance is detectable at 80% power regardless of frequency. Analytic and simulation MDEs agree to < 1% for MAF ≥ 0.05.

**Severity (binary, 131 vs 1,362).** Minimum detectable per-allele OR:

| MAF | OR (analytic) | OR (simulation, authoritative) |
|-----|---------------|-------------------------------|
| 0.01 | 6.12 | 6.81 |
| 0.03 | 3.86 | 4.10 |
| 0.05 | 3.23 | 3.40 |
| 0.10 | 2.66 | 2.74 |
| 0.20 | 2.32 | 2.36 |
| 0.30 | 2.24 | 2.25 |
| 0.50 | 2.37 | 2.35 |

At the suggestive threshold (1 × 10⁻⁵) the corresponding common-variant figures fall to *R*² ≈ 1.87% for parasitaemia and OR ≈ 2.0 for severity (full grid in the workbook).

## Interpretation

The **primary parasitaemia scan is well powered for common variants of modest effect**: at MAF ≥ 0.1 it detects per-allele effects of ≤ ~0.4 trait SD (≤ ~2.7% of variance) at genome-wide significance, which is why it recovers the majority of the association signal. Power falls off steeply below MAF 0.05 — a MAF 1% variant needs an implausibly large ~1.2-SD per-allele effect — which is the quantitative basis for treating the MAF ≥ 1% tier as exploratory and the heavy upper tail there as instability rather than signal.

The **severity scan is the smaller, nested scan and is powered only for common, large-effect variants**: OR ≈ 2.3–2.7 at MAF ≥ 0.1, rising above 3–7 for rarer alleles. With only 131 severe cases it cannot detect the modest ORs typical of complex-trait loci, consistent with severity contributing fewer independent loci than parasitaemia and with parasitaemia recovering the severity signal plus more.

A methodological note for the case-control scan: the analytic (expected-table) OR is **mildly optimistic at low MAF** — at MAF 0.01 the closed form implies OR 6.12 but the simulation requires 6.81, because with only ~15 minor alleles among 131 severe cases at MAF 1% the large-sample χ² approximation breaks down. At MAF ≥ 0.2 the two agree to within ~2%. The simulation column is therefore the one to quote for severity.

## Suggested text for the manuscript

**Methods (paste-ready):**

> Statistical power was evaluated for both scans by non-central χ² approximation and confirmed by Monte-Carlo simulation (20,000–60,000 replicates). For the continuous parasitaemia scan (N = 1,448), power was computed for a per-allele effect at minor-allele frequency *p* as a one-degree-of-freedom test with non-centrality N·β²·2*p*(1−*p*); for the binary severity scan (131 severe, 1,362 non-severe), power was computed for a per-allele odds ratio under an allelic model from the expected 2×2 allele-count table. Power was assessed at the genome-wide (5 × 10⁻⁸) and suggestive (1 × 10⁻⁵) thresholds across minor-allele frequencies from 1% to 50%.

**Results (paste-ready):**

> At genome-wide significance and 80% power, the parasitaemia scan could detect common variants (MAF ≥ 0.1) with per-allele effects of 0.4 trait standard deviations or larger, corresponding to ~2.7% of trait variance, but was underpowered for variants below 5% frequency. The severity scan, with 131 severe cases, was powered only for common variants of large effect (per-allele odds ratio ≈ 2.3–2.7 at MAF ≥ 0.1).

## Caveats

The calculation uses the standard single-SNP linear/logistic approximation to the mixed models actually fitted (WarpedLMM, FaST-LMM); the polygenic random effect and covariates change per-SNP power only marginally, so these are slightly optimistic upper bounds on the true LMM power. Imputation uncertainty (variants are dosage-called) is not modelled and would modestly reduce power for poorly-imputed low-frequency variants. Effects are per-allele under an additive/multiplicative model; dominance or recessive models are not considered. The parasitaemia effect scale assumes the warp yields an approximately standard-normal trait, which the WarpedLMM transformation is designed to achieve.

## Reproducibility

`gwas_power_calc.py` is self-contained (numpy/scipy/pandas/matplotlib), deterministic (seed 20260820), and regenerates every table and figure. Inputs are the four constants at the top of the script (N_PARA, SD_LOG10, N_SEVERE, N_NONSEVERE), sourced as above. Independent re-implementation replicated all reported numbers.
