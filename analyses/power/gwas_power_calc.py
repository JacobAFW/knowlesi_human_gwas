#!/usr/bin/env python3
"""
Statistical power analysis for the two GWAS scans in
"Human genetic risk factors of severe Plasmodium knowlesi malaria".

Two scans, three methods:

  Scan 1 - PARASITAEMIA (primary): continuous log10 parasitaemia, cases only,
           analysed with a warped linear mixed model (WarpedLMM). The warp
           renders the trait approximately standard-normal, so per-allele
           effects are expressed in trait-SD units (and, for reference,
           converted to log10-parasitaemia units and to per-SNP variance
           explained R^2).

  Scan 2 - SEVERITY (complementary): binary severe vs non-severe, cases only,
           analysed with FaST-LMM. Effect expressed as a per-allele
           (multiplicative / allelic) odds ratio.

Methods
  A. Analytic quantitative-trait power  (Scan 1)
     1-df non-central chi-square. For a per-allele effect beta (trait-SD units)
     at minor-allele frequency p, Var(g)=2p(1-p) under HWE and, taking residual
     variance = 1, the non-centrality parameter is
         NCP = N * beta^2 * 2p(1-p).
     Power = P( chi2_1(NCP) > crit ), crit = chi2_1 upper-alpha quantile.
     Per-SNP variance explained R^2 = beta^2*2p(1-p) / (1 + beta^2*2p(1-p)).

  B. Analytic case-control power  (Scan 2)
     Allelic (per-allele multiplicative) model. Control allele freq p0 = p;
     case allele freq p1 = OR*p0 / (1 - p0 + OR*p0). With A cases and U
     controls (2A, 2U alleles),
         Var(lnOR) = 1/(2A p1(1-p1)) + 1/(2U p0(1-p0)),
         NCP = (ln OR)^2 / Var(lnOR),
     Power = P( chi2_1(NCP) > crit ).

  C. Monte-Carlo simulation cross-check  (both scans)
     Scan 1: simulate genotypes g~Binom(2,p), y = beta*g + N(0,1); OLS; Wald
             chi-square = (bhat/se)^2; power = fraction > crit.
     Scan 2: simulate control minor-allele count ~ Binom(2U,p0) and case
             minor-allele count ~ Binom(2A,p1); 2x2 allelic chi-square;
             power = fraction > crit.

Author: automated analysis for J. Westaway. Deterministic (fixed seed).
"""

import numpy as np
import pandas as pd
from scipy.stats import chi2, ncx2
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

# --------------------------------------------------------------------------
# Design parameters (verified from gwas_severity_subphenotypes.tsv)
# --------------------------------------------------------------------------
N_PARA      = 1448          # cases with non-missing parasitaemia (of 1493 cases)
SD_LOG10    = 0.8718        # SD of log10(parasitaemia) in the analysed cases
N_SEVERE    = 131           # severe cases (Sm)
N_NONSEVERE = 1362          # non-severe cases (Um)

MAF_GRID    = [0.01, 0.02, 0.03, 0.05, 0.10, 0.20, 0.30, 0.50]
ALPHAS      = {"genome_wide_5e-8": 5e-8, "suggestive_1e-5": 1e-5}
POWER_TARGETS = [0.80]
SEED        = 20260820
N_SIM       = 20000         # replicates for the simulation cross-check

OUTDIR = Path(__file__).resolve().parent      # write outputs next to the script
FIGDIR = OUTDIR / "figures"
FIGDIR.mkdir(exist_ok=True)

rng = np.random.default_rng(SEED)

# --------------------------------------------------------------------------
# Core helpers
# --------------------------------------------------------------------------
def crit_value(alpha, df=1):
    return chi2.ppf(1 - alpha, df)

def power_from_ncp(ncp, alpha, df=1):
    return float(ncx2.sf(crit_value(alpha, df), df, ncp))

# ---- Scan 1: quantitative ------------------------------------------------
def ncp_quant(beta_sd, maf, n=N_PARA):
    """Non-centrality for per-allele effect beta (trait-SD units)."""
    return n * beta_sd**2 * 2 * maf * (1 - maf)

def power_quant(beta_sd, maf, alpha, n=N_PARA):
    return power_from_ncp(ncp_quant(beta_sd, maf, n), alpha)

def r2_from_beta(beta_sd, maf):
    v = beta_sd**2 * 2 * maf * (1 - maf)
    return v / (1 + v)

def mde_beta_quant(maf, alpha, target, n=N_PARA):
    """Minimum detectable per-allele effect (trait-SD units) at given power."""
    f = lambda b: power_quant(b, maf, alpha, n) - target
    return brentq(f, 1e-6, 5.0, xtol=1e-8)

# ---- Scan 2: case-control ------------------------------------------------
def case_af(OR, p0):
    return OR * p0 / (1 - p0 + OR * p0)

def ncp_cc(OR, p0, a=N_SEVERE, u=N_NONSEVERE):
    """Non-centrality of the 1-df allelic Pearson chi-square, computed from the
    expected 2x2 allele-count table under the alternative. This is the standard
    GWAS-power noncentrality and matches the Pearson allelic test used in the
    simulation (more accurate at extreme MAF than the Wald-lnOR approximation)."""
    p1 = case_af(OR, p0)
    o11, o12 = 2 * a * p1, 2 * a * (1 - p1)      # case: minor, major alleles
    o21, o22 = 2 * u * p0, 2 * u * (1 - p0)      # control: minor, major alleles
    tot = 2 * a + 2 * u
    r1, r2 = 2 * a, 2 * u
    c1, c2 = o11 + o21, o12 + o22
    e11 = r1 * c1 / tot
    e12 = r1 * c2 / tot
    e21 = r2 * c1 / tot
    e22 = r2 * c2 / tot
    return ((o11-e11)**2/e11 + (o12-e12)**2/e12 +
            (o21-e21)**2/e21 + (o22-e22)**2/e22)

def power_cc(OR, p0, alpha, a=N_SEVERE, u=N_NONSEVERE):
    return power_from_ncp(ncp_cc(OR, p0, a, u), alpha)

def mde_or_cc(p0, alpha, target, a=N_SEVERE, u=N_NONSEVERE):
    """Minimum detectable OR (>1) at given power."""
    f = lambda orr: power_cc(orr, p0, alpha, a, u) - target
    return brentq(f, 1.0 + 1e-6, 50.0, xtol=1e-6)

# --------------------------------------------------------------------------
# Method C: simulation
# --------------------------------------------------------------------------
def sim_power_quant(beta_sd, maf, alpha, n=N_PARA, nsim=N_SIM, chunk=5000):
    """Vectorised OLS Wald simulation using sufficient statistics only
    (no n-wide residual matrix). Wald chi-square for simple OLS equals the
    squared t-statistic:  t^2 = (n-2) * R^2 / (1 - R^2),
    R^2 = Sgy^2 / (Sgg * Syy)."""
    cv = crit_value(alpha)
    hits = 0
    done = 0
    while done < nsim:
        m = min(chunk, nsim - done)
        G = rng.binomial(2, maf, size=(m, n)).astype(float)
        Y = beta_sd * G + rng.standard_normal((m, n))
        gc = G - G.mean(1, keepdims=True)
        yc = Y - Y.mean(1, keepdims=True)
        Sgg = (gc * gc).sum(1)
        Sgy = (gc * yc).sum(1)
        Syy = (yc * yc).sum(1)
        ok = (Sgg > 0) & (Syy > 0)
        R2 = np.where(ok, Sgy**2 / np.where(ok, Sgg * Syy, 1.0), 0.0)
        R2 = np.clip(R2, 0, 1 - 1e-12)
        wald = (n - 2) * R2 / (1 - R2)
        hits += int((wald[ok] > cv).sum())
        done += m
    return hits / nsim

def sim_power_cc(OR, p0, alpha, a=N_SEVERE, u=N_NONSEVERE, nsim=40000):
    """Vectorised allelic Pearson chi-square simulation."""
    cv = crit_value(alpha)
    p1 = case_af(OR, p0)
    d = rng.binomial(2 * a, p1, size=nsim).astype(float)   # case minor count
    c = rng.binomial(2 * u, p0, size=nsim).astype(float)   # control minor count
    n11, n12 = d, 2 * a - d
    n21, n22 = c, 2 * u - c
    tot = 2 * a + 2 * u
    r1, r2 = 2 * a, 2 * u
    cc1 = n11 + n21
    cc2 = n12 + n22
    ok = (cc1 > 0) & (cc2 > 0)
    e11 = r1 * cc1 / tot
    e12 = r1 * cc2 / tot
    e21 = r2 * cc1 / tot
    e22 = r2 * cc2 / tot
    with np.errstate(divide="ignore", invalid="ignore"):
        x2 = ((n11-e11)**2/e11 + (n12-e12)**2/e12 +
              (n21-e21)**2/e21 + (n22-e22)**2/e22)
    x2 = np.where(ok, x2, 0.0)
    return float((x2 > cv).sum()) / nsim

def sim_mde_quant(maf, alpha, target, n=N_PARA, nsim=12000):
    """Simulation-based minimum detectable per-allele effect (SD units)."""
    lo, hi = 1e-3, 5.0
    for _ in range(17):
        mid = 0.5 * (lo + hi)
        if sim_power_quant(mid, maf, alpha, n, nsim) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

def sim_mde_or_cc(p0, alpha, target, a=N_SEVERE, u=N_NONSEVERE, nsim=60000):
    """Simulation-based minimum detectable OR (>1)."""
    lo, hi = 1.0 + 1e-6, 60.0
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        if sim_power_cc(mid, p0, alpha, a, u, nsim) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)

# --------------------------------------------------------------------------
# Build result tables
# --------------------------------------------------------------------------
def build_quant_table():
    rows = []
    for aname, alpha in ALPHAS.items():
        for maf in MAF_GRID:
            for tgt in POWER_TARGETS:
                b = mde_beta_quant(maf, alpha, tgt)          # analytic
                r2 = r2_from_beta(b, maf)
                sp = sim_power_quant(b, maf, alpha)          # sim power at analytic MDE
                b_sim = sim_mde_quant(maf, alpha, tgt)       # simulation-based MDE
                rows.append(dict(
                    alpha_label=aname, alpha=alpha, maf=maf, power_target=tgt,
                    mde_beta_sd_analytic=b,
                    mde_beta_sd_sim=b_sim,
                    mde_beta_log10para_analytic=b * SD_LOG10,
                    mde_R2_pct_analytic=100 * r2,
                    sim_power_at_analytic_mde=sp,
                ))
    return pd.DataFrame(rows)

def build_cc_table():
    rows = []
    for aname, alpha in ALPHAS.items():
        for maf in MAF_GRID:
            for tgt in POWER_TARGETS:
                orr = mde_or_cc(maf, alpha, tgt)             # analytic
                sp = sim_power_cc(orr, maf, alpha)           # sim power at analytic MDE
                or_sim = sim_mde_or_cc(maf, alpha, tgt)      # simulation-based MDE
                rows.append(dict(
                    alpha_label=aname, alpha=alpha, maf=maf, power_target=tgt,
                    mde_OR_analytic=orr,
                    mde_OR_sim=or_sim,
                    case_af_at_analytic_mde=case_af(orr, maf),
                    sim_power_at_analytic_mde=sp,
                ))
    return pd.DataFrame(rows)

# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------
def fig_power_curves_quant(alpha=5e-8):
    betas = np.linspace(0, 0.6, 200)
    plt.figure(figsize=(7, 5))
    for maf in [0.01, 0.03, 0.05, 0.10, 0.30, 0.50]:
        pw = [power_quant(b, maf, alpha) for b in betas]
        plt.plot(betas, pw, label=f"MAF {maf:g}")
    plt.axhline(0.8, ls="--", c="grey", lw=1)
    plt.xlabel("Per-allele effect (trait SD units)")
    plt.ylabel("Power")
    plt.title(f"Parasitaemia scan (N={N_PARA}), alpha={alpha:g}")
    plt.legend(title="MAF", fontsize=8)
    plt.tight_layout()
    plt.savefig(FIGDIR / "fig1_parasitaemia_power_curves.png", dpi=150)
    plt.close()

def fig_mde_quant():
    mafs = np.linspace(0.01, 0.5, 100)
    plt.figure(figsize=(7, 5))
    for aname, alpha in ALPHAS.items():
        mde = [mde_beta_quant(m, alpha, 0.8) for m in mafs]
        plt.plot(mafs, mde, label=aname)
    plt.xlabel("Minor-allele frequency")
    plt.ylabel("Min. detectable per-allele effect (SD units), 80% power")
    plt.title(f"Parasitaemia scan (N={N_PARA})")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(FIGDIR / "fig2_parasitaemia_mde_vs_maf.png", dpi=150)
    plt.close()

def fig_power_curves_cc(alpha=5e-8):
    ors = np.linspace(1.0, 3.5, 200)
    plt.figure(figsize=(7, 5))
    for maf in [0.05, 0.10, 0.20, 0.30, 0.50]:
        pw = [power_cc(o, maf, alpha) for o in ors]
        plt.plot(ors, pw, label=f"MAF {maf:g}")
    plt.axhline(0.8, ls="--", c="grey", lw=1)
    plt.xlabel("Per-allele odds ratio")
    plt.ylabel("Power")
    plt.title(f"Severity scan ({N_SEVERE} severe vs {N_NONSEVERE} non-severe), alpha={alpha:g}")
    plt.legend(title="MAF", fontsize=8)
    plt.tight_layout()
    plt.savefig(FIGDIR / "fig3_severity_power_curves.png", dpi=150)
    plt.close()

def fig_mde_cc():
    mafs = np.linspace(0.01, 0.5, 100)
    plt.figure(figsize=(7, 5))
    for aname, alpha in ALPHAS.items():
        mde = [mde_or_cc(m, alpha, 0.8) for m in mafs]
        plt.plot(mafs, mde, label=aname)
    plt.xlabel("Minor-allele frequency")
    plt.ylabel("Min. detectable per-allele OR, 80% power")
    plt.title(f"Severity scan ({N_SEVERE} severe vs {N_NONSEVERE} non-severe)")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(FIGDIR / "fig4_severity_mde_vs_maf.png", dpi=150)
    plt.close()

# --------------------------------------------------------------------------
def main():
    quant = build_quant_table()
    cc = build_cc_table()

    quant.to_csv(OUTDIR / "results_parasitaemia_quant.csv", index=False)
    cc.to_csv(OUTDIR / "results_severity_casecontrol.csv", index=False)

    with pd.ExcelWriter(OUTDIR / "power_calc_results.xlsx") as xl:
        quant.round(4).to_excel(xl, sheet_name="parasitaemia_quant", index=False)
        cc.round(4).to_excel(xl, sheet_name="severity_casecontrol", index=False)
        meta = pd.DataFrame({
            "parameter": ["N_parasitaemia", "SD_log10_parasitaemia",
                          "N_severe", "N_nonsevere", "N_sim_replicates", "seed"],
            "value": [N_PARA, SD_LOG10, N_SEVERE, N_NONSEVERE, N_SIM, SEED],
        })
        meta.to_excel(xl, sheet_name="design_parameters", index=False)

    fig_power_curves_quant()
    fig_mde_quant()
    fig_power_curves_cc()
    fig_mde_cc()

    # print a compact summary at alpha=5e-8, 80% power
    print("\n=== PARASITAEMIA (continuous, N=%d), 80%% power, alpha=5e-8 ===" % N_PARA)
    sub = quant[(quant.alpha == 5e-8)]
    print(sub[["maf", "mde_beta_sd_analytic", "mde_beta_sd_sim",
               "mde_beta_log10para_analytic", "mde_R2_pct_analytic",
               "sim_power_at_analytic_mde"]].round(4).to_string(index=False))
    print("\n=== SEVERITY (131 vs 1362), 80% power, alpha=5e-8 ===")
    subc = cc[(cc.alpha == 5e-8)]
    print(subc[["maf", "mde_OR_analytic", "mde_OR_sim",
                "case_af_at_analytic_mde", "sim_power_at_analytic_mde"]].round(4).to_string(index=False))

    # agreement: analytic-vs-simulation MDE, common vs rare variants
    for label, df, ca, cs in [("quant", quant, "mde_beta_sd_analytic", "mde_beta_sd_sim"),
                              ("cc", cc, "mde_OR_analytic", "mde_OR_sim")]:
        g = df[df.alpha == 5e-8]
        common = g[g.maf >= 0.05]
        rel = ((common[ca] - common[cs]).abs() / common[cs]).max()
        print("\n%s alpha=5e-8: max relative analytic-vs-sim MDE gap at MAF>=0.05 = %.1f%%"
              % (label, 100 * rel))


if __name__ == "__main__":
    main()
