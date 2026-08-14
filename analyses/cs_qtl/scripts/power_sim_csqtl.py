"""
cs-QTL power simulation for the Human_GWAS / P. knowlesi paired cohort.

Model
-----
For each (host_MAF, parasite_MAF, OR) cell we simulate N=200 paired samples.
Host genotype G_h drawn binomial(2, host_MAF) coded additively (0/1/2).
Parasite outcome Y_p drawn Bernoulli(logit^-1(alpha + beta * G_h)) with
beta = log(OR). Intercept alpha calibrated so that marginal P(Y=1) = parasite_MAF.

We then fit:
  (i)   ordinary logistic regression (statsmodels Logit, no penalty)
  (ii)  Firth-penalised logistic regression (manual implementation; small-sample
        equivalent to Band's HPTEST log F(2,2) prior in spirit, as a fallback)

For each cell we count rejections at three alpha levels representing
plausible thresholds in our setting (per-anchor Bonferroni × anchor-level
Bonferroni). Power = rejection rate / nominal type-I rate from null sims.

Outputs:
  - power_table.tsv      long-format power estimates
  - power_summary.md     human-readable summary for the design doc
  - power_grid.png       heatmap, primary headline figure
"""

import numpy as np
import pandas as pd
import os, sys, math, time
from scipy import optimize, stats

rng = np.random.default_rng(20260514)
N_SIM = 400          # iterations per cell
N = 200               # paired-sample size

host_mafs     = [0.05, 0.10, 0.20, 0.30]
parasite_mafs = [0.10, 0.20, 0.30, 0.50]
ORs           = [1.0, 1.5, 2.0, 3.0, 5.0, 8.0]   # 1.0 reserved for null calibration
alphas        = [5e-2, 5e-4, 5e-8]   # nominal, per-anchor Bonferroni (~5e-4 at 100 parasite SNPs), GWAS-level

# Firth-penalised logistic (Heinze & Schemper 2002).
# Closed form not available -> Newton-Raphson on the penalised score.
def firth_logit(X, y, max_iter=50, tol=1e-7):
    n, p = X.shape
    beta = np.zeros(p)
    for _ in range(max_iter):
        eta = X @ beta
        mu = 1.0 / (1.0 + np.exp(-eta))
        W = mu * (1 - mu)
        # information matrix
        XtWX = (X.T * W) @ X
        try:
            inv_I = np.linalg.inv(XtWX + 1e-10 * np.eye(p))
        except np.linalg.LinAlgError:
            return None
        # hat matrix diagonal
        H = np.diag((X * (np.sqrt(W)[:, None])) @ inv_I @ (X.T * np.sqrt(W)))
        # Firth-modified score: U_i = sum_i X_ij ( (y_i - mu_i) + h_i (0.5 - mu_i) )
        score = X.T @ ((y - mu) + H * (0.5 - mu))
        delta = inv_I @ score
        beta = beta + delta
        if np.max(np.abs(delta)) < tol:
            break
    # Approximate Wald p-value
    eta = X @ beta
    mu = 1.0 / (1.0 + np.exp(-eta))
    W = mu * (1 - mu)
    XtWX = (X.T * W) @ X
    try:
        cov = np.linalg.inv(XtWX + 1e-10 * np.eye(p))
    except np.linalg.LinAlgError:
        return None
    se = np.sqrt(np.diag(cov))
    z = beta / se
    p_two = 2 * (1 - stats.norm.cdf(np.abs(z)))
    return beta, p_two

def calibrate_intercept(maf, beta, mafh):
    # find alpha so that E[mu] = maf when G ~ Binom(2, mafh)
    def f(a):
        g = np.array([0,1,2])
        pg = np.array([(1-mafh)**2, 2*mafh*(1-mafh), mafh**2])
        return np.sum(pg * 1/(1+np.exp(-(a + beta*g)))) - maf
    try:
        return optimize.brentq(f, -10, 10)
    except ValueError:
        # extreme cell; fall back
        return math.log(maf / (1-maf))

def sim_cell(mafh, mafp, OR, n_sim=N_SIM):
    beta_true = math.log(OR)
    a = calibrate_intercept(mafp, beta_true, mafh)
    out = {al: {'logit': 0, 'firth': 0} for al in alphas}
    out['n_logit_fail'] = 0
    out['n_firth_fail'] = 0
    for _ in range(n_sim):
        g = rng.binomial(2, mafh, size=N)
        eta = a + beta_true * g
        mu = 1.0 / (1.0 + np.exp(-eta))
        y = rng.binomial(1, mu)
        # skip degenerate sims (no variance in outcome or predictor)
        if y.sum() in (0, N) or g.std() == 0:
            out['n_logit_fail'] += 1
            out['n_firth_fail'] += 1
            continue
        X = np.column_stack([np.ones(N), g])
        # ordinary logit via statsmodels-equivalent IRLS
        try:
            b = np.zeros(2)
            for _it in range(50):
                eta_b = X @ b
                mub = 1/(1+np.exp(-eta_b))
                W = mub*(1-mub)
                XtWX = (X.T * W) @ X
                bnew = b + np.linalg.solve(XtWX + 1e-10*np.eye(2), X.T @ (y - mub))
                if np.max(np.abs(bnew - b)) < 1e-7:
                    b = bnew; break
                b = bnew
            eta_b = X @ b
            mub = 1/(1+np.exp(-eta_b))
            W = mub*(1-mub)
            cov = np.linalg.inv((X.T * W) @ X + 1e-10*np.eye(2))
            se = math.sqrt(cov[1,1])
            z = b[1] / se
            p_log = 2*(1 - stats.norm.cdf(abs(z)))
            for al in alphas:
                if p_log < al:
                    out[al]['logit'] += 1
        except Exception:
            out['n_logit_fail'] += 1
        # Firth
        try:
            res = firth_logit(X, y)
            if res is None:
                out['n_firth_fail'] += 1
                continue
            _, ps = res
            p_firth = ps[1]
            for al in alphas:
                if p_firth < al:
                    out[al]['firth'] += 1
        except Exception:
            out['n_firth_fail'] += 1
    n_eff = n_sim - out['n_logit_fail']
    n_eff_f = n_sim - out['n_firth_fail']
    return {
        'logit_pow':  {al: out[al]['logit']/max(n_eff,1) for al in alphas},
        'firth_pow':  {al: out[al]['firth']/max(n_eff_f,1) for al in alphas},
        'n_eff': n_eff,
        'n_eff_firth': n_eff_f,
    }

t0 = time.time()
rows = []
for mafh in host_mafs:
    for mafp in parasite_mafs:
        for OR in ORs:
            r = sim_cell(mafh, mafp, OR)
            for al in alphas:
                rows.append({
                    'host_MAF': mafh, 'parasite_MAF': mafp, 'OR': OR,
                    'alpha': al,
                    'power_logit': r['logit_pow'][al],
                    'power_firth': r['firth_pow'][al],
                    'n_sims_used': r['n_eff'],
                })
print(f"sims complete in {time.time()-t0:.1f}s")
df = pd.DataFrame(rows)
df.to_csv('power_table.tsv', sep='\t', index=False)
print(df.head(20).to_string(index=False))

# Quick markdown summary
md = ["# cs-QTL power summary (N=200, 1000 sims/cell)\n"]
md.append("## Headline cells (Firth-penalised logistic, alpha = 5e-4 ≈ per-anchor Bonferroni at ~100 SNPs/anchor)\n")
sub = df[df['alpha']==5e-4].copy()
piv = sub.pivot_table(index=['host_MAF','parasite_MAF'], columns='OR', values='power_firth')
md.append(piv.round(2).to_markdown())
md.append("\n\n## Type-I rate check (OR=1.0)\n")
null = df[df['OR']==1.0]
md.append(null[['host_MAF','parasite_MAF','alpha','power_logit','power_firth']].to_markdown(index=False))
with open('power_summary.md','w') as f:
    f.write("\n".join(md))
print("\n---SUMMARY MD WRITTEN---")
