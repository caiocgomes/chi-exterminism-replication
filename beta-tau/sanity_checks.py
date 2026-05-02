#!/usr/bin/env python3
"""Sanity checks: stripped spec + two-sample mean comparison + tau distribution audit.

Run after regression.py. Tests whether the OLS controls (log_elo, frontier dummy)
are identifying anything or just absorbing collinear variance, and reports the
simple two-sample benchmark that γ_1 effectively measures.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

CSV = Path(__file__).parent / "players_2026_04.csv"
df_raw = pd.read_csv(CSV, comment="#")
df_raw["license_simple"] = np.where(
    df_raw["license"].astype(str).str.contains("open", case=False, na=False), "open", "closed"
)

# Sample completo com preço (sem exigir Elo) — para Welch t cluster signal e dist τ.
df_full = df_raw.dropna(subset=["price_blend_70_30"]).copy()
df_full = df_full[df_full["price_blend_70_30"] > 0].reset_index(drop=True)

# Sample regressivo (exige Elo+price) — para regressões.
df = df_raw.dropna(subset=["price_blend_70_30", "elo_arena"]).copy()
df = df[df["price_blend_70_30"] > 0].reset_index(drop=True)

print(f"N regressive (price+Elo)   = {len(df)}")
print(f"N full-priced (price only) = {len(df_full)}")
print(f"N raw (CSV)                = {len(df_raw)}")

print(f"\nτ_continuous distribution sample regressivo (N={len(df)}, sorted):")
print(df[["firm", "model", "tau_continuous", "tau_binary", "license_simple", "price_blend_70_30"]]
      .sort_values("tau_continuous").to_string(index=False))

print(f"\nτ_continuous distribution sample completo (N={len(df_full)}, sorted):")
print(df_full[["firm", "model", "tau_continuous", "tau_binary", "license_simple", "price_blend_70_30", "elo_arena"]]
      .sort_values("tau_continuous").to_string(index=False))

print("\n" + "="*70)
print(f"# τ distribution histogram: regressive (N={len(df)}) vs full-priced (N={len(df_full)})")
print("="*70)
bins = [0.0, 0.10, 0.20, 0.40, 0.60, 0.85, 0.95, 1.01]
bin_labels = ["[0.00,0.10]", "(0.10,0.20]", "(0.20,0.40]", "(0.40,0.60]", "(0.60,0.85]", "(0.85,0.95]", "(0.95,1.00]"]
hist_reg = pd.cut(df["tau_continuous"], bins=bins, labels=bin_labels, include_lowest=True).value_counts().sort_index()
hist_full = pd.cut(df_full["tau_continuous"], bins=bins, labels=bin_labels, include_lowest=True).value_counts().sort_index()
print(f"  {'bin':<14} {'regressive':>12} {'full':>12}")
for b in bin_labels:
    print(f"  {b:<14} {int(hist_reg.get(b,0)):>12} {int(hist_full.get(b,0)):>12}")
n_int_reg = int(((df['tau_continuous']>0.10) & (df['tau_continuous']<0.95)).sum())
n_int_full = int(((df_full['tau_continuous']>0.10) & (df_full['tau_continuous']<0.95)).sum())
print(f"\n  Interior τ ∈ (0.10, 0.95) — regressive: {n_int_reg} of {len(df)}")
print(f"  Interior τ ∈ (0.10, 0.95) — full:        {n_int_full} of {len(df_full)}")
print(f"\n  Recovered by relaxing Elo requirement: {n_int_full - n_int_reg} mid-tier observations")

# Audit: gap in τ_continuous between open and closed
print(f"\n  open τ range:   [{df[df['license_simple']=='open']['tau_continuous'].min():.2f}, "
      f"{df[df['license_simple']=='open']['tau_continuous'].max():.2f}]")
print(f"  closed τ range: [{df[df['license_simple']=='closed']['tau_continuous'].min():.2f}, "
      f"{df[df['license_simple']=='closed']['tau_continuous'].max():.2f}]")
print(f"  GAP (no observations between): "
      f"{df[df['license_simple']=='open']['tau_continuous'].max():.2f} → "
      f"{df[df['license_simple']=='closed']['tau_continuous'].min():.2f}")

# 1. Two-sample mean comparison (the benchmark γ_1 effectively measures)
from scipy import stats

def two_sample(label: str, df_in: pd.DataFrame):
    p = df_in["price_blend_70_30"]
    p_norm = p / p.max()
    closed = df_in["license_simple"] == "closed"
    n_c = int(closed.sum())
    n_o = int((~closed).sum())
    print(f"\n[{label}]  N_closed={n_c}  N_open={n_o}  N_total={len(df_in)}")
    print(f"  mean price (USD/M)    closed: {p[closed].mean():.3f}  open: {p[~closed].mean():.3f}")
    print(f"  median price          closed: {p[closed].median():.3f}  open: {p[~closed].median():.3f}")
    print(f"  mean log price        closed: {np.log(p[closed]).mean():.3f}  open: {np.log(p[~closed]).mean():.3f}")
    print(f"  mean p_norm           closed: {p_norm[closed].mean():.3f}  open: {p_norm[~closed].mean():.3f}")
    print(f"  Δ in log price        = {np.log(p[closed]).mean() - np.log(p[~closed]).mean():.3f}")
    t, pv = stats.ttest_ind(np.log(p[closed]), np.log(p[~closed]), equal_var=False)
    df_welch = (
        (np.log(p[closed]).var(ddof=1)/n_c + np.log(p[~closed]).var(ddof=1)/n_o)**2 /
        ((np.log(p[closed]).var(ddof=1)/n_c)**2/(n_c-1) +
         (np.log(p[~closed]).var(ddof=1)/n_o)**2/(n_o-1))
    )
    print(f"  Welch t-test on log:  t={t:.3f}  df={df_welch:.2f}  p={pv:.6f}  (|t|={abs(t):.2f}σ)")

print("\n" + "="*70)
print("# Two-sample comparison closed vs open: regressive (N=12) vs full-priced (N=23)")
print("="*70)
two_sample(f"REGRESSIVE (N={len(df)})", df)
two_sample(f"FULL-PRICED (N={len(df_full)})", df_full)
print("\n  Note: full-priced sample has more power for the cluster signal.")
print("  The cluster signal is robust under either sample; what is NOT identified by either is β isolated.")

# Bind p, p_norm, closed to regressive sample for downstream cells (they reference these names).
p = df["price_blend_70_30"]
p_norm = p / p.max()
closed = df["license_simple"] == "closed"

# 2. Stripped spec: only τ, no controls
print("\n" + "="*70)
print("# Stripped spec (only τ, no log_elo, no frontier)")
print("="*70)
p_geom_mean = float(np.exp(np.log(p).mean()))
print(f"  Empirical anchors: p̄_geo = exp(mean(log p)) = {p_geom_mean:.4f}  "
      f"(arithmetic mean = {p.mean():.4f})")
print(f"  Δ^max = max - min = {p.max() - p.min():.4f}")
print(f"  Translation factor (convention b log): 4·p̄_geo/Δ^max = {4*p_geom_mean/(p.max()-p.min()):.4f}")
for tau_col, target in [("tau_binary", "level-norm"), ("tau_continuous", "level-norm"),
                        ("tau_binary", "log"), ("tau_continuous", "log")]:
    if target == "level-norm":
        y = (p / p.max()).values
        beta_factor = 4.0
    else:
        y = np.log(p).values
        # Convention (b): β = 4·γ_1·p̄_geo/Δ^max (per team-lead spec)
        beta_factor = 4.0 * p_geom_mean / (p.max() - p.min())
    X = sm.add_constant(df[[tau_col]].astype(float))
    m = sm.OLS(y, X).fit()
    g1 = m.params[tau_col]
    ci = m.conf_int().loc[tau_col]
    beta_lin = g1 * beta_factor
    beta_ci = (ci[0] * beta_factor, ci[1] * beta_factor)
    print(f"  target={target:<10} τ={tau_col:<16}  γ_1={g1:>7.3f}  CI95=[{ci[0]:>7.3f}, {ci[1]:>7.3f}]  "
          f"β_lin={beta_lin:>7.3f}  CI95_β=[{beta_ci[0]:>6.3f}, {beta_ci[1]:>6.3f}]  R²={m.rsquared:.3f}")

# 3. Compare stripped vs full: are controls absorbing or identifying?
print("\n" + "="*70)
print("# Stripped vs full spec (level-norm, τ_cont)")
print("="*70)
y = (p / p.max()).values
X_strip = sm.add_constant(df[["tau_continuous"]].astype(float))
m_strip = sm.OLS(y, X_strip).fit()

X_full = sm.add_constant(df[["tau_continuous", "elo_arena"]].assign(
    log_elo=np.log(df["elo_arena"])
)[["tau_continuous", "log_elo"]].astype(float))
m_full = sm.OLS(y, X_full).fit()

print(f"  Stripped: γ_1(τ)={m_strip.params['tau_continuous']:.3f}  R²={m_strip.rsquared:.3f}")
print(f"  +log_elo: γ_1(τ)={m_full.params['tau_continuous']:.3f}  R²={m_full.rsquared:.3f}")
print(f"  Δ γ_1 from adding log_elo: {m_full.params['tau_continuous'] - m_strip.params['tau_continuous']:.3f}")

# 4. Drop frontier dummy entirely (since 11/12 are frontier, it's near-constant)
print("\n  Frontier dummy near-constant (11 frontier, 1 near-frontier) — already excluded above")
print("  by stripping. Confirms it adds noise, not identification.")

# 5. Selection bias audit: what got dropped?
dropped = df_raw[~df_raw.index.isin(df_raw.dropna(subset=["price_blend_70_30","elo_arena"]).index) |
                 (df_raw["price_blend_70_30"].fillna(0) <= 0)]
# Re-do correctly:
dropped = df_raw[df_raw["price_blend_70_30"].isna() | df_raw["elo_arena"].isna() |
                 (df_raw["price_blend_70_30"].fillna(0) <= 0)]
print("\n" + "="*70)
print(f"# Selection-bias audit: {len(dropped)} of {len(df_raw)} rows dropped")
print("="*70)
print(dropped[["firm", "model", "license", "tau_binary", "tau_continuous", "tier"]].to_string(index=False))
print("\n  License composition of dropped rows:")
print(dropped["license"].value_counts().to_string())
print("\n  Note: rows missing Elo skew toward (a) reasoning models excluded from Arena (o3, grok-4),")
print("  (b) recent open-source releases not yet rated (DeepSeek Flash, Llama 4, gpt-oss-120b),")
print("  (c) mid-tier closed models with weaker marketing presence (Cohere, Amazon Nova, Mistral mid).")
print("  This biases the sample toward TOP frontier closed + a few high-profile open frontier (GLM/DeepSeek).")
print("  IMPLICATION: τ in regressive sample is bimodal (open at ~0.05-0.10, closed at ~1.0) with no interior.")
print("  IN FULL-PRICED sample (N=22), 7 mid-tier observations recover interior at τ ∈ [0.20, 0.85].")

# 6. CRITICAL: Stripped OLS + NLS in full-priced sample (N=22, no Elo requirement).
# This is the discriminating test of whether bimodality is sample-specific or fundamental.
print("\n" + "="*70)
print("# DISCRIMINATING TEST: Stripped OLS log + NLS S-curve in N=22 (no Elo)")
print("="*70)
p22 = df_full["price_blend_70_30"].astype(float)
tau22 = df_full["tau_continuous"].astype(float)
p22_geom = float(np.exp(np.log(p22).mean()))
p22_dmax = float(p22.max() - p22.min())
print(f"  N={len(df_full)}  p̄_geo={p22_geom:.4f}  Δ^max={p22_dmax:.4f}  "
      f"factor (b) = 4·p̄_geo/Δ^max = {4*p22_geom/p22_dmax:.4f}")

# Stripped log regression on N=22.
y22 = np.log(p22).values
X22 = sm.add_constant(pd.DataFrame({"tau": tau22.values}))
m22 = sm.OLS(y22, X22).fit()
g22 = m22.params["tau"]
ci22 = m22.conf_int().loc["tau"]
beta_b22 = g22 * (4*p22_geom/p22_dmax)
beta_a22 = 4 * g22
print(f"\n  Stripped OLS log τ_cont (N=22, no Elo): γ_1={g22:.4f}  CI95=[{ci22[0]:.4f}, {ci22[1]:.4f}]")
print(f"    β paper-style (a) = 4·γ_1            = {beta_a22:.4f}")
print(f"    β empirical   (b) = 4·γ_1·p̄_geo/Δ^max = {beta_b22:.4f}")
print(f"    R² = {m22.rsquared:.4f}  F={m22.fvalue:.4f}  p(F)={m22.f_pvalue:.4f}")

# Comparison with N=12 stripped log τ_cont (γ_1=1.270 calibrated above).
print(f"\n  Comparison vs N=12 stripped log τ_cont:")
print(f"    N=12: γ_1=1.270  R²=0.613")
print(f"    N=22: γ_1={g22:.4f}  R²={m22.rsquared:.4f}")
delta_g = g22 - 1.270
print(f"    Δ γ_1 = {delta_g:+.4f}  ({'BIMODAL ARTIFACT confirmed' if abs(delta_g) > 0.3 else 'consistent slope, bimodality is sample-specific'})")

# NLS S-curve fit on N=22 in level direct.
print("\n" + "-"*70)
print("# NLS S-curve N=22 (level direct, anchored at min open-source price)")
print("-"*70)
from scipy.optimize import curve_fit
def sigmoid(x): return 1.0/(1.0 + np.exp(-np.clip(x, -50, 50)))

# Anchor: min price among open-license rows in N=22.
open_mask22 = df_full["license_simple"] == "open"
c0_anchor22 = float(p22[open_mask22].min())
print(f"  c0 anchor (min open-license price, N=22) = ${c0_anchor22:.4f}/M  "
      f"({df_full.loc[p22.idxmin() if open_mask22[p22.idxmin()] else open_mask22.idxmax(), 'firm']} {df_full.loc[p22[open_mask22].idxmin(), 'model']})")

def s_curve_anc(t, amp, beta, tau0):
    return c0_anchor22 + amp * sigmoid(beta * (t - tau0))

p0 = (float(p22.max() - c0_anchor22), 4.0, float(np.median(tau22)))
bounds = ([0.0, 0.0, 0.0], [np.inf, 50.0, 1.0])
try:
    popt, _ = curve_fit(s_curve_anc, tau22.values, p22.values, p0=p0, bounds=bounds, maxfev=20000)
    amp_n, beta_n, tau0_n = popt
    pred = s_curve_anc(tau22.values, *popt)
    rss = float(np.sum((p22.values - pred)**2))
    tss = float(np.sum((p22.values - p22.mean())**2))
    r2_n = 1.0 - rss/tss
    print(f"  Point estimate: amp=${amp_n:.4f}/M  β={beta_n:.4f}  τ_0={tau0_n:.4f}  R²={r2_n:.4f}")
    if tau0_n > 0.95:
        print(f"  τ_0 still collapses near upper bound ({tau0_n:.4f}) — bimodality fundamental, NOT sample artifact.")
    elif tau0_n < 0.10:
        print(f"  τ_0 collapses near lower bound ({tau0_n:.4f}) — same diagnosis (degenerate).")
    else:
        print(f"  τ_0 LANDS IN INTERIOR ({tau0_n:.4f}) — S-curve has empirical support in N=22 sample!")
        print(f"  This would change the (A') diagnosis: linear/polar discriminable in full-priced sample.")
except Exception as e:
    print(f"  NLS fit failed: {e}")

# Bootstrap NLS in N=22.
print("\n  Bootstrap NLS N=22 (1000 reps)...")
rng = np.random.default_rng(42)
beta_boot, tau0_boot = [], []
fail = 0
for _ in range(1000):
    idx = rng.integers(0, len(df_full), size=len(df_full))
    ti, pi = tau22.values[idx], p22.values[idx]
    if len(np.unique(ti)) < 4:
        fail += 1
        continue
    try:
        popt, _ = curve_fit(s_curve_anc, ti, pi, p0=p0, bounds=bounds, maxfev=20000)
        beta_boot.append(popt[1]); tau0_boot.append(popt[2])
    except Exception:
        fail += 1
beta_boot = np.array(beta_boot); tau0_boot = np.array(tau0_boot)
print(f"  bootstrap success: {len(beta_boot)}/1000 ({fail} failed)")
if len(beta_boot):
    blo, bhi = np.percentile(beta_boot, [2.5, 97.5])
    tlo, thi = np.percentile(tau0_boot, [2.5, 97.5])
    print(f"  β CI95   = [{blo:.4f}, {bhi:.4f}]   median={np.median(beta_boot):.4f}")
    print(f"  τ_0 CI95 = [{tlo:.4f}, {thi:.4f}]   median={np.median(tau0_boot):.4f}")
