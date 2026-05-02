#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Regression script for §13 calibration of β-tau S-curve.

Paper reference: razao-chi-exterminismo.tex §13 (sec:tau-continuo)
S-curve form (eq:p-V-continuo):
    p_V = c_V + A * [gamma_V + mu_min + Delta_max * sigma(beta*(tau - tau_0))] + F_V/s

Linear approximation (rem:linear-aproximacao):
    sigma(beta*(tau-tau_0)) ≈ 1/2 + beta*(tau-tau_0)/4
    => d p_V / d tau ≈ A * beta * Delta_max / 4   (in price level)

Three regression specs:
1. Linear primary on normalized price level (target=level-norm):
       p_norm = price / max(price)
       p_norm = alpha + gamma1 * tau_binary + gamma2 * log(elo) + gamma3 * frontier + eps
       Convention: Delta_max ≈ 1 (range of normalized price), A ≈ 1.
       => beta_lin = 4 * gamma1.

2. Log-price robustness (target=log):
       log(price) = alpha + gamma1 * tau + gamma2 * log(elo) + gamma3 * frontier + eps
       Translation: beta_lin = 4 * gamma1 * mean(price) / Delta_max_obs
       where Delta_max_obs = max(price) - min(price).

3. Raw-level (target=level): same as level-norm but on USD/M tokens directly.
       Convention dependent on Delta_max in USD units.

NLS on full S-curve (always run alongside):
    p_norm(tau) ≈ c0 + amp * sigma(beta * (tau - tau_0))
    Bootstrap CI on (beta, tau_0) with 1000 reps.

Diagnostics: R², VIF (tau ↔ log(elo)), drop-one robustness, F-test.

Dependencies: numpy, pandas, statsmodels, scipy, matplotlib (optional).
Setup with uv:
    uv venv
    uv pip install numpy pandas statsmodels scipy matplotlib

Run:
    python regression.py --csv players_2026_04.csv [--target level-norm|log|level] [--bootstrap 1000]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path
from dataclasses import dataclass, field
from typing import Optional

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.optimize import curve_fit
from statsmodels.stats.outliers_influence import variance_inflation_factor


# ----------------------------- helpers ----------------------------------------

def sigmoid(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -50, 50)))


def s_curve(tau: np.ndarray, c0: float, amp: float, beta: float, tau0: float) -> np.ndarray:
    return c0 + amp * sigmoid(beta * (tau - tau0))


def compute_vif(X: pd.DataFrame) -> pd.Series:
    Xc = sm.add_constant(X, has_constant="add")
    vifs = {}
    for i, col in enumerate(Xc.columns):
        if col == "const":
            continue
        try:
            vifs[col] = variance_inflation_factor(Xc.values, i)
        except Exception:
            vifs[col] = np.nan
    return pd.Series(vifs)


def fit_ols(y: np.ndarray, X: pd.DataFrame, label: str) -> sm.regression.linear_model.RegressionResultsWrapper:
    Xc = sm.add_constant(X, has_constant="add")
    model = sm.OLS(y, Xc).fit()
    print(f"\n=== OLS: {label} ===")
    print(model.summary())
    return model


def drop_one_betas(y: np.ndarray, X: pd.DataFrame, key_col: str) -> pd.DataFrame:
    """Run regression N times, each time dropping one observation, return coefficient on key_col."""
    n = len(y)
    rows = []
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        Xi = X.iloc[mask].copy()
        yi = y[mask]
        Xc = sm.add_constant(Xi, has_constant="add")
        try:
            m = sm.OLS(yi, Xc).fit()
            rows.append({"dropped_idx": i, key_col: m.params.get(key_col, np.nan), "r2": m.rsquared})
        except Exception as e:
            rows.append({"dropped_idx": i, key_col: np.nan, "r2": np.nan, "err": str(e)})
    return pd.DataFrame(rows)


# ----------------------------- NLS S-curve ------------------------------------

@dataclass
class NLSFit:
    c0: float
    amp: float
    beta: float
    tau0: float
    rss: float
    r2: float
    c0_anchored: bool = False
    cov: Optional[np.ndarray] = None


def s_curve_anchored(tau: np.ndarray, amp: float, beta: float, tau0: float, c0_fixed: float) -> np.ndarray:
    """S-curve with c0 fixed to a pre-determined anchor (e.g. min open-source price)."""
    return c0_fixed + amp * sigmoid(beta * (tau - tau0))


def fit_nls_scurve(
    tau: np.ndarray,
    p: np.ndarray,
    p0: Optional[tuple] = None,
    c0_anchor: Optional[float] = None,
) -> Optional[NLSFit]:
    """Fit p ≈ c0 + amp*sigmoid(beta*(tau-tau0)).

    If c0_anchor is provided, c0 is fixed at that value (3 free params: amp, beta, tau0)
    to identify γ_V + μ^min from the open-source price floor without confounding β.
    Otherwise, all 4 parameters are estimated (frequently divergent under N≈11).
    """
    if c0_anchor is not None:
        if p0 is None:
            p0 = (float(np.max(p) - c0_anchor), 4.0, float(np.median(tau)))
        bounds = ([0.0, 0.0, 0.0], [np.inf, 50.0, 1.0])
        try:
            f = lambda t, amp, beta, tau0: s_curve_anchored(t, amp, beta, tau0, c0_anchor)
            popt, pcov = curve_fit(f, tau, p, p0=p0, bounds=bounds, maxfev=20000)
        except Exception as e:
            print(f"  NLS anchored fit failed: {e}")
            return None
        amp, beta, tau0 = popt
        c0 = c0_anchor
        pred = s_curve_anchored(tau, amp, beta, tau0, c0_anchor)
    else:
        if p0 is None:
            p0 = (float(np.min(p)), float(np.max(p) - np.min(p)), 4.0, float(np.median(tau)))
        bounds = ([-np.inf, 0.0, 0.0, 0.0], [np.inf, np.inf, 50.0, 1.0])
        try:
            popt, pcov = curve_fit(s_curve, tau, p, p0=p0, bounds=bounds, maxfev=20000)
        except Exception as e:
            print(f"  NLS fit failed: {e}")
            return None
        c0, amp, beta, tau0 = popt
        pred = s_curve(tau, *popt)

    rss = float(np.sum((p - pred) ** 2))
    tss = float(np.sum((p - np.mean(p)) ** 2))
    r2 = 1.0 - rss / tss if tss > 0 else np.nan
    return NLSFit(c0=c0, amp=amp, beta=beta, tau0=tau0, rss=rss, r2=r2,
                  c0_anchored=(c0_anchor is not None), cov=pcov)


def bootstrap_nls(
    tau: np.ndarray,
    p: np.ndarray,
    n_boot: int = 1000,
    seed: int = 42,
    c0_anchor: Optional[float] = None,
) -> pd.DataFrame:
    """Nonparametric bootstrap (resample with replacement). Returns dataframe of (c0, amp, beta, tau0, r2).

    If c0_anchor is provided, anchor is held fixed across all bootstrap replicates
    (it is a structural calibration, not a sample statistic).
    """
    rng = np.random.default_rng(seed)
    n = len(tau)
    rows = []
    fail = 0
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        ti, pi = tau[idx], p[idx]
        if len(np.unique(ti)) < 3:
            fail += 1
            continue
        fit = fit_nls_scurve(ti, pi, c0_anchor=c0_anchor)
        if fit is None:
            fail += 1
            continue
        rows.append({"c0": fit.c0, "amp": fit.amp, "beta": fit.beta, "tau0": fit.tau0, "r2": fit.r2})
    if fail:
        print(f"  Bootstrap NLS: {fail}/{n_boot} replicates failed/skipped.")
    return pd.DataFrame(rows)


def compute_open_source_anchor(df: pd.DataFrame, p_norm_max: Optional[float] = None) -> dict:
    """Compute the open-source price floor anchor for c0 in the NLS fit.

    Returns dict with `c0_raw` (USD/M tokens), `c0_norm` (price / max(price)),
    and the open-source price entries used. Anchor = MIN price among license `open` rows.
    """
    license_col = "license_simple" if "license_simple" in df.columns else "license"
    if license_col == "license_simple":
        open_mask = df[license_col].astype(str).str.lower().eq("open")
    else:
        open_mask = df[license_col].astype(str).str.lower().str.contains("open", na=False)

    if not open_mask.any():
        floor_rows = df.nsmallest(2, "price_blend_70_30")
        c0_raw = float(floor_rows["price_blend_70_30"].min())
        used = floor_rows[["firm", "model", "price_blend_70_30", "license"]].to_dict(orient="records")
        note = "no open-license rows; fallback to two cheapest"
    else:
        floor_rows = df.loc[open_mask].nsmallest(1, "price_blend_70_30")
        c0_raw = float(floor_rows["price_blend_70_30"].min())
        used = df.loc[open_mask][["firm", "model", "price_blend_70_30", "license"]].sort_values("price_blend_70_30").to_dict(orient="records")
        note = "min price among open-license rows"
    p_max = float(df["price_blend_70_30"].max()) if p_norm_max is None else p_norm_max
    return dict(c0_raw=c0_raw, c0_norm=c0_raw / p_max if p_max > 0 else np.nan,
                p_max=p_max, used=used, note=note)


# ----------------------------- main pipeline ---------------------------------

@dataclass
class Spec:
    name: str
    target: str           # 'level-norm' | 'log' | 'level'
    tau_col: str          # 'tau_binary' or 'tau_continuous'
    include_frontier: bool = True


def build_y_X(df: pd.DataFrame, spec: Spec) -> tuple[np.ndarray, pd.DataFrame, dict]:
    p = df["price_blend_70_30"].astype(float).to_numpy()
    elo = df["elo_arena"].astype(float).to_numpy()
    tau = df[spec.tau_col].astype(float).to_numpy()
    tier_col = "tier_norm" if "tier_norm" in df.columns else "tier"
    tier = df[tier_col].astype(str).to_numpy()
    frontier = (tier == "frontier").astype(float)

    p_max = float(np.max(p))
    p_mean = float(np.mean(p))
    p_geom_mean = float(np.exp(np.mean(np.log(p))))  # team-lead spec: p̄ = geometric mean
    p_min = float(np.min(p))
    delta_max_obs = p_max - p_min

    if spec.target == "log":
        y = np.log(p)
    elif spec.target == "level-norm":
        y = p / p_max
    elif spec.target == "level":
        y = p.copy()
    else:
        raise ValueError(f"unknown target: {spec.target}")

    X = pd.DataFrame({
        "tau": tau,
        "log_elo": np.log(elo),
    })
    if spec.include_frontier:
        X["frontier"] = frontier

    meta = dict(p_max=p_max, p_mean=p_mean, p_geom_mean=p_geom_mean,
                p_min=p_min, delta_max_obs=delta_max_obs, n=len(p))
    return y, X, meta


def translate_to_beta_lin(gamma1: float, target: str, meta: dict) -> tuple[float, str]:
    """Return (beta_lin, convention_str) with the explicit translation rule.

    Two conventions per team-lead spec:
      (a) "paper-style" — A=Δ^max=1 implícito (level-norm); β = 4·γ_1.
      (b) "empirical anchors" — log target, p̄ = geom mean of price, Δ^max = max-min;
          β = 4·γ_1·p̄_geo / Δ^max.
    """
    if target == "level-norm":
        return 4.0 * gamma1, "convention (a) paper-style level-norm: β_lin = 4·γ_1 (Δ^max≈1, A≈1)"
    if target == "level":
        dmax = meta["delta_max_obs"]
        return 4.0 * gamma1 / dmax if dmax > 0 else np.nan, \
               f"level (raw): β_lin = 4·γ_1 / Δ^max_obs (Δ^max_obs={dmax:.3f}, A≈1)"
    if target == "log":
        pbar_geo = meta["p_geom_mean"]
        dmax = meta["delta_max_obs"]
        return 4.0 * gamma1 * pbar_geo / dmax if dmax > 0 else np.nan, \
               f"convention (b) empirical log: β_lin = 4·γ_1·p̄_geo / Δ^max_obs (p̄_geo={pbar_geo:.4f}, Δ^max_obs={dmax:.3f}, A≈1)"
    raise ValueError(target)


def run_spec(df: pd.DataFrame, spec: Spec, n_boot: int) -> dict:
    print(f"\n{'#'*72}\n# Spec: {spec.name}  target={spec.target}  tau={spec.tau_col}\n{'#'*72}")
    y, X, meta = build_y_X(df, spec)
    model = fit_ols(y, X, label=spec.name)
    gamma1 = float(model.params["tau"])
    beta_lin, conv = translate_to_beta_lin(gamma1, spec.target, meta)
    ci = model.conf_int().loc["tau"]
    gamma1_ci = (float(ci[0]), float(ci[1]))
    beta_ci = tuple(translate_to_beta_lin(c, spec.target, meta)[0] for c in gamma1_ci)

    vif = compute_vif(X)
    print("\nVIF:\n", vif.to_string())

    drop = drop_one_betas(y, X, "tau")
    print("\nDrop-one β_lin (untranslated γ_1):")
    print(drop.to_string(index=False))
    drop_translated = [translate_to_beta_lin(g, spec.target, meta)[0] for g in drop["tau"].dropna()]
    drop_range = (float(np.min(drop_translated)), float(np.max(drop_translated))) if drop_translated else (np.nan, np.nan)

    print(f"\nGamma1 (coef on tau)     = {gamma1:.4f}  CI95 = [{gamma1_ci[0]:.4f}, {gamma1_ci[1]:.4f}]")
    print(f"Convention used: {conv}")
    print(f"=> beta_lin (translated) = {beta_lin:.4f}  CI95 = [{beta_ci[0]:.4f}, {beta_ci[1]:.4f}]")
    print(f"   drop-one β_lin range  = [{drop_range[0]:.4f}, {drop_range[1]:.4f}]")
    print(f"R²={model.rsquared:.4f}  R²_adj={model.rsquared_adj:.4f}  F={model.fvalue:.4f}  F_p={model.f_pvalue:.4g}")

    return dict(
        spec=spec.name, target=spec.target, tau_col=spec.tau_col,
        n=meta["n"], gamma1=gamma1, gamma1_ci=gamma1_ci,
        beta_lin=beta_lin, beta_ci=beta_ci, convention=conv,
        r2=model.rsquared, r2_adj=model.rsquared_adj, f=model.fvalue, f_p=model.f_pvalue,
        vif=vif.to_dict(), drop_range_beta=drop_range,
        params=model.params.to_dict(), pvalues=model.pvalues.to_dict(),
    )


def run_nls(df: pd.DataFrame, tau_col: str, n_boot: int, use_anchor: bool = True,
            scale: str = "norm") -> dict:
    """Run NLS S-curve fit. scale='norm' uses p/max(p); 'level' uses raw USD/M.

    Per team-lead spec: scale='level' is primary (NLS in direct level), with c0 anchored
    at min(price) among open-source frontier rows.
    """
    label = "anchored at open-source floor" if use_anchor else "free 4-parameter"
    scale_label = "raw USD/M" if scale == "level" else "normalized to [0, max]"
    print(f"\n{'#'*72}\n# NLS S-curve [{label}, scale={scale_label}]  tau={tau_col}\n{'#'*72}")
    p = df["price_blend_70_30"].astype(float).to_numpy()
    p_max = float(np.max(p))
    if scale == "level":
        p_fit = p
    else:
        p_fit = p / p_max
    tau = df[tau_col].astype(float).to_numpy()

    anchor_info = None
    c0_anchor = None
    if use_anchor:
        anchor_info = compute_open_source_anchor(df)
        c0_anchor = anchor_info["c0_raw"] if scale == "level" else anchor_info["c0_norm"]
        print(f"\nOpen-source floor anchor (per team-lead spec):")
        print(f"  rule: {anchor_info['note']}")
        print(f"  c0_raw  = ${anchor_info['c0_raw']:.4f}/M tokens")
        print(f"  c0 used in fit (scale={scale}) = {c0_anchor:.4f}")
        print(f"  open-source rows used:")
        for r in anchor_info["used"]:
            print(f"    {r['firm']:<14} {r['model']:<22} ${r['price_blend_70_30']:>7.3f}  license={r['license']}")

    fit = fit_nls_scurve(tau, p_fit, c0_anchor=c0_anchor)
    if fit is None:
        return dict(failed=True, reason="initial fit failed", use_anchor=use_anchor, scale=scale)
    print(f"\nNLS point estimate ({'c0 anchored' if use_anchor else '4-param free'}):")
    print(f"  c0   = {fit.c0:.4f}  {'(FIXED to open-source floor)' if fit.c0_anchored else '(free)'}")
    amp_meaning = "A·Δ^max in raw units" if scale == "level" else "A·Δ^max in normalized scale"
    print(f"  amp  = {fit.amp:.4f}  (proxy for {amp_meaning})")
    print(f"  beta = {fit.beta:.4f}")
    print(f"  tau0 = {fit.tau0:.4f}")
    print(f"  R²   = {fit.r2:.4f}")

    boot = bootstrap_nls(tau, p_fit, n_boot=n_boot, c0_anchor=c0_anchor)
    if len(boot):
        print(f"\nBootstrap (n={len(boot)}/{n_boot}) percentile CI95:")
        for col in ("c0", "amp", "beta", "tau0"):
            lo, hi = np.percentile(boot[col], [2.5, 97.5])
            med = np.median(boot[col])
            anchor_tag = " (anchor fixed)" if (use_anchor and col == "c0") else ""
            print(f"  {col:<5}: median={med:.4f}  CI95=[{lo:.4f}, {hi:.4f}]{anchor_tag}")
    return dict(
        failed=False,
        use_anchor=use_anchor,
        scale=scale,
        anchor=anchor_info,
        point=dict(c0=fit.c0, amp=fit.amp, beta=fit.beta, tau0=fit.tau0, r2=fit.r2, c0_anchored=fit.c0_anchored),
        bootstrap=boot.to_dict(orient="list") if len(boot) else None,
        n_boot_success=len(boot), n_boot_requested=n_boot,
    )


# ----------------------------- I/O & CLI -------------------------------------

REQUIRED_COLS = [
    "firm", "model", "price_input_usd_per_M_tokens", "price_output_usd_per_M_tokens",
    "price_blend_70_30", "elo_arena", "mmlu", "gpqa_diamond",
    "tau_binary", "tau_continuous", "tier", "license", "sources_url", "date_pulled", "notes",
]


def load_csv(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, comment="#")
    missing = [c for c in REQUIRED_COLS if c not in df.columns]
    if missing:
        raise SystemExit(f"CSV missing required columns: {missing}")
    n_raw = len(df)
    # Drop rows without price (e.g. Meta Muse Spark — closed, no public API)
    # or without Elo (regression requires both).
    df_clean = df.dropna(subset=["price_blend_70_30", "elo_arena"]).copy()
    df_clean = df_clean[df_clean["price_blend_70_30"] > 0].copy()
    df_clean = df_clean.reset_index(drop=True)
    n = len(df_clean)
    dropped = n_raw - n
    print(f"Loaded {n_raw} rows from {path}; {dropped} dropped (missing price/elo); {n} usable.")
    if dropped > 0:
        dropped_rows = df[~df.index.isin(df_clean.index) if False else df.index.difference(df_clean.index)] \
            if False else df.loc[df["price_blend_70_30"].isna() | df["elo_arena"].isna() | (df["price_blend_70_30"].fillna(0) <= 0)]
        for _, row in dropped_rows.iterrows():
            reason = []
            if pd.isna(row["price_blend_70_30"]) or row["price_blend_70_30"] <= 0:
                reason.append("no price")
            if pd.isna(row["elo_arena"]):
                reason.append("no elo")
            print(f"  dropped: {row['firm']:<14} {row['model']:<28}  reason={','.join(reason)}")
    # Tier mapping: collapse fine-grained tiers from data-collector into binary frontier vs near-frontier.
    # Anything containing 'frontier' is frontier; everything else is near-frontier.
    df_clean["tier_norm"] = np.where(df_clean["tier"].astype(str).str.contains("frontier", case=False, na=False),
                                      "frontier", "near-frontier")
    df_clean["license_simple"] = np.where(
        df_clean["license"].astype(str).str.contains("open", case=False, na=False),
        "open",
        np.where(
            df_clean["license"].astype(str).str.contains("proprietary|closed", case=False, na=False),
            "closed",
            "other"
        )
    )
    print("\nUsable rows:")
    cols = ["firm", "model", "price_blend_70_30", "elo_arena", "tau_binary", "tau_continuous", "tier_norm", "license_simple"]
    print(df_clean[cols].to_string(index=False))
    print(f"\nTier distribution: {df_clean['tier_norm'].value_counts().to_dict()}")
    print(f"License distribution: {df_clean['license_simple'].value_counts().to_dict()}")
    print(f"τ_binary distribution: {df_clean['tau_binary'].value_counts().to_dict()}")
    print(f"τ_continuous range: [{df_clean['tau_continuous'].min():.3f}, {df_clean['tau_continuous'].max():.3f}]")
    return df_clean


def synthesize_placeholder(seed: int = 7, n: int = 11) -> pd.DataFrame:
    """Generate plausible placeholder data so the script can be exercised before the real CSV lands.
    DO NOT use for reporting — the memo only reports against the real CSV."""
    rng = np.random.default_rng(seed)
    firms = [
        ("Anthropic", "Opus 4.7", 1, 1.0, "frontier", "closed"),
        ("Anthropic", "Sonnet 4.6", 1, 0.9, "frontier", "closed"),
        ("OpenAI", "GPT-5", 1, 1.0, "frontier", "closed"),
        ("OpenAI", "gpt-oss-120b", 0, 0.2, "frontier", "open"),
        ("Google", "Gemini 2.5 Pro", 1, 0.95, "frontier", "closed"),
        ("Google", "Gemma 3 27B", 0, 0.15, "near-frontier", "open"),
        ("DeepSeek", "V4", 0, 0.1, "frontier", "open"),
        ("Mistral", "Large 2", 0, 0.4, "near-frontier", "open"),
        ("Meta", "Llama 4 70B", 0, 0.1, "near-frontier", "open"),
        ("xAI", "Grok 4", 1, 0.85, "frontier", "closed"),
        ("Qwen", "Qwen3 Max", 0, 0.2, "near-frontier", "open"),
    ][:n]
    rows = []
    for firm, model, tau_b, tau_c, tier, lic in firms:
        elo = 1450 + rng.normal(0, 30) + 50 * tau_b
        # synth price following S-curve with beta=5, tau0=0.5, plus noise
        true_beta, true_tau0, dmax, c0 = 5.0, 0.5, 30.0, 0.30
        p_struct = c0 + dmax * sigmoid(true_beta * (tau_c - true_tau0))
        p = p_struct * np.exp(rng.normal(0, 0.4))
        rows.append(dict(
            firm=firm, model=model,
            price_input_usd_per_M_tokens=p * 0.6, price_output_usd_per_M_tokens=p * 1.4,
            price_blend_70_30=p, elo_arena=elo,
            mmlu=0.7 + 0.2 * tau_c + rng.normal(0, 0.02),
            gpqa_diamond=0.4 + 0.4 * tau_c + rng.normal(0, 0.03),
            tau_binary=tau_b, tau_continuous=tau_c, tier=tier, license=lic,
            sources_url="placeholder", date_pulled="2026-04-28", notes="SYNTHETIC PLACEHOLDER",
        ))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=str, default=None, help="Path to players_2026_04.csv")
    ap.add_argument("--bootstrap", type=int, default=1000)
    ap.add_argument("--placeholder", action="store_true", help="Use synthetic placeholder data (NOT for reporting)")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    if args.placeholder or args.csv is None:
        print("WARNING: using synthetic placeholder data. Do not use for memo reporting.")
        df = synthesize_placeholder(seed=args.seed)
    else:
        df = load_csv(Path(args.csv))

    results = {}

    # Spec primária per team-lead: log(price) ~ τ_binary + log(elo) + 1[tier=frontier],
    # tradução β_lin = 4·γ_1·p̄_geo/Δ^max (convenção empírica b).
    # Robustness: level-norm (paper-style, convenção a, β_lin = 4·γ_1).
    # Diagnóstico adicional: spec sem frontier dummy (11/12 = frontier no sample, near-constant).
    specs = [
        Spec(name="PRIMARY_log_taubin_full", target="log", tau_col="tau_binary", include_frontier=True),
        Spec(name="primary_log_taubin_no_frontier", target="log", tau_col="tau_binary", include_frontier=False),
        Spec(name="robust_log_taucont_full", target="log", tau_col="tau_continuous", include_frontier=True),
        Spec(name="robust_levelnorm_taubin_full", target="level-norm", tau_col="tau_binary", include_frontier=True),
        Spec(name="robust_levelnorm_taucont_full", target="level-norm", tau_col="tau_continuous", include_frontier=True),
    ]
    for s in specs:
        results[s.name] = run_spec(df, s, n_boot=args.bootstrap)

    # NLS — primary: anchored at open-source price floor in DIRECT LEVEL (USD/M).
    # Per team-lead spec: "NLS: nível direto com âncora c = min observado entre open-source frontier".
    # Also: anchored on normalized scale (for comparability with linear level-norm).
    # And: free 4-param for diagnostic (expected to diverge under N=12).
    results["nls_PRIMARY_level"] = run_nls(df, tau_col="tau_continuous", n_boot=args.bootstrap,
                                            use_anchor=True, scale="level")
    results["nls_anchored_norm"] = run_nls(df, tau_col="tau_continuous", n_boot=args.bootstrap,
                                            use_anchor=True, scale="norm")
    results["nls_free_norm"] = run_nls(df, tau_col="tau_continuous", n_boot=args.bootstrap,
                                        use_anchor=False, scale="norm")

    # Final summary table
    print(f"\n\n{'='*72}\n# SUMMARY TABLE\n{'='*72}")
    print(f"{'Spec':<32} {'γ_1':>8} {'CI_lo':>8} {'CI_hi':>8} {'β_lin':>8} {'R²':>6}")
    for k in specs:
        r = results[k.name]
        print(f"{k.name:<32} {r['gamma1']:>8.3f} {r['gamma1_ci'][0]:>8.3f} {r['gamma1_ci'][1]:>8.3f} {r['beta_lin']:>8.3f} {r['r2']:>6.3f}")
    for nls_key in ("nls_PRIMARY_level", "nls_anchored_norm", "nls_free_norm"):
        nls = results[nls_key]
        if not nls.get("failed"):
            p = nls["point"]
            anchor_tag = "anchored" if nls["use_anchor"] else "free"
            scale_tag = nls.get("scale", "norm")
            print(f"\nNLS [{nls_key}, {anchor_tag}, scale={scale_tag}]: "
                  f"c0={p['c0']:.3f}{'*' if p['c0_anchored'] else ''}  amp={p['amp']:.3f}  "
                  f"beta={p['beta']:.3f}  tau0={p['tau0']:.3f}  R²={p['r2']:.3f}")
            if nls.get("bootstrap"):
                boot = pd.DataFrame(nls["bootstrap"])
                for col in ("beta", "tau0"):
                    lo, hi = np.percentile(boot[col], [2.5, 97.5])
                    print(f"   {col} CI95 = [{lo:.3f}, {hi:.3f}]  (n={nls['n_boot_success']}/{nls['n_boot_requested']})")
    print("\n* = c0 fixed at open-source price floor (3-param NLS, identifies γ_V + μ^min separately)")

    print(f"\nN = {len(df)}")
    print("Done.")
    return results


if __name__ == "__main__":
    main()
