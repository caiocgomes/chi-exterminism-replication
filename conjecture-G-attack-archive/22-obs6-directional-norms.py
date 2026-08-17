r"""
Frente Obstaculo 6 — directional analysis of the 3 remaining norm products in
the operator-norm chain of Frente (b).

Round-2 of Frente (b) tested only one product directionally:
  $\partial b_H/\partial c \cdot \nabla_b \chi$ (cos median ~0.96, tight).
The full chain has 4-5 products of norms; the 85x gap between $C_{theo}$ and
$C_{emp}$ in $K_{composite}$ has to live in one (or more) of the untested
products. This script computes effective inner products / matrix composition
ratios for the 3 remaining products on 200 sampled $K_{composite}$ economies
plus the counterex C2.0:

  P1: $\mathcal{S}_V \cdot \|\tilde A_{HV}\|$ (eps channel)
       ratio_P1 = $\|\mathcal{S}_V \tilde A_{HV}\|_2 / (\|\mathcal{S}_V\|_2 \|\tilde A_{HV}\|_2)$
  P2: $\|A_{VH}\| \cdot \|\nabla_b \chi\|$ (basket channel, mid)
       ratio_P2 = $\|A_{VH}^T \nabla_b \chi\|_2 / (\|A_{VH}\|_2 \|\nabla_b \chi\|_2)$
  P3: $\eta \cdot \max_h$ (basket channel, end)
       trivially scalar*scalar; cos = 1 by definition. NOT measured.

Then refine the operator-norm bound by replacing norm*norm with the effective
norm of the composition wherever the median cosine > 0.9, and recompute the
gap factor C_theo_refined / C_emp.

Reuses helpers from 10-frente-b-schur-complement.py.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
from typing import Optional

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
SUF = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))

from adversarial_search import Economy, solve_full  # noqa: E402
from sufficient_condition_search import sample_robust_economies  # noqa: E402

# Reuse helpers from round-1 / round-2 scripts
_spec_b = importlib.util.spec_from_file_location(
    "_frente_b_r1", HERE / "10-frente-b-schur-complement.py"
)
_b = importlib.util.module_from_spec(_spec_b)
_spec_b.loader.exec_module(_b)
estimate_K_b = _b.estimate_K_b
C_theoretical = _b.C_theoretical
empirical_C = _b.empirical_C
perron_root = _b.perron_root
sraffa_norm = _b.sraffa_norm

_spec_a = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_b2 = importlib.util.module_from_spec(_spec_a)
_spec_a.loader.exec_module(_b2)
align_bH_AVH = _b2.align_bH_AVH

RNG = np.random.default_rng(20260430)


# ============================================================================
# Directional / composition helpers
# ============================================================================

def grad_b_chi(econ: Economy, eta: float, eps: float, pi_H: float,
               h: float = 1e-4) -> Optional[np.ndarray]:
    """Numerical gradient of chi w.r.t. b_min coordinates, at the equilibrium.
    Holds A and the rest fixed; perturbs each b_min[k] by +/- h.
    Uses pi_H = 0 to freeze the basket feedback, isolating the geometric
    derivative (consistent with how the bound treats nabla_b chi).
    """
    n = econ.b_min.shape[0]
    g = np.zeros(n)
    for k in range(n):
        bp = econ.b_min.copy(); bp[k] += h
        bm = econ.b_min.copy(); bm[k] -= h
        if (bp <= 0).any() or (bm <= 0).any():
            return None
        ep = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=bp, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        em = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=bm, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        sp = solve_full(ep, eta=0.0, eps=0.0, pi_H=0.0)
        sm = solve_full(em, eta=0.0, eps=0.0, pi_H=0.0)
        if sp is None or sm is None:
            return None
        g[k] = (sp["chi"] - sm["chi"]) / (2 * h)
    return g


def directional_products(econ: Economy, sol: dict, eta: float, eps: float,
                          pi_H: float, h: float = 1e-4) -> Optional[dict]:
    """Compute the 3 product diagnostics for the operator-norm chain.

    P1 (eps channel): S_V * tilde_A_HV.  S_V = (I - (1+r_V) A_VV)^-1.
        ratio_P1 = ||S_V @ tilde_A_HV||_2 / (||S_V||_2 * ||tilde_A_HV||_2).
        Also a directional variant: ||S_V @ tilde_A_HV @ p_H||_2 /
        (||S_V||_2 * ||tilde_A_HV||_2 * ||p_H||_2), since p_H is the
        actual direction the eps shock arrives in (rhs_pert ~ eps * p_H @ tilde_A_HV).

    P2 (basket-mid): A_VH * grad_b chi.
        ratio_P2 = ||A_VH^T @ grad_b_chi||_2 /
                   (||A_VH||_2 * ||grad_b_chi||_2).
        Geometry: grad_b_chi propagates through the V-side via A_VH.

    P3 (eta * max_h): scalar * scalar; cos == 1, do not compute.
    """
    rho_VV = perron_root(econ.A_VV)
    r_V = float(sol["r_V"])

    # P1
    sraffa_well = (1.0 + r_V) * rho_VV < 1.0 - 1e-9
    if not sraffa_well:
        # The operator (I - (1+rV) A_VV)^-1 is unbounded; mark and skip.
        SV_mat = None
        norm_SV = float("inf")
    else:
        n_V = econ.A_VV.shape[0]
        SV_mat = np.linalg.inv(np.eye(n_V) - (1.0 + r_V) * econ.A_VV)
        norm_SV = float(np.linalg.norm(SV_mat, ord=2))
    norm_AHV = float(np.linalg.norm(econ.tilde_A_HV, ord=2))

    if SV_mat is not None:
        comp_P1 = SV_mat @ econ.tilde_A_HV
        norm_compP1 = float(np.linalg.norm(comp_P1, ord=2))
        ratio_P1 = norm_compP1 / max(norm_SV * norm_AHV, 1e-15)
        # Directional variant on p_H
        p_H = sol["p_H"]
        norm_pH = float(np.linalg.norm(p_H, ord=2))
        v_dir = comp_P1 @ p_H
        norm_vdir = float(np.linalg.norm(v_dir, ord=2))
        ratio_P1_pH = norm_vdir / max(norm_SV * norm_AHV * norm_pH, 1e-15)
    else:
        norm_compP1 = float("inf")
        ratio_P1 = float("nan")
        ratio_P1_pH = float("nan")

    # P2: A_VH * grad_b_chi
    g_b = grad_b_chi(econ, eta=eta, eps=eps, pi_H=pi_H, h=h)
    if g_b is None:
        return None
    norm_AVH = float(np.linalg.norm(econ.A_VH, ord=2))
    norm_gb = float(np.linalg.norm(g_b, ord=2))
    A_VHt_gb = econ.A_VH.T @ g_b
    norm_A_VHt_gb = float(np.linalg.norm(A_VHt_gb, ord=2))
    ratio_P2 = norm_A_VHt_gb / max(norm_AVH * norm_gb, 1e-15)

    return {
        "rho_VV": rho_VV, "r_V": r_V,
        "(1+rV)*rho_VV": (1.0 + r_V) * rho_VV,
        # P1
        "norm_S_V": norm_SV,
        "norm_tilde_A_HV": norm_AHV,
        "norm_S_V_AHV": norm_compP1,
        "ratio_P1_matmat": ratio_P1,
        "ratio_P1_directional_pH": ratio_P1_pH,
        # P2
        "norm_A_VH": norm_AVH,
        "norm_grad_b_chi": norm_gb,
        "norm_A_VHt_grad_b_chi": norm_A_VHt_gb,
        "ratio_P2_matvec": ratio_P2,
    }


# ============================================================================
# Refined C_theo using directional / composition norms
# ============================================================================

def C_theoretical_refined(econ: Economy, sol: dict, eps: float, pi_H: float,
                           K_b_norm: float, ratio_P1: float, ratio_P2: float,
                           tight_threshold: float = 0.9) -> dict:
    """Identical to C_theoretical, but produces THREE versions:

    - ``C_theo_orig``: the round-1 norm-times-norm bound (no refinement).
    - ``C_theo_refined_conservative``: substitutes norm*norm with the composed
      norm (cos * norm * norm) ONLY when the empirical cos >= tight_threshold.
      Otherwise keeps the worst-case norm*norm. This is the rigorous LEMA-style
      bound — we only claim slack we have evidence for.
    - ``C_theo_refined_observed``: always substitutes with the empirical cos.
      Counterfactual: 'what would the bound be if the observed alignments held
      universally?'. Useful as an upper estimate of how much the bound can
      tighten under directional refinement.
    """
    rho_HH = perron_root(econ.A_HH)
    rho_VV = perron_root(econ.A_VV)
    L_H = float(econ.l_H @ econ.q_H)
    r_V = sol["r_V"]
    r_H = sol["r_H"]
    chi0 = float(sol["chi"])

    sraffa_VV = sraffa_norm(econ.A_VV, 1.0 + r_V) if (1.0 + r_V) * rho_VV < 1 - 1e-9 else float("inf")
    sraffa_HH = sraffa_norm(econ.A_HH, 1.0 + r_H) if (1.0 + r_H) * rho_HH < 1 - 1e-9 else float("inf")
    norm_AHV = float(np.linalg.norm(econ.tilde_A_HV, ord=2))
    norm_AVH = float(np.linalg.norm(econ.A_VH, ord=2))
    norm_eta = float(np.linalg.norm(econ.eta_compose, ord=2))
    max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-12))

    # ----- basket-feedback amp (no directional refinement here) -----
    if K_b_norm < 1.0 and math.isfinite(K_b_norm):
        IKb_inv_norm = 1.0 / max(1.0 - K_b_norm, 1e-12)
    else:
        IKb_inv_norm = float("nan")
    basket_amp = (pi_H * econ.alpha_H / max(L_H, 1e-12)) * IKb_inv_norm * norm_eta

    # ----- alignment scalar (kept identical for fair comparison) -----
    bH_norm = float(np.linalg.norm(econ.b_min)) + 1e-15
    AVH_proj = econ.A_VH @ econ.b_min
    align_baseline = float(np.linalg.norm(AVH_proj) / (bH_norm * float(np.linalg.norm(econ.A_VH)))) \
                     if float(np.linalg.norm(econ.A_VH)) > 0 else 0.0

    c1_emp = 0.126
    denom = max(c1_emp * (1.0 - max_share) * chi0 * max(max_share, 1e-3) * max(align_baseline, 1e-3), 1e-12)

    # ====================== ORIGINAL (no refinement) ======================
    eps_amp_orig = eps * norm_AHV * sraffa_VV
    C_theo_basket_orig = basket_amp * sraffa_HH * norm_AVH / denom
    C_theo_eps_orig = eps_amp_orig * sraffa_HH * norm_AVH / denom
    C_theo_orig = max(C_theo_basket_orig, C_theo_eps_orig)

    # ====================== CONSERVATIVE refined (cos >= threshold only) ======================
    if math.isfinite(ratio_P1) and ratio_P1 >= tight_threshold and math.isfinite(sraffa_VV):
        eps_amp_consv = eps * ratio_P1 * sraffa_VV * norm_AHV
    else:
        eps_amp_consv = eps_amp_orig
    P2_factor_consv = ratio_P2 if (math.isfinite(ratio_P2) and ratio_P2 >= tight_threshold) else 1.0
    C_theo_basket_consv = basket_amp * sraffa_HH * norm_AVH * P2_factor_consv / denom
    C_theo_eps_consv = eps_amp_consv * sraffa_HH * norm_AVH / denom
    C_theo_refined_consv = max(C_theo_basket_consv, C_theo_eps_consv)

    # ====================== OBSERVED refined (always apply cos) ======================
    P1_factor_obs = ratio_P1 if math.isfinite(ratio_P1) else 1.0
    P2_factor_obs = ratio_P2 if math.isfinite(ratio_P2) else 1.0
    eps_amp_obs = eps * P1_factor_obs * sraffa_VV * norm_AHV if math.isfinite(sraffa_VV) else float("inf")
    C_theo_basket_obs = basket_amp * sraffa_HH * norm_AVH * P2_factor_obs / denom
    C_theo_eps_obs = eps_amp_obs * sraffa_HH * norm_AVH / denom
    C_theo_refined_obs = max(C_theo_basket_obs, C_theo_eps_obs)

    return {
        "C_theo_orig": float(C_theo_orig),
        "C_theo_basket_orig": float(C_theo_basket_orig),
        "C_theo_eps_orig": float(C_theo_eps_orig),
        "C_theo_refined": float(C_theo_refined_consv),
        "C_theo_refined_consv": float(C_theo_refined_consv),
        "C_theo_basket_refined_consv": float(C_theo_basket_consv),
        "C_theo_eps_refined_consv": float(C_theo_eps_consv),
        "C_theo_refined_observed": float(C_theo_refined_obs),
        "C_theo_basket_refined_observed": float(C_theo_basket_obs),
        "C_theo_eps_refined_observed": float(C_theo_eps_obs),
        "ratio_P1_used": float(ratio_P1) if math.isfinite(ratio_P1) else None,
        "ratio_P2_used": float(ratio_P2) if math.isfinite(ratio_P2) else None,
        "P1_tight_applied": bool(math.isfinite(ratio_P1) and ratio_P1 >= tight_threshold),
        "P2_tight_applied": bool(math.isfinite(ratio_P2) and ratio_P2 >= tight_threshold),
        "tight_threshold": tight_threshold,
        "max_share": max_share, "chi0": chi0, "align_baseline": align_baseline,
        "norm_AHV": norm_AHV, "norm_AVH": norm_AVH, "norm_eta": norm_eta,
        "sraffa_VV": sraffa_VV, "sraffa_HH": sraffa_HH,
        "basket_amp": basket_amp,
        "eps_amp_orig": eps_amp_orig,
    }


# ============================================================================
# Driver — sample 200 K_composite economies and run all 3 product diagnostics
# ============================================================================

def main(target: int = 200):
    out: dict = {"target": target}
    rows: list[dict] = []

    print("=" * 78)
    print(f"Sampling {target} K_composite economies (n_V=n_H=2, scenario=C)")
    print("=" * 78)
    t0 = time.time()
    economies = sample_robust_economies(
        n_target=target, n_V=2, n_H=2, scenario="C", base_seed=20260430,
    )
    print(f"sampled {len(economies)} in {time.time()-t0:.1f}s")

    skipped_solve = 0
    skipped_kb = 0
    skipped_dir = 0
    skipped_emp = 0
    accepted = 0

    for idx, item in enumerate(economies):
        econ: Economy = item["econ"]
        eta_ = float(item.get("eta_s", 0.0))
        eps_ = float(item.get("eps_s", 0.05))
        pi_H_ = float(item.get("pi_H", 0.5))

        sol = solve_full(econ, eta=eta_, eps=eps_, pi_H=pi_H_)
        if sol is None:
            skipped_solve += 1
            continue
        K_b, rho_Kb = estimate_K_b(econ, sol, pi_H_, h=1e-4)
        if not math.isfinite(rho_Kb):
            skipped_kb += 1
            continue

        diag = directional_products(econ, sol, eta_, eps_, pi_H_, h=1e-4)
        if diag is None:
            skipped_dir += 1
            continue

        C_ref = C_theoretical_refined(
            econ, sol, eps_, pi_H_, rho_Kb,
            ratio_P1=diag["ratio_P1_matmat"], ratio_P2=diag["ratio_P2_matvec"],
            tight_threshold=0.9,
        )

        emp = empirical_C(econ, eta_, eps_, pi_H_, k=0, j=0, h=1e-5)
        if emp is None or abs(emp.get("G2_static", 0)) < 1e-9:
            skipped_emp += 1
            continue

        max_share = C_ref["max_share"]
        align = C_ref["align_baseline"]
        denom_emp = max(align * pi_H_ * max_share, 1e-6)
        C_emp_basket = abs(emp["delta_basket"] / emp["G2_static"]) / denom_emp
        C_emp_eps = abs(emp["delta_eps"] / emp["G2_static"]) / denom_emp
        C_emp = max(C_emp_basket, C_emp_eps)

        row = {
            "idx": idx,
            "rho_VV": diag["rho_VV"], "r_V": diag["r_V"],
            "(1+rV)*rho_VV": diag["(1+rV)*rho_VV"],
            "ratio_P1_matmat": diag["ratio_P1_matmat"],
            "ratio_P1_directional_pH": diag["ratio_P1_directional_pH"],
            "ratio_P2_matvec": diag["ratio_P2_matvec"],
            "norm_S_V": diag["norm_S_V"],
            "norm_tilde_A_HV": diag["norm_tilde_A_HV"],
            "norm_S_V_AHV": diag["norm_S_V_AHV"],
            "norm_A_VH": diag["norm_A_VH"],
            "norm_grad_b_chi": diag["norm_grad_b_chi"],
            "norm_A_VHt_grad_b_chi": diag["norm_A_VHt_grad_b_chi"],
            "C_theo_orig": C_ref["C_theo_orig"],
            "C_theo_refined_consv": C_ref["C_theo_refined_consv"],
            "C_theo_refined_observed": C_ref["C_theo_refined_observed"],
            "C_theo_basket_orig": C_ref["C_theo_basket_orig"],
            "C_theo_basket_refined_consv": C_ref["C_theo_basket_refined_consv"],
            "C_theo_basket_refined_observed": C_ref["C_theo_basket_refined_observed"],
            "C_theo_eps_orig": C_ref["C_theo_eps_orig"],
            "C_theo_eps_refined_consv": C_ref["C_theo_eps_refined_consv"],
            "C_theo_eps_refined_observed": C_ref["C_theo_eps_refined_observed"],
            "P1_tight_applied": C_ref["P1_tight_applied"],
            "P2_tight_applied": C_ref["P2_tight_applied"],
            "sraffa_VV": C_ref["sraffa_VV"],
            "sraffa_HH": C_ref["sraffa_HH"],
            "basket_amp": C_ref["basket_amp"],
            "C_emp_basket": C_emp_basket,
            "C_emp_eps": C_emp_eps,
            "C_emp": C_emp,
            "rho_Kb": rho_Kb,
            "pi_H": pi_H_, "eps": eps_, "eta": eta_,
        }
        rows.append(row)
        accepted += 1
        if accepted % 20 == 0:
            print(f"  [progress] accepted {accepted}, last cos_P1={diag['ratio_P1_matmat']:.3f}, "
                  f"cos_P2={diag['ratio_P2_matvec']:.3f}")

    print(f"\n[accepted {accepted}/{len(economies)}] "
          f"skipped solve={skipped_solve}, kb={skipped_kb}, dir={skipped_dir}, emp={skipped_emp}")

    # ============================== save CSV ==============================
    if rows:
        csv_path = HERE / "22-obs6-directional-norms.csv"
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"[csv] {csv_path}")

    # ============================== aggregate ==============================
    arr = lambda key: np.array([r[key] for r in rows], dtype=float)

    def quantiles(a: np.ndarray) -> dict:
        finite = a[np.isfinite(a)]
        if finite.size == 0:
            return {"median": float("nan"), "q05": float("nan"), "q95": float("nan"), "n": 0}
        return {
            "median": float(np.median(finite)),
            "q05": float(np.percentile(finite, 5)),
            "q95": float(np.percentile(finite, 95)),
            "n": int(finite.size),
        }

    summary: dict = {
        "accepted": accepted,
        "P1_matmat_cos": quantiles(arr("ratio_P1_matmat")),
        "P1_directional_pH_cos": quantiles(arr("ratio_P1_directional_pH")),
        "P2_matvec_cos": quantiles(arr("ratio_P2_matvec")),
        "norm_S_V_AHV_over_normprod": quantiles(arr("ratio_P1_matmat")),  # alias
        # Tight-fraction (cos > 0.9)
        "P1_tight_pct_above_0p9": float(np.mean(arr("ratio_P1_matmat") >= 0.9) * 100),
        "P2_tight_pct_above_0p9": float(np.mean(arr("ratio_P2_matvec") >= 0.9) * 100),
        # Bound stats
        "C_theo_orig": quantiles(arr("C_theo_orig")),
        "C_theo_refined_consv": quantiles(arr("C_theo_refined_consv")),
        "C_theo_refined_observed": quantiles(arr("C_theo_refined_observed")),
        "C_emp": quantiles(arr("C_emp")),
        # Gap factors (finite-mask aware)
        "gap_orig_median": float(np.nanmedian(arr("C_theo_orig") / np.maximum(arr("C_emp"), 1e-12))),
        "gap_consv_median": float(np.nanmedian(arr("C_theo_refined_consv") / np.maximum(arr("C_emp"), 1e-12))),
        "gap_observed_median": float(np.nanmedian(arr("C_theo_refined_observed") / np.maximum(arr("C_emp"), 1e-12))),
        "gap_orig_q95": float(np.nanpercentile(arr("C_theo_orig") / np.maximum(arr("C_emp"), 1e-12), 95)),
        "gap_consv_q95": float(np.nanpercentile(arr("C_theo_refined_consv") / np.maximum(arr("C_emp"), 1e-12), 95)),
        "gap_observed_q95": float(np.nanpercentile(arr("C_theo_refined_observed") / np.maximum(arr("C_emp"), 1e-12), 95)),
        # Per-channel diagnostics: where does C_theo come from?
        "C_theo_orig_eps_dominates_pct": float(np.mean(arr("C_theo_eps_orig") > arr("C_theo_basket_orig")) * 100),
        "C_theo_orig_basket_dominates_pct": float(np.mean(arr("C_theo_basket_orig") >= arr("C_theo_eps_orig")) * 100),
        # Reduction factors
        "reduction_factor_consv_median": float(np.nanmedian(arr("C_theo_orig") / np.maximum(arr("C_theo_refined_consv"), 1e-12))),
        "reduction_factor_observed_median": float(np.nanmedian(arr("C_theo_orig") / np.maximum(arr("C_theo_refined_observed"), 1e-12))),
        "reduction_factor_consv_q95": float(np.nanpercentile(arr("C_theo_orig") / np.maximum(arr("C_theo_refined_consv"), 1e-12), 95)),
        "reduction_factor_observed_q95": float(np.nanpercentile(arr("C_theo_orig") / np.maximum(arr("C_theo_refined_observed"), 1e-12), 95)),
    }

    print("\n[summary] cosine quantiles:")
    print(f"  P1 matmat cos:    median={summary['P1_matmat_cos']['median']:.3f}, "
          f"q05={summary['P1_matmat_cos']['q05']:.3f}, q95={summary['P1_matmat_cos']['q95']:.3f}")
    print(f"  P1 dir pH cos:    median={summary['P1_directional_pH_cos']['median']:.3f}, "
          f"q05={summary['P1_directional_pH_cos']['q05']:.3f}, q95={summary['P1_directional_pH_cos']['q95']:.3f}")
    print(f"  P2 matvec cos:    median={summary['P2_matvec_cos']['median']:.3f}, "
          f"q05={summary['P2_matvec_cos']['q05']:.3f}, q95={summary['P2_matvec_cos']['q95']:.3f}")
    print(f"  P1 tight pct (>=0.9): {summary['P1_tight_pct_above_0p9']:.1f}%")
    print(f"  P2 tight pct (>=0.9): {summary['P2_tight_pct_above_0p9']:.1f}%")
    print("\n[summary] gap factor:")
    print(f"  C_theo_orig             median={summary['C_theo_orig']['median']:.3g}, q95={summary['C_theo_orig']['q95']:.3g}")
    print(f"  C_theo_refined_consv    median={summary['C_theo_refined_consv']['median']:.3g}, q95={summary['C_theo_refined_consv']['q95']:.3g}")
    print(f"  C_theo_refined_observed median={summary['C_theo_refined_observed']['median']:.3g}, q95={summary['C_theo_refined_observed']['q95']:.3g}")
    print(f"  C_emp                   median={summary['C_emp']['median']:.3g}, q95={summary['C_emp']['q95']:.3g}")
    print(f"  gap median (orig):              {summary['gap_orig_median']:.2f}x")
    print(f"  gap median (consv refined):     {summary['gap_consv_median']:.2f}x")
    print(f"  gap median (observed refined):  {summary['gap_observed_median']:.2f}x")
    print(f"  gap q95 (orig):                 {summary['gap_orig_q95']:.2f}x")
    print(f"  gap q95 (consv refined):        {summary['gap_consv_q95']:.2f}x")
    print(f"  gap q95 (observed refined):     {summary['gap_observed_q95']:.2f}x")
    print(f"  reduction factor median (consv):    {summary['reduction_factor_consv_median']:.2f}x")
    print(f"  reduction factor median (observed): {summary['reduction_factor_observed_median']:.2f}x")
    print(f"  channel split: eps dominates in {summary['C_theo_orig_eps_dominates_pct']:.0f}% of econs, "
          f"basket in {summary['C_theo_orig_basket_dominates_pct']:.0f}%")

    out["summary"] = summary

    # ============================== counterex C2.0 ==============================
    print("\n" + "=" * 78)
    print("Counterex C2.0: directional check + refined C_theo")
    print("=" * 78)
    with (HERE / "11-counterex-C2.0.json").open() as f:
        d = json.load(f)
    econ_cx = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    sol_cx = solve_full(econ_cx, eta=float(d["eta"]), eps=float(d["eps"]),
                        pi_H=float(d["pi_H"]))
    if sol_cx is not None:
        diag_cx = directional_products(econ_cx, sol_cx, eta=float(d["eta"]),
                                        eps=float(d["eps"]), pi_H=float(d["pi_H"]),
                                        h=1e-4)
        K_b_cx, rho_Kb_cx = estimate_K_b(econ_cx, sol_cx, float(d["pi_H"]), h=1e-4)
        C_target = float(d["C"])
        if diag_cx is not None and math.isfinite(rho_Kb_cx):
            C_ref_cx = C_theoretical_refined(
                econ_cx, sol_cx, float(d["eps"]), float(d["pi_H"]), rho_Kb_cx,
                ratio_P1=diag_cx["ratio_P1_matmat"],
                ratio_P2=diag_cx["ratio_P2_matvec"],
                tight_threshold=0.9,
            )
            print(f"  C_target          = {C_target}")
            print(f"  ratio_P1 (matmat) = {diag_cx['ratio_P1_matmat']:.4f}")
            print(f"  ratio_P1 (pH dir) = {diag_cx['ratio_P1_directional_pH']:.4f}")
            print(f"  ratio_P2 (matvec) = {diag_cx['ratio_P2_matvec']:.4f}")
            print(f"  C_theo_orig       = {C_ref_cx['C_theo_orig']:.4g}")
            print(f"  C_theo_refined_consv    = {C_ref_cx['C_theo_refined_consv']:.4g}")
            print(f"  C_theo_refined_observed = {C_ref_cx['C_theo_refined_observed']:.4g}")
            print(f"  P1 tight applied  = {C_ref_cx['P1_tight_applied']}")
            print(f"  P2 tight applied  = {C_ref_cx['P2_tight_applied']}")
            print(f"  gap orig                = {C_ref_cx['C_theo_orig']/max(C_target, 1e-9):.1f}x")
            print(f"  gap consv refined       = {C_ref_cx['C_theo_refined_consv']/max(C_target, 1e-9):.1f}x")
            print(f"  gap observed refined    = {C_ref_cx['C_theo_refined_observed']/max(C_target, 1e-9):.1f}x")
            out["counterex"] = {
                "C_target": C_target,
                "ratio_P1_matmat": float(diag_cx["ratio_P1_matmat"]) if math.isfinite(diag_cx["ratio_P1_matmat"]) else None,
                "ratio_P1_directional_pH": float(diag_cx["ratio_P1_directional_pH"]) if math.isfinite(diag_cx["ratio_P1_directional_pH"]) else None,
                "ratio_P2_matvec": float(diag_cx["ratio_P2_matvec"]) if math.isfinite(diag_cx["ratio_P2_matvec"]) else None,
                "C_theo_orig": float(C_ref_cx["C_theo_orig"]),
                "C_theo_refined_consv": float(C_ref_cx["C_theo_refined_consv"]),
                "C_theo_refined_observed": float(C_ref_cx["C_theo_refined_observed"]),
                "P1_tight_applied": bool(C_ref_cx["P1_tight_applied"]),
                "P2_tight_applied": bool(C_ref_cx["P2_tight_applied"]),
                "gap_orig": float(C_ref_cx["C_theo_orig"]/max(C_target, 1e-9)),
                "gap_consv": float(C_ref_cx["C_theo_refined_consv"]/max(C_target, 1e-9)),
                "gap_observed": float(C_ref_cx["C_theo_refined_observed"]/max(C_target, 1e-9)),
            }

    # ============================== save JSON ==============================
    out_json = HERE / "22-obs6-directional-norms-summary.json"

    def safe(v):
        if isinstance(v, (np.floating, np.integer)):
            return float(v)
        if isinstance(v, np.ndarray):
            return v.tolist()
        if isinstance(v, dict):
            return {k: safe(x) for k, x in v.items()}
        if isinstance(v, list):
            return [safe(x) for x in v]
        if isinstance(v, float):
            if math.isnan(v): return None
            if math.isinf(v): return "inf" if v > 0 else "-inf"
            return v
        return v

    with open(out_json, "w") as fh:
        json.dump(safe(out), fh, indent=2)
    print(f"\n[json] {out_json}")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--target", type=int, default=200)
    p.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = p.parse_args()
    target = 30 if args.mode == "smoke" else args.target
    main(target=target)
