"""
Frente (b) round-2 — responde a Critic 1.

Objetivos:
1. Avaliar rho(K_b), S_V, S_H, eps_amp, basket_amp, C_theo no counterex C2.0.
2. Verificar (1+r_V)*rho(A_VV) < 1 — condicao necessaria para S_V existir.
3. Derivar rho* threshold para S_V finito.
4. Stratified sweep rho(A_VV) in [0.50, 0.95] em economias K_composite-like:
   medir C_theo, S_V, ratio C_theo/C_emp, identificar onde diverge.
5. Direcionalidade conjunta (escopo reduzido se time tight): produto interno
   db/dc . grad_b chi vs produto de normas, nas mesmas economias amostradas.

Reusa helpers de 10-frente-b-schur-complement.py.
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

# Reuse helpers from round-1 script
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

# beta2 helpers for alignment
_spec_a = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_b2 = importlib.util.module_from_spec(_spec_a)
_spec_a.loader.exec_module(_b2)
align_bH_AVH = _b2.align_bH_AVH

RNG = np.random.default_rng(20260430)


# ============================================================================
# STEP 1 — Single-point evaluation on the counterex C2.0
# ============================================================================

def evaluate_counterex_C2() -> dict:
    """Load 11-counterex-C2.0.json and compute round-1 quantities at that point.

    Returns dict with rho(K_b), S_V, S_H, eps_amp, basket_amp, C_theo, plus
    diagnostic flags about whether (1+r_V)*rho(A_VV) < 1.
    """
    with (HERE / "11-counterex-C2.0.json").open() as f:
        d = json.load(f)

    econ = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])
    C = float(d["C"])

    sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        return {"error": "solve_full returned None on counterex"}

    rho_VV = perron_root(econ.A_VV)
    rho_HH = perron_root(econ.A_HH)
    r_V = float(sol["r_V"])
    r_H = float(sol["r_H"])

    # CRITICAL CHECK: does S_V exist? Need (1+r_V) * rho(A_VV) < 1.
    sraffa_V_well_defined = (1.0 + r_V) * rho_VV < 1.0 - 1e-9
    sraffa_H_well_defined = (1.0 + r_H) * rho_HH < 1.0 - 1e-9

    # Compute S_V if well-defined, else NaN with explicit reason.
    if sraffa_V_well_defined:
        S_V = sraffa_norm(econ.A_VV, 1.0 + r_V)
        S_V_status = "well-defined"
    else:
        # The matrix (I - (1+r_V)A_VV) is singular or near-singular; norm of inv is infinite/undefined.
        S_V = float("inf")
        S_V_status = (
            f"DIVERGENT: (1+r_V)*rho(A_VV)={((1+r_V)*rho_VV):.6f} "
            f">= 1; (I - (1+r_V) A_VV)^-1 does not exist as bounded operator"
        )
    if sraffa_H_well_defined:
        S_H = sraffa_norm(econ.A_HH, 1.0 + r_H)
        S_H_status = "well-defined"
    else:
        S_H = float("inf")
        S_H_status = (
            f"DIVERGENT: (1+r_H)*rho(A_HH)={((1+r_H)*rho_HH):.6f} >= 1"
        )

    # rho(K_b)
    K_b, rho_Kb = estimate_K_b(econ, sol, pi_H, h=1e-4)

    # Now run C_theoretical (which uses sraffa_norm internally; will reproduce the
    # divergence if applicable). We patch by branching for clarity.
    L_H = float(econ.l_H @ econ.q_H)
    norm_AHV = float(np.linalg.norm(econ.tilde_A_HV, ord=2))
    norm_AVH = float(np.linalg.norm(econ.A_VH, ord=2))
    norm_eta = float(np.linalg.norm(econ.eta_compose, ord=2))
    max_share_min = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-12))

    # eps and basket amplifiers
    eps_amp = (eps * norm_AHV * S_V) if math.isfinite(S_V) else float("inf")
    if math.isfinite(rho_Kb) and rho_Kb < 1.0:
        IKb_inv_norm = 1.0 / max(1.0 - rho_Kb, 1e-12)
    else:
        IKb_inv_norm = float("nan")
    basket_amp = (
        (pi_H * econ.alpha_H / max(L_H, 1e-12)) * IKb_inv_norm * norm_eta
        if math.isfinite(IKb_inv_norm) else float("nan")
    )

    # Alignment & C_theo
    chi0 = float(sol["chi"])
    bH_eq = sol["b_H"]
    al = abs(align_bH_AVH(bH_eq, econ.A_VH)["cos_dep"])
    ms_eq = float(bH_eq.max() / bH_eq.sum())
    c1_emp = 0.126
    denom = max(c1_emp * (1.0 - ms_eq) * chi0 * max(ms_eq, 1e-3) * max(al, 1e-3), 1e-12)
    C_theo_basket = (basket_amp * S_H * norm_AVH / denom) if math.isfinite(basket_amp) and math.isfinite(S_H) else float("inf")
    C_theo_eps = (eps_amp * S_H * norm_AVH / denom) if math.isfinite(eps_amp) and math.isfinite(S_H) else float("inf")
    C_theo = max(C_theo_basket, C_theo_eps)

    return {
        "scenario": "counterex_C2.0",
        "C_target": C,
        "n_V": econ.A_VV.shape[0], "n_H": econ.A_HH.shape[0],
        "rho_VV": rho_VV, "rho_HH": rho_HH,
        "r_V": r_V, "r_H": r_H,
        "(1+rV)*rho_VV": (1.0 + r_V) * rho_VV,
        "(1+rH)*rho_HH": (1.0 + r_H) * rho_HH,
        "S_V": S_V, "S_V_status": S_V_status,
        "S_H": S_H, "S_H_status": S_H_status,
        "rho_Kb": float(rho_Kb),
        "rho_Kb_lt_1": bool(rho_Kb < 1.0) if math.isfinite(rho_Kb) else False,
        "1_over_1_minus_rho_Kb": float(IKb_inv_norm),
        "norm_AHV": norm_AHV, "norm_AVH": norm_AVH, "norm_eta": norm_eta,
        "alpha_H": econ.alpha_H, "L_H": L_H, "pi_H": pi_H,
        "eps": eps, "eta": eta,
        "eps_amp": float(eps_amp), "basket_amp": float(basket_amp),
        "chi0": chi0, "max_share_eq": ms_eq, "align": al,
        "C_theo_basket": float(C_theo_basket),
        "C_theo_eps": float(C_theo_eps),
        "C_theo": float(C_theo),
        "C_theo_finite": bool(math.isfinite(C_theo)),
    }


# ============================================================================
# STEP 2 — Necessary rho* derivation
# ============================================================================

def derive_rho_star(r_V_typical: float = 0.4, S_V_target: float = 10.0) -> dict:
    """Derive rho* threshold for S_V finite and S_V <= target.

    For S_V to exist as finite operator norm, need (1+r_V)*rho* < 1, i.e.
    rho* < 1/(1+r_V).

    For S_V bounded by S_target (a chosen tightness): conservatively, in the
    spectral case
        ||(I - beta A)^-1||_2 ~ 1/(1 - beta*rho(A))
    so rho* < (1 - 1/S_target) / (1+r_V).
    """
    rho_existence = 1.0 / (1.0 + r_V_typical)
    rho_bound = (1.0 - 1.0 / S_V_target) / (1.0 + r_V_typical)
    return {
        "r_V_typical": r_V_typical,
        "S_V_target": S_V_target,
        "rho_star_existence": rho_existence,  # S_V finite at all
        "rho_star_for_S_V_bounded": rho_bound,  # S_V <= S_V_target
        "interpretation": (
            f"For r_V ~ {r_V_typical}, S_V finite requires rho(A_VV) < {rho_existence:.4f}; "
            f"S_V <= {S_V_target} requires rho(A_VV) < {rho_bound:.4f}. "
            f"Counterex has rho(A_VV)=0.945, which violates BOTH (since "
            f"(1+r_V)*0.945 = {(1+r_V_typical)*0.945:.4f} > 1 for r_V > 0.058)."
        ),
    }


# ============================================================================
# STEP 3 — Stratified sweep over rho(A_VV)
# ============================================================================

def stratified_sweep_rho_VV(n_target: int = 100,
                            rho_bins: list[tuple[float, float]] = None) -> list[dict]:
    """Sample economies and bin by rho(A_VV). For each bin, compute round-1
    quantities. Goal: see whether C_theo diverges as rho(A_VV) -> 1.

    Strategy: oversample (~3x target) and filter by rho_VV bins.
    """
    if rho_bins is None:
        rho_bins = [(0.50, 0.65), (0.65, 0.75), (0.75, 0.85),
                    (0.85, 0.92), (0.92, 0.97)]

    print(f"[step3] sampling pool to fill bins {rho_bins} ...")
    t0 = time.time()
    # Sample a larger pool then filter by rho_VV
    pool = sample_robust_economies(n_target=n_target * 6, n_V=2, n_H=2,
                                    scenario="C", base_seed=20260430,
                                    chi_0_band=(0.30, 0.85),
                                    max_attempts_factor=80)
    print(f"[step3] pool of {len(pool)} sampled in {time.time()-t0:.1f}s")

    # Bin
    binned: dict[tuple[float, float], list[dict]] = {b: [] for b in rho_bins}
    for item in pool:
        rho_vv = float(item["rho_VV"])
        for b in rho_bins:
            if b[0] <= rho_vv < b[1]:
                binned[b].append(item)
                break

    print("[step3] bin sizes (raw):")
    for b, lst in binned.items():
        print(f"  rho_VV in [{b[0]:.2f}, {b[1]:.2f}): {len(lst)}")

    rows = []
    for b, lst in binned.items():
        # cap each bin
        bin_target = max(15, n_target // len(rho_bins))
        for item in lst[:bin_target]:
            econ: Economy = item["econ"]
            eta_ = float(item.get("eta_s", 0.0))
            eps_ = float(item.get("eps_s", 0.05))
            pi_H_ = float(item.get("pi_H", 0.5))

            sol = solve_full(econ, eta=eta_, eps=eps_, pi_H=pi_H_)
            if sol is None:
                continue
            rho_VV = float(item["rho_VV"])
            rho_HH = float(item["rho_HH"])
            r_V = float(sol["r_V"]); r_H = float(sol["r_H"])

            sraffa_V_well = (1.0 + r_V) * rho_VV < 1.0 - 1e-9
            sraffa_H_well = (1.0 + r_H) * rho_HH < 1.0 - 1e-9
            S_V = sraffa_norm(econ.A_VV, 1.0 + r_V) if sraffa_V_well else float("inf")
            S_H = sraffa_norm(econ.A_HH, 1.0 + r_H) if sraffa_H_well else float("inf")

            K_b, rho_Kb = estimate_K_b(econ, sol, pi_H_, h=1e-4)
            if not math.isfinite(rho_Kb):
                continue

            # C theoretical (round-1 formula)
            C_theo_dict = C_theoretical(econ, sol, eps_, pi_H_, rho_Kb)

            # C empirical (basket and eps channels)
            emp = empirical_C(econ, eta_, eps_, pi_H_, k=0, j=0, h=1e-5)

            row = {
                "rho_VV_bin_lo": b[0], "rho_VV_bin_hi": b[1],
                "rho_VV": rho_VV, "rho_HH": rho_HH,
                "r_V": r_V, "r_H": r_H,
                "S_V": S_V, "S_V_finite": bool(math.isfinite(S_V)),
                "S_H": S_H,
                "rho_Kb": rho_Kb,
                "C_theo_basket": C_theo_dict["C_theo_basket"],
                "C_theo_eps": C_theo_dict["C_theo_eps"],
                "C_theo": C_theo_dict["C_theo"],
                "eps_amp": C_theo_dict["eps_amplifier"],
                "basket_amp": C_theo_dict["basket_amplifier"],
                "chi0": C_theo_dict["chi0"],
                "max_share": C_theo_dict["max_share"],
                "align": C_theo_dict["align"],
                "pi_H": pi_H_, "eps": eps_, "eta": eta_,
                "alpha_H": econ.alpha_H,
                "G2_full": emp["G2_full"] if emp else float("nan"),
                "C_emp_basket": (
                    abs(emp["delta_basket"] / emp["G2_static"]) /
                    max(C_theo_dict["align"] * pi_H_ * C_theo_dict["max_share"], 1e-6)
                ) if (emp and abs(emp.get("G2_static", 0)) > 1e-9) else float("nan"),
            }
            rows.append(row)

    return rows


# ============================================================================
# STEP 4 — Directional inner product (lightweight)
# ============================================================================

def directional_diagnostic(econ: Economy, sol: dict, pi_H: float,
                            h: float = 1e-4) -> Optional[dict]:
    """Compare ||grad_b chi||_2 * ||db_H/dc||_2 (operator-norm bound)
    vs |grad_b chi . db_H/dc| (effective directional contribution).

    Lightweight: derivative w.r.t. c (cost vector) using a single direction —
    use perturbation of A_VH[0,0] as proxy (cost feeds in via p_V*A_VH + l_H).

    Returns dict with grad_b_chi, grad_b_chi_norm, db_dc_norm, |inner|, ratio.
    """
    n_H = econ.A_HH.shape[0]
    # grad_b chi via FD on b_min (basket exogenous if pi_H = 0)
    grad_b_chi = np.zeros(n_H)
    chi0 = float(sol["chi"])
    for k in range(n_H):
        b_p = econ.b_min.copy(); b_p[k] += h
        b_m = econ.b_min.copy(); b_m[k] -= h
        if (b_p <= 0).any() or (b_m <= 0).any():
            return None
        econ_p = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=b_p, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        econ_m = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=b_m, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        sp = solve_full(econ_p, eta=0.0, eps=0.0, pi_H=0.0)
        sm = solve_full(econ_m, eta=0.0, eps=0.0, pi_H=0.0)
        if sp is None or sm is None:
            return None
        grad_b_chi[k] = (sp["chi"] - sm["chi"]) / (2 * h)

    # db/dc proxy: pick c-direction = (1, 0, ...) and compute db_H/dc[0]
    # via a perturbation that mimics changing l_H[0] (cost term)
    db_dc = np.zeros(n_H)
    for k in range(n_H):
        l_p = econ.l_H.copy(); l_p[k] += h
        l_m = econ.l_H.copy(); l_m[k] -= h
        econ_p = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=l_p, b_min=econ.b_min, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        econ_m = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=l_m, b_min=econ.b_min, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        sp = solve_full(econ_p, eta=0.0, eps=0.0, pi_H=pi_H)
        sm = solve_full(econ_m, eta=0.0, eps=0.0, pi_H=pi_H)
        if sp is None or sm is None:
            return None
        # db/dl_k via proxy: change in b_H equilibrium when cost component k changes
        db_dc[k] = float(np.linalg.norm(sp["b_H"] - sm["b_H"])) / (2 * h)

    g_norm = float(np.linalg.norm(grad_b_chi))
    db_norm = float(np.linalg.norm(db_dc))
    inner = float(abs(grad_b_chi @ db_dc))
    ratio = inner / max(g_norm * db_norm, 1e-15)  # cosine of alignment
    return {
        "grad_b_chi_norm": g_norm,
        "db_dc_norm": db_norm,
        "inner_abs": inner,
        "operator_norm_product": g_norm * db_norm,
        "directional_ratio_cos": ratio,
    }


# ============================================================================
# Driver
# ============================================================================

def main():
    out = {}

    print("=" * 78)
    print("STEP 1 — Counterex C2.0 single-point evaluation")
    print("=" * 78)
    cx = evaluate_counterex_C2()
    out["step1_counterex"] = cx
    for k, v in cx.items():
        if isinstance(v, float):
            print(f"  {k}: {v:.6g}")
        else:
            print(f"  {k}: {v}")

    print("\n" + "=" * 78)
    print("STEP 2 — Necessary rho* derivation")
    print("=" * 78)
    # Use r_V from counterex if available, else typical
    r_V_use = cx.get("r_V", 0.4) if math.isfinite(cx.get("r_V", float("nan"))) else 0.4
    rho_star = derive_rho_star(r_V_typical=r_V_use, S_V_target=10.0)
    out["step2_rho_star"] = rho_star
    for k, v in rho_star.items():
        print(f"  {k}: {v}")
    # Also compute for a generic r_V = 0.4 for paper reference
    rho_star_generic = derive_rho_star(r_V_typical=0.4, S_V_target=10.0)
    out["step2_rho_star_generic_r04"] = rho_star_generic
    print("\n  Generic r_V=0.4 reference:")
    for k, v in rho_star_generic.items():
        print(f"    {k}: {v}")

    print("\n" + "=" * 78)
    print("STEP 3 — Stratified sweep rho(A_VV) in [0.50, 0.97]")
    print("=" * 78)
    rows = stratified_sweep_rho_VV(n_target=80)
    out["step3_n_rows"] = len(rows)
    print(f"[step3] {len(rows)} economies in sweep")

    if rows:
        # save CSV
        csv_path = HERE / "14-frente-b-round2-sweep.csv"
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"[step3] CSV: {csv_path}")

        # Aggregate by bin
        bins = {}
        for r in rows:
            key = (r["rho_VV_bin_lo"], r["rho_VV_bin_hi"])
            bins.setdefault(key, []).append(r)
        bin_summary = []
        for key, lst in sorted(bins.items()):
            S_V_arr = np.array([r["S_V"] for r in lst], dtype=float)
            C_theo_arr = np.array([r["C_theo"] for r in lst], dtype=float)
            C_emp_arr = np.array([r["C_emp_basket"] for r in lst], dtype=float)
            S_V_finite_pct = 100.0 * float(np.mean(np.isfinite(S_V_arr)))
            bin_summary.append({
                "bin": f"[{key[0]:.2f}, {key[1]:.2f})",
                "n": len(lst),
                "S_V_finite_pct": S_V_finite_pct,
                "S_V_median_finite": float(np.nanmedian(S_V_arr[np.isfinite(S_V_arr)])) if np.any(np.isfinite(S_V_arr)) else float("nan"),
                "S_V_max_finite": float(np.nanmax(S_V_arr[np.isfinite(S_V_arr)])) if np.any(np.isfinite(S_V_arr)) else float("nan"),
                "C_theo_median_finite": float(np.nanmedian(C_theo_arr[np.isfinite(C_theo_arr)])) if np.any(np.isfinite(C_theo_arr)) else float("nan"),
                "C_theo_q95_finite": float(np.nanpercentile(C_theo_arr[np.isfinite(C_theo_arr)], 95)) if np.sum(np.isfinite(C_theo_arr)) > 1 else float("nan"),
                "C_emp_median": float(np.nanmedian(C_emp_arr)),
                "C_theo_finite_pct": 100.0 * float(np.mean(np.isfinite(C_theo_arr))),
            })
        out["step3_bin_summary"] = bin_summary
        print("\n[step3] Bin summary:")
        for s in bin_summary:
            print(f"  {s['bin']}: n={s['n']}, S_V_finite={s['S_V_finite_pct']:.0f}%, "
                  f"S_V_med={s['S_V_median_finite']:.3g}, S_V_max={s['S_V_max_finite']:.3g}, "
                  f"C_theo_med={s['C_theo_median_finite']:.3g}, C_emp_med={s['C_emp_median']:.3g}")

    print("\n" + "=" * 78)
    print("STEP 4 — Directional diagnostic (light, on counterex + 5 K_composite)")
    print("=" * 78)
    # Counterex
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
        diag_cx = directional_diagnostic(econ_cx, sol_cx, pi_H=float(d["pi_H"]))
        out["step4_directional_counterex"] = diag_cx
        print(f"  counterex C2.0:")
        if diag_cx:
            for k, v in diag_cx.items():
                print(f"    {k}: {v}")
    # 5 K_composite economies
    print("\n  K_composite sample (5 economies):")
    pool_small = sample_robust_economies(
        n_target=5, n_V=2, n_H=2, scenario="C", base_seed=20260501)
    diag_K = []
    for item in pool_small:
        econ = item["econ"]
        sol = solve_full(econ, eta=item["eta_s"], eps=item["eps_s"],
                         pi_H=item["pi_H"])
        if sol is None:
            continue
        d2 = directional_diagnostic(econ, sol, pi_H=item["pi_H"])
        if d2:
            diag_K.append(d2)
            print(f"    cos_align={d2['directional_ratio_cos']:.3f}, "
                  f"opnorm_prod={d2['operator_norm_product']:.3g}, "
                  f"|inner|={d2['inner_abs']:.3g}")
    out["step4_directional_K_composite"] = diag_K
    if diag_K:
        ratios = [d["directional_ratio_cos"] for d in diag_K]
        print(f"  K_composite cos_align: median={np.median(ratios):.3f}, "
              f"min={min(ratios):.3f}, max={max(ratios):.3f}")

    # Persist
    out_json = HERE / "14-frente-b-round2-summary.json"
    # Defensive: convert any non-JSON-serializable values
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
    print(f"\n[done] summary JSON: {out_json}")


if __name__ == "__main__":
    main()
