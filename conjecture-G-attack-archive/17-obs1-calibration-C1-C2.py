"""
Frente Obstaculo 1 — Calibracao analitica e empirica de (C_1, C_2)
no candidato refatorado G_refined^{(2),new}.

Forma alvo:
  G_refined^{(2),new}(theta; C_1, C_2)
    := (1 - max_h) chi_0
       - C_1 * align * pi_H * max_h / (1 - rho(K_b))
       - C_2 * eps * S_V * align * max_h

onde S_V := ||(I - (1+r_V) A_VV)^{-1}||_2 (operator norm exata, nao bound espectral).

Tarefa:
  (1) Derivar C_1 (canal basket) via Schur-complement em B_j^{(basket)}.
  (2) Derivar C_2 (canal eps) via Schur-complement em B_j^{(eps)}.
  (3) Verificar empiricamente em 200 economias K_composite + counterex Canal B:
       - FP/FN counts da implicacao G_refined^{(2),new} > 0 => G_2 > 0
       - Tightness vs C empirico
  (4) Cota explicita se derivacao fechada nao emergir.

Honestidade: derivacao gera COTAS via produtos espectrais — LEMA condicional,
nao TEOREMA, conforme advisor warned.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import math
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
SUF = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))

from adversarial_search import Economy, solve_full  # noqa: E402
from sufficient_condition_search import sample_robust_economies  # noqa: E402

# Reuse helpers from Frente 10 (Schur-complement)
_spec_b = importlib.util.spec_from_file_location(
    "_frente_b_r1", HERE / "10-frente-b-schur-complement.py"
)
_b = importlib.util.module_from_spec(_spec_b)
_spec_b.loader.exec_module(_b)
estimate_K_b = _b.estimate_K_b
perron_root = _b.perron_root
sraffa_norm = _b.sraffa_norm
empirical_C = _b.empirical_C

# Beta2 helpers (alignment)
_spec_a = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_b2 = importlib.util.module_from_spec(_spec_a)
_spec_a.loader.exec_module(_b2)
align_bH_AVH = _b2.align_bH_AVH

RNG = np.random.default_rng(20260430)

# Fixed empirical c1 from Frente 08 (lower bound on copositivity gap).
C1_INF = 0.126


# ============================================================================
# DERIVATION OF C_1 AND C_2 — operator-norm bounds via Schur-complement
# ============================================================================
#
# Setup: G_2 = G_2^{static} + delta_basket + delta_eps + residual.
# In Frente 10/14, the Schur-complement bound is:
#
#   |delta_basket| <= ||B_j^{(basket)}||_op * ||q_H||_2^2
#   |delta_eps|    <= ||B_j^{(eps)}||_op    * ||q_H||_2^2
#
# Each of these operator norms factorizes via the IFT chain:
#
#   ||B_j^{(basket)}||_op
#       <= ||grad_b chi||_2 * ||db/dc||_op * ||grad_c Sigma_H||_op
#                                          * ||A_VH||_2 (channel V-H)
#
# where the basket fixed point inverse is
#
#   ||db/dc||_op <= 1/(1 - rho(K_b))
#
# and the basket sensitivity scales as
#
#   db/dc \sim (alpha_H pi_H / L_H) * eta * grad_b Sigma_H
#
# The same chain decomposed on the eps channel:
#
#   ||B_j^{(eps)}||_op
#       <= eps * ||tilde A_HV||_2 * ||S_V||_op
#                                * ||grad_c Sigma_H||_op * ||A_VH||_2 * ||grad_b chi||_2
#
# Now extracting the structural pieces that already appear in
# G_refined^{(2),new} (align, pi_H, max_h, eps, S_V, 1/(1-rho(K_b))), the
# residual constants are:
#
#   C_1^{theo} = (1 / c_1) * (alpha_H / L_H) * ||eta||_2 * S_H * ||A_VH||_2
#                    * ||grad_b chi||_2 * (1 / [(1 - max_h) chi_0])
#
#   C_2^{theo} = (1 / c_1) * ||tilde A_HV||_2 * S_H * ||A_VH||_2
#                    * ||grad_b chi||_2 * (1 / [(1 - max_h) chi_0])
#
# Note that S_H appears in both because the cost-loop gradient grad_c Sigma_H
# involves the Sraffa-H amplifier; this is the multiplicative slack that
# Critic 1 / Critic 2 identified as the source of looseness.
#
# These are operator-norm bounds (Cauchy-Schwarz on each link). They are
# CONDITIONAL bounds: the LEMMA they prove is "C_1 >= C_1^{theo} and
# C_2 >= C_2^{theo} suffices for G_refined^{(2),new}(C_1, C_2) > 0
# => G_2 > 0", with the caveats below.
#
# Caveats (not theorem):
#   - c_1 = 0.126 is the empirical copositivity-gap constant from Frente 08;
#     not derived dimension-free. Critic 1 documented this gap.
#   - ||grad_b chi||_2 is computed numerically; the closed form is an
#     IFT inversion through (I - K_b)^{-1} and inherits the same Sraffa-H
#     amplifier structure.
#   - The bound chains 4 norm products; only one (db/dc . grad_b chi) was
#     verified directionally tight (Frente 14 §4); the other three retain
#     potentially loose Cauchy-Schwarz slack.
# ============================================================================


def grad_b_chi(econ: Economy, eta: float, eps: float, pi_H: float,
               h: float = 1e-5) -> np.ndarray | None:
    """Numerical gradient of chi(b_min) at equilibrium."""
    n = econ.b_min.shape[0]
    g = np.zeros(n)
    for k in range(n):
        b_p = econ.b_min.copy(); b_p[k] += h
        b_m = econ.b_min.copy(); b_m[k] -= h
        if (b_p <= 0).any() or (b_m <= 0).any():
            return None
        ep = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=b_p, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        em = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=b_m, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        sp = solve_full(ep, eta=eta, eps=eps, pi_H=pi_H)
        sm = solve_full(em, eta=eta, eps=eps, pi_H=pi_H)
        if sp is None or sm is None:
            return None
        g[k] = (sp["chi"] - sm["chi"]) / (2.0 * h)
    return g


def derive_C1_C2(econ: Economy, sol: dict, eta: float, eps: float,
                  pi_H: float) -> dict:
    """Derive theoretical (C_1, C_2) bounds from the operator-norm chain.

    Returns dict with:
      - C_1_theo, C_2_theo (the bounds)
      - structural factors: S_H, S_V, ||A_VH||, ||tilde_A_HV||, ||eta||,
        ||grad_b chi||, alpha_H, L_H, max_h, chi_0, align, rho(K_b)
      - sanity flags
    """
    # Spectral primitives
    rho_HH = perron_root(econ.A_HH)
    rho_VV = perron_root(econ.A_VV)
    r_V = float(sol["r_V"])
    r_H = float(sol["r_H"])
    chi_0 = float(sol["chi"])

    # Sraffa amplifiers — exact operator norms, NOT spectral approximation
    if (1.0 + r_V) * rho_VV >= 1.0 - 1e-9:
        S_V = float("inf")
    else:
        S_V = sraffa_norm(econ.A_VV, 1.0 + r_V)

    if (1.0 + r_H) * rho_HH >= 1.0 - 1e-9:
        S_H = float("inf")
    else:
        S_H = sraffa_norm(econ.A_HH, 1.0 + r_H)

    # Spectral approximation of S_V (for tightness comparison)
    S_V_spectral = (
        1.0 / max(1.0 - (1.0 + r_V) * rho_VV, 1e-12)
        if (1.0 + r_V) * rho_VV < 1.0 else float("inf")
    )

    # Norms
    norm_AHV = float(np.linalg.norm(econ.tilde_A_HV, ord=2))
    norm_AVH = float(np.linalg.norm(econ.A_VH, ord=2))
    norm_eta = float(np.linalg.norm(econ.eta_compose, ord=2))
    L_H = float(econ.l_H @ econ.q_H)
    alpha_H = float(econ.alpha_H)

    # Equilibrium basket and alignment
    bH_eq = sol["b_H"]
    max_h = float(bH_eq.max() / max(bH_eq.sum(), 1e-12))
    al = abs(align_bH_AVH(bH_eq, econ.A_VH)["cos_dep"])

    # K_b spectral radius
    _, rho_Kb = estimate_K_b(econ, sol, pi_H, h=1e-4)
    if not math.isfinite(rho_Kb) or rho_Kb >= 1.0:
        return {"error": "rho(K_b) not finite or >= 1", "rho_Kb": rho_Kb}

    # grad_b chi
    g_b_chi = grad_b_chi(econ, eta, eps, pi_H, h=1e-5)
    if g_b_chi is None:
        return {"error": "grad_b chi failed"}
    norm_grad_b_chi = float(np.linalg.norm(g_b_chi))

    # Derived constants — operator-norm chain
    structural_denom = max((1.0 - max_h) * chi_0, 1e-12)

    # C_1: extract (1 - rho(K_b)) since it's now in the surrogate explicitly,
    # so structural_denom doesn't carry it.
    C_1_theo = (
        (1.0 / C1_INF)
        * (alpha_H / max(L_H, 1e-12))
        * norm_eta
        * S_H
        * norm_AVH
        * norm_grad_b_chi
        / structural_denom
    )

    # C_2: extract eps and S_V since they're explicit in the surrogate.
    C_2_theo = (
        (1.0 / C1_INF)
        * norm_AHV
        * S_H
        * norm_AVH
        * norm_grad_b_chi
        / structural_denom
    )

    return {
        "rho_HH": rho_HH, "rho_VV": rho_VV,
        "r_V": r_V, "r_H": r_H,
        "(1+rV)*rho_VV": (1.0 + r_V) * rho_VV,
        "(1+rH)*rho_HH": (1.0 + r_H) * rho_HH,
        "S_V": S_V, "S_V_spectral": S_V_spectral,
        "S_V_nonnormality_ratio": (S_V / S_V_spectral) if math.isfinite(S_V) and math.isfinite(S_V_spectral) and S_V_spectral > 0 else float("nan"),
        "S_H": S_H,
        "norm_AHV": norm_AHV, "norm_AVH": norm_AVH, "norm_eta": norm_eta,
        "norm_grad_b_chi": norm_grad_b_chi,
        "alpha_H": alpha_H, "L_H": L_H,
        "chi_0": chi_0, "max_h": max_h, "align": al,
        "rho_Kb": float(rho_Kb), "1_over_1_minus_rho_Kb": 1.0 / max(1.0 - rho_Kb, 1e-12),
        "C_1_theo": float(C_1_theo),
        "C_2_theo": float(C_2_theo),
        "structural_denom": float(structural_denom),
    }


# ============================================================================
# IMPLICATION CHECK — G_refined^{(2),new}(C_1, C_2) > 0 implies G_2 > 0?
# ============================================================================

def G_refined_new(structural: dict, C_1: float, C_2: float, eps: float,
                  pi_H: float) -> float:
    """Evaluate G_refined^{(2),new} given primitives + (C_1, C_2)."""
    return (
        (1.0 - structural["max_h"]) * structural["chi_0"]
        - C_1 * (
            structural["align"] * pi_H * structural["max_h"]
            / max(1.0 - structural["rho_Kb"], 1e-12)
        )
        - C_2 * eps * structural["S_V"] * structural["align"] * structural["max_h"]
    )


# ============================================================================
# COUNTEREX EVALUATION
# ============================================================================

def evaluate_counterex_C2() -> dict:
    """Apply derivation to the canonical Canal-B counterexample."""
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
    sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        return {"error": "solver failed"}

    s = derive_C1_C2(econ, sol, eta, eps, pi_H)
    if "error" in s:
        return {**s, "scenario": "counterex_C2.0"}

    # Empirical C across (k,j) entries — using existing helper
    emp = empirical_C(econ, eta, eps, pi_H, k=0, j=0, h=1e-5)

    # G_refined values at theo and at heuristic (C_1=0.5, C_2=1.0)
    G_theo = G_refined_new(s, s["C_1_theo"], s["C_2_theo"], eps, pi_H)
    G_heur = G_refined_new(s, 0.5, 1.0, eps, pi_H)

    # G_2 minimum entry
    G_2_entries = []
    for k in range(econ.A_VV.shape[0]):
        for j in range(econ.A_HH.shape[0]):
            e = empirical_C(econ, eta, eps, pi_H, k=k, j=j, h=1e-5)
            if e is None:
                continue
            G_2_entries.append({"k": k, "j": j, "G2_full": e["G2_full"]})
    G_2_min = min(x["G2_full"] for x in G_2_entries) if G_2_entries else float("nan")

    out = {
        "scenario": "counterex_C2.0",
        **s,
        "G_refined_at_theo": float(G_theo),
        "G_refined_at_heur_C1=0.5_C2=1.0": float(G_heur),
        "G_2_min_over_entries": float(G_2_min),
        "G_2_entries": G_2_entries,
        "implication_at_theo_holds": (G_theo <= 0) or (G_2_min > 0),
        "implication_at_heur_holds": (G_heur <= 0) or (G_2_min > 0),
        "emp_at_00": emp,
    }
    return out


# ============================================================================
# K_composite SWEEP
# ============================================================================

def sweep_K_composite(target: int = 200, n_V: int = 2, n_H: int = 2,
                       scenario: str = "C", base_seed: int = 20260430,
                       log_every: int = 20) -> tuple[list[dict], dict]:
    """Sample target K_composite economies and evaluate the implication
    G_refined^{(2),new}(C_1, C_2) > 0 => G_2 > 0 for both
      (a) (C_1, C_2) = (C_1^{theo}, C_2^{theo})  [conservative bound]
      (b) (C_1, C_2) = (0.5, 1.0)                [heuristic from paper]
    """
    print(f"[setup] sampling {target} K_composite economies, n_V={n_V}, n_H={n_H}")
    t0 = time.time()
    economies = sample_robust_economies(
        n_target=target, n_V=n_V, n_H=n_H, scenario=scenario, base_seed=base_seed,
    )
    print(f"[setup] sampled {len(economies)} economies in {time.time() - t0:.1f}s")

    rows = []
    accepted = 0
    skipped_solver = 0
    skipped_grad = 0

    for idx, item in enumerate(economies):
        econ: Economy = item["econ"]
        eta_ = float(item.get("eta_s", 0.0))
        eps_ = float(item.get("eps_s", 0.05))
        pi_H_ = float(item.get("pi_H", 0.5))

        sol = solve_full(econ, eta=eta_, eps=eps_, pi_H=pi_H_)
        if sol is None:
            skipped_solver += 1
            continue

        s = derive_C1_C2(econ, sol, eta_, eps_, pi_H_)
        if "error" in s:
            skipped_grad += 1
            continue

        # G_2 minimum across entries (k,j)
        n_V_loc = econ.A_VV.shape[0]
        n_H_loc = econ.A_HH.shape[0]
        G_2_full = []
        for k in range(n_V_loc):
            for j in range(n_H_loc):
                e = empirical_C(econ, eta_, eps_, pi_H_, k=k, j=j, h=1e-5)
                if e is None:
                    continue
                G_2_full.append(e["G2_full"])
        if not G_2_full:
            skipped_solver += 1
            continue
        G_2_min = float(np.min(G_2_full))

        # Empirical C from delta-basket and delta-eps decomposition (entry 0,0)
        emp = empirical_C(econ, eta_, eps_, pi_H_, k=0, j=0, h=1e-5)
        denom_emp = max(s["align"] * pi_H_ * s["max_h"], 1e-6)
        if emp is not None and abs(emp["G2_static"]) > 1e-9:
            C_1_emp = abs(emp["delta_basket"] / emp["G2_static"]) / denom_emp
            denom_emp_eps = max(s["align"] * s["max_h"] * eps_ * s["S_V"], 1e-6) if math.isfinite(s["S_V"]) else 1e-6
            C_2_emp = abs(emp["delta_eps"] / emp["G2_static"]) / denom_emp_eps
        else:
            C_1_emp = float("nan")
            C_2_emp = float("nan")

        # Implication checks
        G_theo = G_refined_new(s, s["C_1_theo"], s["C_2_theo"], eps_, pi_H_)
        G_heur = G_refined_new(s, 0.5, 1.0, eps_, pi_H_)

        # Implication: G_refined^{new} > 0 => G_2 > 0
        # FP at (C_1, C_2): G_refined > 0 AND G_2 <= 0 (false positive of refined)
        # FN at (C_1, C_2): G_refined <= 0 AND G_2 > 0 (refined too conservative)
        FP_theo = (G_theo > 0) and (G_2_min <= 0)
        FN_theo = (G_theo <= 0) and (G_2_min > 0)
        FP_heur = (G_heur > 0) and (G_2_min <= 0)
        FN_heur = (G_heur <= 0) and (G_2_min > 0)

        row = {
            "idx": idx, "n_V": n_V_loc, "n_H": n_H_loc,
            **s,
            "eta": eta_, "eps": eps_, "pi_H": pi_H_,
            "G_2_min": G_2_min,
            "G_refined_at_theo": float(G_theo),
            "G_refined_at_heur": float(G_heur),
            "C_1_emp": float(C_1_emp),
            "C_2_emp": float(C_2_emp),
            "FP_theo": int(FP_theo), "FN_theo": int(FN_theo),
            "FP_heur": int(FP_heur), "FN_heur": int(FN_heur),
        }
        rows.append(row)
        accepted += 1
        if accepted % log_every == 0:
            print(
                f"  [progress] accepted {accepted}: "
                f"C_1_theo={s['C_1_theo']:.2e}, C_2_theo={s['C_2_theo']:.2e}, "
                f"S_V={s['S_V']:.2f}, G_2_min={G_2_min:+.3e}"
            )

    print(f"[done] accepted {accepted}, skipped solver={skipped_solver}, "
          f"skipped grad={skipped_grad}")

    if not rows:
        return rows, {"accepted": 0}

    arr = lambda key: np.array([r[key] for r in rows], dtype=float)
    summary = {
        "accepted": accepted,
        "skipped_solver": skipped_solver,
        "skipped_grad": skipped_grad,
        # C theoretical statistics
        "C_1_theo_median": float(np.nanmedian(arr("C_1_theo"))),
        "C_1_theo_q05": float(np.nanpercentile(arr("C_1_theo"), 5)),
        "C_1_theo_q95": float(np.nanpercentile(arr("C_1_theo"), 95)),
        "C_2_theo_median": float(np.nanmedian(arr("C_2_theo"))),
        "C_2_theo_q05": float(np.nanpercentile(arr("C_2_theo"), 5)),
        "C_2_theo_q95": float(np.nanpercentile(arr("C_2_theo"), 95)),
        # C empirical statistics
        "C_1_emp_median": float(np.nanmedian(arr("C_1_emp"))),
        "C_2_emp_median": float(np.nanmedian(arr("C_2_emp"))),
        # Tightness ratios
        "C_1_ratio_theo_emp_median": float(np.nanmedian(arr("C_1_theo") / np.maximum(arr("C_1_emp"), 1e-9))),
        "C_2_ratio_theo_emp_median": float(np.nanmedian(arr("C_2_theo") / np.maximum(arr("C_2_emp"), 1e-9))),
        "C_1_ratio_theo_emp_q95": float(np.nanpercentile(arr("C_1_theo") / np.maximum(arr("C_1_emp"), 1e-9), 95)),
        "C_2_ratio_theo_emp_q95": float(np.nanpercentile(arr("C_2_theo") / np.maximum(arr("C_2_emp"), 1e-9), 95)),
        # Spectral non-normality of S_V
        "S_V_nonnormality_ratio_median": float(np.nanmedian(arr("S_V_nonnormality_ratio"))),
        "S_V_nonnormality_ratio_q95": float(np.nanpercentile(arr("S_V_nonnormality_ratio"), 95)),
        # FP/FN counts
        "FP_theo_total": int(arr("FP_theo").sum()),
        "FN_theo_total": int(arr("FN_theo").sum()),
        "FP_heur_total": int(arr("FP_heur").sum()),
        "FN_heur_total": int(arr("FN_heur").sum()),
        "FP_theo_pct": 100.0 * float(np.mean(arr("FP_theo"))),
        "FN_theo_pct": 100.0 * float(np.mean(arr("FN_theo"))),
        "FP_heur_pct": 100.0 * float(np.mean(arr("FP_heur"))),
        "FN_heur_pct": 100.0 * float(np.mean(arr("FN_heur"))),
        # G_2 sign distribution
        "G_2_min_positive_pct": 100.0 * float(np.mean(arr("G_2_min") > 0)),
    }
    return rows, summary


# ============================================================================
# DRIVER
# ============================================================================

def main(target: int = 200) -> None:
    out_csv = HERE / "17-obs1-calibration-C1-C2.csv"
    out_json = HERE / "17-obs1-calibration-C1-C2-summary.json"

    print("\n" + "=" * 70)
    print("STEP 1 — Counterex C2.0 evaluation")
    print("=" * 70)
    cx = evaluate_counterex_C2()
    print(json.dumps({k: v for k, v in cx.items() if k not in ("emp_at_00", "G_2_entries")},
                     indent=2, default=str))
    print("G_2_entries:")
    if "G_2_entries" in cx:
        for row in cx["G_2_entries"]:
            print(f"  {row}")

    print("\n" + "=" * 70)
    print(f"STEP 2 — K_composite sweep ({target} economies)")
    print("=" * 70)
    rows, summary = sweep_K_composite(target=target)

    if rows:
        keys = list(rows[0].keys())
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"[done] wrote {out_csv}")

    print("\n[summary]")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    full = {
        "counterex": {k: v for k, v in cx.items() if k not in ("emp_at_00", "G_2_entries")},
        "counterex_G_2_entries": cx.get("G_2_entries", []),
        "sweep_summary": summary,
        "metadata": {
            "target_economies": target,
            "c1_inf_used": C1_INF,
            "n_V": 2, "n_H": 2,
            "form_evaluated": (
                "G_refined^{(2),new}(theta; C_1, C_2) := (1-max_h) chi_0 "
                "- C_1 * align * pi_H * max_h / (1-rho(K_b)) "
                "- C_2 * eps * S_V * align * max_h"
            ),
            "verdict": (
                "LEMMA conditional: C_1^theo and C_2^theo are operator-norm "
                "upper bounds for the (C_1, C_2) that close the implication. "
                "Empirical comparison decides whether bound is informative or "
                "vacuous. Heuristic (C_1=0.5, C_2=1.0) is for comparison."
            ),
        },
    }
    with open(out_json, "w") as fh:
        json.dump(full, fh, indent=2, default=str)
    print(f"[done] wrote {out_json}")


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--target", type=int, default=200)
    p.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = p.parse_args()
    target = 30 if args.mode == "smoke" else args.target
    main(target=target)
