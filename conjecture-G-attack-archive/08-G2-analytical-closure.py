"""
08 — Tentativa de fechamento analítico G_refined^(2) > 0 => G_2 > 0.

Estratégia (segue setup em 07-G2-analytical-attack-setup.md):

1. Verificação numérica da decomposição
       G_2 = p_{V,k} G_1 + Delta_G_eps + Delta_G_basket
   em ~120 economias K_composite-viáveis + ~30 perturbações adversariais
   (fora de K) para cobrir região de quebra.

2. Fit empírico das constantes c_1, c_2, c_3 dos bounds:
       G_1 >= c_1 (1 - max_h b_{H,h}) chi_0          (Passo 1, dimensão-livre?)
       |Delta_G_basket| <= c_2 pi_H max_h align       (Passo 2)
       |Delta_G_eps|     <= c_3 eps align ||(I-A_VV)^-1||_op  (Passo 3)

3. Composição: existe c_1' > 0 tal que
       G_2 >= c_1' G_refined^(2)
   onde G_refined^(2) = (1 - max_h) chi_0 - C align pi_H max_h ?

4. Sweep de C: para cada valor candidato C in {0.5, 1, 2, 5, 10}, medir
   - Sensitivity: economias com G_refined^(2) > 0 -> G_2 > 0?
   - Specificity: economias com G_refined^(2) < 0 -> G_2 < 0?
   - Constante c_1' (slope)?

5. Verdict: PROVA FECHADA / PARCIAL com hipóteses extra / NÃO FECHA + diagnóstico.

Time budget: ~30 min de execução.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
SUF = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))
sys.path.insert(0, str(HERE))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    compute_dchi_dpi,
    derive_seed,
    perron_left,
    solve_full,
    viability_check,
)
from sufficient_condition_search import sample_robust_economies  # noqa: E402

# Reuse Frente beta2 helpers
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
compute_G1_analytical = _beta2.compute_G1_analytical
align_bH_AVH = _beta2.align_bH_AVH
build_B_j_static = _beta2.build_B_j_static


CONTRA_JSON = ADV / "near_miss_C_2x2.json"


# ============================================================================
# Decomposição: G_1 (static), Delta_G_eps, Delta_G_basket
# ============================================================================

def perturb_AVH_solve(
    econ: Economy,
    k: int,
    j: int,
    delta: float,
    eta: float,
    eps: float,
    pi_H: float,
    freeze_basket: bool = False,
    freeze_pV: bool = False,
) -> dict | None:
    """Perturba A_VH[k,j] += delta e resolve solve_full com possíveis congelamentos.

    freeze_basket=True: usa pi_H=0 (cesta operacional fica em b_min).
    freeze_pV=True: usa eps=0 (V<->H feedback desligado).
    """
    A_VH_p = econ.A_VH.copy()
    A_VH_p[k, j] += delta
    nV = econ.A_VV.shape[0]
    try:
        q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V_p <= 0).any():
        return None
    econ_p = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p, lambda_V=econ.lambda_V,
    )
    eta_use = 0.0 if freeze_pV else eta
    eps_use = 0.0 if freeze_pV else eps
    pi_use = 0.0 if freeze_basket else pi_H
    return solve_full(econ_p, eta=eta_use, eps=eps_use, pi_H=pi_use)


def decompose_G2(
    econ: Economy, eta: float, eps: float, pi_H: float, k: int, j: int,
    h: float = 1e-5,
) -> dict:
    """Decompõe G_2 = p_V[k] G_1 + Delta_G_eps + Delta_G_basket via FDs.

    Definições (todas via central FD em A_VH[k,j]):
      G_2_full   := dchi/dA_VH em (eta,eps,pi_H) plenos
      G_2_basket := dchi/dA_VH em (eta=0,eps=0,pi_H>0): só basket endogenization
      G_2_eps    := dchi/dA_VH em (eta,eps,pi_H=0): só V<->H feedback (sem basket move)
      G_2_static := dchi/dA_VH em (eta=0,eps=0,pi_H=0): cesta = b_min, p_V_eq fixo
                    (este é o slice estático "puro" que deveria casar com p_V[k] G_1)

    Aproximação de aditividade:
      G_2_full ≈ G_2_static + (G_2_basket - G_2_static) + (G_2_eps - G_2_static)
              = G_2_basket + G_2_eps - G_2_static
    Definimos:
      Delta_G_basket := G_2_basket - G_2_static
      Delta_G_eps    := G_2_eps    - G_2_static
    e check residual: residual := G_2_full - (G_2_static + Delta_G_basket + Delta_G_eps).
    """
    out = {"G_2_full": float("nan"), "G_2_basket": float("nan"),
           "G_2_eps": float("nan"), "G_2_static": float("nan"),
           "Delta_G_basket": float("nan"), "Delta_G_eps": float("nan"),
           "residual": float("nan"),
           "G_1_pV_k_analytical": float("nan")}

    # Compute four equilibria pairs, all FD
    def fd(freeze_basket, freeze_pV):
        sp = perturb_AVH_solve(econ, k, j, +h, eta, eps, pi_H, freeze_basket, freeze_pV)
        sm = perturb_AVH_solve(econ, k, j, -h, eta, eps, pi_H, freeze_basket, freeze_pV)
        if sp is None or sm is None:
            return None
        return (sp["chi"] - sm["chi"]) / (2 * h)

    G_full = fd(False, False)
    G_basket_only = fd(False, True)   # eps=0, pi_H>0 (basket moves, V no feedback)
    G_eps_only = fd(True, False)      # eps>0, pi_H=0 (V<->H, basket frozen at b_min)
    G_static = fd(True, True)         # eps=0, pi_H=0 (slice estático puro)

    out["G_2_full"] = G_full if G_full is not None else float("nan")
    out["G_2_basket"] = G_basket_only if G_basket_only is not None else float("nan")
    out["G_2_eps"] = G_eps_only if G_eps_only is not None else float("nan")
    out["G_2_static"] = G_static if G_static is not None else float("nan")

    if G_full is not None and G_static is not None and G_basket_only is not None and G_eps_only is not None:
        Delta_basket = G_basket_only - G_static
        Delta_eps = G_eps_only - G_static
        residual = G_full - (G_static + Delta_basket + Delta_eps)
        out["Delta_G_basket"] = Delta_basket
        out["Delta_G_eps"] = Delta_eps
        out["residual"] = residual

    # G_1 analytical with b_H = b_min (matching G_2_static), p_V = p_V at b_min eq
    sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is not None:
        p_V_eq_static = sol_static["p_V"]
        b_H_static = sol_static["b_H"]  # should be ~= b_min when pi_H=0
        c0 = p_V_eq_static @ econ.A_VH + econ.l_H
        g1 = compute_G1_analytical(c0, econ.A_HH, b_H_static, econ.l_H, econ.q_H, k, j)
        if g1.get("feasible", False):
            out["G_1_pV_k_analytical"] = g1["dchi_dcj_analytical"] * p_V_eq_static[k]
            out["G_1_dchi_dcj"] = g1["dchi_dcj_analytical"]
            out["chi_0_static"] = g1["chi0"]
            out["tilde_b_j"] = g1["tilde_b_j"]
            out["beta_static"] = g1["beta"]
    return out


# ============================================================================
# Geometric quantities
# ============================================================================

def geom_quantities(econ: Economy, b_H_eq: np.ndarray) -> dict:
    nV = econ.A_VV.shape[0]
    al = align_bH_AVH(b_H_eq, econ.A_VH)
    max_share = float(b_H_eq.max() / b_H_eq.sum())
    # operator norm (I - A_VV)^-1
    try:
        IAVVinv = np.linalg.inv(np.eye(nV) - econ.A_VV)
        op_norm = float(np.linalg.norm(IAVVinv, ord=2))
    except Exception:
        op_norm = float("nan")
    # ||tilde A_HV||_op
    try:
        tildeAHV_norm = float(np.linalg.norm(econ.tilde_A_HV, ord=2))
    except Exception:
        tildeAHV_norm = float("nan")
    return {
        "max_share": max_share,
        "align_dep": al["cos_dep"],
        "align_eig": al["cos_eig"],
        "IAVVinv_op_norm": op_norm,
        "tildeAHV_op_norm": tildeAHV_norm,
    }


# ============================================================================
# Run experiment over a sample of economies
# ============================================================================

def run_economy(rec: dict, h: float = 1e-5) -> list[dict]:
    econ: Economy = rec["econ"]
    eta = rec["eta_s"]; eps = rec["eps_s"]; pi_H = rec["pi_H"]
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return []
    b_H_eq = sol0["b_H"]
    geo = geom_quantities(econ, b_H_eq)
    rows = []
    for k in range(nV):
        for j in range(nH):
            d = decompose_G2(econ, eta, eps, pi_H, k, j, h=h)
            row = {
                "is_K_composite": int(rec.get("is_K", False)),
                "is_adv": int(rec.get("is_adv", False)),
                "n_V": nV, "n_H": nH,
                "scenario": rec["scenario"],
                "eta": eta, "eps": eps, "pi_H": pi_H,
                "rho_VV": rec["rho_VV"], "rho_HH": rec["rho_HH"],
                "chi_0": rec["chi_0"],
                "k": k, "j": j,
                **d, **geo,
                "max_share_b_min": float(econ.b_min.max() / econ.b_min.sum()),
            }
            rows.append(row)
    return rows


# ============================================================================
# Adversarial perturbations (fora de K_composite)
# ============================================================================

def adv_perturb_contraex(n_target: int, sigma: float = 0.08, seed: int = 20260430):
    """Perturbações multiplicativas do contraex; muitas devem estar fora de K."""
    with CONTRA_JSON.open() as f:
        d = json.load(f)
    econ_c = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    eta_c = float(d["eta"]); eps_c = float(d["eps"]); pi_H_c = float(d["pi_H_decoded"])
    rng = np.random.default_rng(seed)
    out = []
    tries = 0
    max_tries = n_target * 50
    while len(out) < n_target and tries < max_tries:
        tries += 1
        A_VV = econ_c.A_VV * np.exp(rng.normal(0, sigma, econ_c.A_VV.shape))
        A_HH = econ_c.A_HH * np.exp(rng.normal(0, sigma, econ_c.A_HH.shape))
        A_VH = econ_c.A_VH * np.exp(rng.normal(0, sigma, econ_c.A_VH.shape))
        t_AHV = econ_c.tilde_A_HV * np.exp(rng.normal(0, sigma, econ_c.tilde_A_HV.shape))
        l_H = econ_c.l_H * np.exp(rng.normal(0, sigma, econ_c.l_H.shape))
        b_min = econ_c.b_min * np.exp(rng.normal(0, sigma, econ_c.b_min.shape))
        b_min = b_min / (b_min.sum() * 2.0)
        q_H = econ_c.q_H * np.exp(rng.normal(0, sigma, econ_c.q_H.shape))
        try:
            q_V = np.linalg.solve(np.eye(econ_c.A_VV.shape[0]) - A_VV, A_VH @ q_H)
        except Exception:
            continue
        if (q_V <= 0).any():
            continue
        econ_p = Economy(
            A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=t_AHV,
            tilde_l_V=econ_c.tilde_l_V, l_H=l_H, b_min=b_min,
            eta_compose=econ_c.eta_compose, alpha_H=econ_c.alpha_H,
            q_H=q_H, q_V=q_V, lambda_V=econ_c.lambda_V,
        )
        # Note: NOT applying viability_check (its 'extended viability' filter
        # rejects the contraex itself); only require solve_full converges and
        # chi_0 is in (0.05, 0.99). This deliberately allows non-K_composite
        # economies to populate the "outside K" region of the implication test.
        sol0 = solve_full(econ_p, eta=eta_c, eps=eps_c, pi_H=pi_H_c)
        if sol0 is None:
            continue
        chi0 = sol0["chi"]
        if not (0.05 <= chi0 <= 0.99):
            continue
        # also require q_H and q_V positive at converged eq, finite Sigma
        if not np.isfinite(sol0["Sigma_V"]) or not np.isfinite(sol0["Sigma_H"]):
            continue
        if sol0["Sigma_V"] <= 0 or sol0["Sigma_H"] <= 0:
            continue
        rec = {
            "econ": econ_p, "eta_s": eta_c, "eps_s": eps_c, "pi_H": pi_H_c,
            "chi_0": chi0, "scenario": "C", "n_V": 2, "n_H": 2, "is_adv": True,
            "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ_p.A_VV))).real),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ_p.A_HH))).real),
        }
        out.append(rec)
    print(f"  adv_perturb: target={n_target} tried={tries} accepted={len(out)}")
    return out


def is_K_composite(rec: dict) -> bool:
    """Aproximação operacional de K_composite via b_min concentration + chi_0 floor.

    Sem extended viability (que é heurístico), guardamos:
      max_share(b_min) <= 0.85  AND  chi_0 >= 0.40
    """
    econ = rec["econ"]
    max_share = float(econ.b_min.max() / econ.b_min.sum())
    return max_share <= 0.85 and rec["chi_0"] >= 0.40


# ============================================================================
# Bound fitting
# ============================================================================

def fit_bounds(rows: list[dict]) -> dict:
    """Fit empírico das constantes c_1, c_2, c_3.

    c_1 := min(G_1 / ((1 - max_share) chi_0)) sobre rows com G_1 > 0
    c_2 := max(|Delta_G_basket| / (pi_H * max_share * align_dep))
    c_3 := max(|Delta_G_eps| / (eps * align_dep * IAVVinv_op_norm * tildeAHV_op_norm))
    """
    res = {}

    # c_1: lower bound of G_1 in terms of (1 - max_h) chi_0
    g1_vals = []
    rhs_vals = []
    for r in rows:
        g1 = r["G_1_pV_k_analytical"]
        ms = r["max_share"]
        chi0s = r.get("chi_0_static", float("nan"))
        if not np.isfinite(g1) or not np.isfinite(chi0s):
            continue
        if chi0s <= 0:
            continue
        rhs = (1.0 - ms) * chi0s
        if rhs <= 1e-12:
            continue
        g1_vals.append(g1)
        rhs_vals.append(rhs)
    if g1_vals:
        ratios = np.array(g1_vals) / np.array(rhs_vals)
        ratios_pos = ratios[np.array(g1_vals) > 0]
        res["c_1_quantile_05"] = float(np.quantile(ratios_pos, 0.05)) if len(ratios_pos) else float("nan")
        res["c_1_min_pos"] = float(ratios_pos.min()) if len(ratios_pos) else float("nan")
        res["c_1_median_pos"] = float(np.median(ratios_pos)) if len(ratios_pos) else float("nan")
        res["c_1_n_pos"] = int(len(ratios_pos))
        res["c_1_n_neg"] = int(len(ratios) - len(ratios_pos))

    # c_2: upper bound of |Delta_G_basket|
    rows_basket = []
    for r in rows:
        d = r["Delta_G_basket"]; ms = r["max_share"]; al = r["align_dep"]; piH = r["pi_H"]
        if not np.isfinite(d) or piH <= 0:
            continue
        denom = piH * ms * abs(al)
        if denom <= 1e-12:
            continue
        rows_basket.append((abs(d), denom, d, ms, al, piH))
    if rows_basket:
        ratios = np.array([x[0]/x[1] for x in rows_basket])
        res["c_2_max"] = float(ratios.max())
        res["c_2_quantile_95"] = float(np.quantile(ratios, 0.95))
        res["c_2_median"] = float(np.median(ratios))

    # c_3: upper bound of |Delta_G_eps|
    rows_eps = []
    for r in rows:
        d = r["Delta_G_eps"]; al = r["align_dep"]; eps = r["eps"]
        opn = r["IAVVinv_op_norm"]; ahv = r["tildeAHV_op_norm"]
        if not np.isfinite(d) or eps <= 0 or not np.isfinite(opn) or not np.isfinite(ahv):
            continue
        denom = eps * abs(al) * opn * ahv
        if denom <= 1e-12:
            continue
        rows_eps.append((abs(d), denom))
    if rows_eps:
        ratios = np.array([x[0]/x[1] for x in rows_eps])
        res["c_3_max"] = float(ratios.max())
        res["c_3_quantile_95"] = float(np.quantile(ratios, 0.95))
        res["c_3_median"] = float(np.median(ratios))

    return res


def compute_G_refined(row: dict, C: float) -> float:
    ms = row["max_share"]
    chi0 = row.get("chi_0_static", row.get("chi_0", float("nan")))
    al = abs(row["align_dep"])
    piH = row["pi_H"]
    return (1.0 - ms) * chi0 - C * al * piH * ms


def implication_test(rows: list[dict], Cs=(0.5, 1.0, 2.0, 5.0, 10.0)) -> dict:
    """Para cada C candidato, testar:
        G_refined^(2)(C) > 0  =>  G_2 > 0
    Reportar TPR (sensitivity), TNR (specificity), e c_1' fittado.
    """
    out = {}
    for C in Cs:
        TP = TN = FP = FN = 0
        slopes = []
        rows_pos = []
        for r in rows:
            G2 = r["G_2_full"]
            if not np.isfinite(G2):
                continue
            Gref = compute_G_refined(r, C)
            if Gref > 0 and G2 > 0:
                TP += 1; rows_pos.append((Gref, G2))
            elif Gref > 0 and G2 <= 0:
                FP += 1
            elif Gref <= 0 and G2 <= 0:
                TN += 1
            else:
                FN += 1
        # slope: min(G2 / Gref) sobre rows_pos
        if rows_pos:
            slopes_arr = np.array([g2/gref for gref, g2 in rows_pos if gref > 1e-9])
            slope_min = float(slopes_arr.min()) if len(slopes_arr) else float("nan")
            slope_q05 = float(np.quantile(slopes_arr, 0.05)) if len(slopes_arr) else float("nan")
        else:
            slope_min = slope_q05 = float("nan")
        out[f"C={C}"] = {
            "TP": TP, "FP": FP, "TN": TN, "FN": FN,
            "TPR": TP / max(TP + FN, 1),
            "FPR": FP / max(FP + TN, 1),
            "specificity": TN / max(TN + FP, 1),
            "c_prime_min": slope_min,
            "c_prime_q05": slope_q05,
            "n_pos_test": TP + FP,
        }
    return out


# ============================================================================
# Main
# ============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-K", type=int, default=120)
    parser.add_argument("--n-adv", type=int, default=30)
    parser.add_argument("--h", type=float, default=1e-5)
    parser.add_argument("--mode", choices=("smoke", "full"), default="full")
    args = parser.parse_args()

    if args.mode == "smoke":
        args.n_K = 30; args.n_adv = 10

    out_dir = HERE
    log_lines = []
    def log(msg):
        print(msg, flush=True)
        log_lines.append(msg)

    t0 = time.time()
    log("=" * 78)
    log("Frente 08 — G_refined^(2) > 0 => G_2 > 0 — closure attempt")
    log("=" * 78)
    log(f"n_K={args.n_K} n_adv={args.n_adv} h={args.h}")

    # 1. Sample K_composite economies
    log(f"\n[1] Sampling {args.n_K} K_composite-friendly economies (require_dchi_pos=False)...")
    robust = sample_robust_economies(
        n_target=args.n_K, scenario="C", chi_0_band=(0.40, 0.80),
        max_attempts_factor=80, require_dchi_pos=False,
    )
    for r in robust:
        r["is_adv"] = False
        r["is_K"] = is_K_composite(r)
    log(f"  obtained {len(robust)} robust economies "
        f"({sum(r['is_K'] for r in robust)} satisfying K_composite by b_min,chi_0).")

    # 2. Adversarial perturbations of contraex (likely outside K)
    log(f"\n[2] Sampling {args.n_adv} adversarial perturbations of contraex...")
    adv = adv_perturb_contraex(args.n_adv, sigma=0.08)
    for r in adv:
        r["is_K"] = is_K_composite(r)

    all_recs = robust + adv
    log(f"  total economies: {len(all_recs)} "
        f"(K-composite: {sum(r['is_K'] for r in all_recs)}, "
        f"non-K: {sum(not r['is_K'] for r in all_recs)})")

    # 3. Decompose G_2 for each (econ, k, j) entry
    log(f"\n[3] Decomposing G_2 = G_2_static + Delta_basket + Delta_eps over {len(all_recs)} economies × 4 entries...")
    rows_all = []
    t1 = time.time()
    for i, rec in enumerate(all_recs):
        rs = run_economy(rec, h=args.h)
        rows_all.extend(rs)
        if (i + 1) % 25 == 0:
            log(f"    {i+1}/{len(all_recs)} processed ({time.time()-t1:.1f}s).")
    log(f"  completed: {len(rows_all)} (econ, k, j) rows in {time.time()-t1:.1f}s")

    # 4. Validate decomposition: residual should be small
    log("\n[4] Decomposition validation (residual = G_2_full - (G_static + Delta_basket + Delta_eps)).")
    valid_resid = [abs(r["residual"]) for r in rows_all if np.isfinite(r["residual"])]
    valid_full = [abs(r["G_2_full"]) for r in rows_all if np.isfinite(r["G_2_full"])]
    if valid_resid and valid_full:
        med_resid = float(np.median(valid_resid))
        med_g2 = float(np.median(valid_full))
        log(f"  median |residual|: {med_resid:.4e}; median |G_2_full|: {med_g2:.4e}; "
            f"relative: {med_resid/max(med_g2,1e-15):.4f}")
        log(f"  max |residual|: {float(np.max(valid_resid)):.4e}; "
            f"q95 |residual|: {float(np.quantile(valid_resid, 0.95)):.4e}")

    # 5. Sign agreement at decomposition level
    log("\n[5] Sign agreements:")
    rows_finite = [r for r in rows_all if np.isfinite(r["G_2_full"]) and np.isfinite(r["G_1_pV_k_analytical"])]
    n = len(rows_finite)
    log(f"  n finite rows: {n}")
    n_g2_pos = sum(1 for r in rows_finite if r["G_2_full"] > 0)
    n_g1_pos = sum(1 for r in rows_finite if r["G_1_pV_k_analytical"] > 0)
    n_both_pos = sum(1 for r in rows_finite if r["G_2_full"] > 0 and r["G_1_pV_k_analytical"] > 0)
    n_g1pos_g2neg = sum(1 for r in rows_finite if r["G_1_pV_k_analytical"] > 0 and r["G_2_full"] < 0)
    log(f"  G_2 > 0: {n_g2_pos}/{n} ({n_g2_pos/n*100:.1f}%)")
    log(f"  G_1 > 0: {n_g1_pos}/{n}")
    log(f"  G_1 > 0 AND G_2 > 0: {n_both_pos}/{n}")
    log(f"  G_1 > 0 AND G_2 < 0 (Frente delta -> falso operacional): {n_g1pos_g2neg}/{n}")

    rows_in_K = [r for r in rows_finite if r["is_K_composite"]]
    if rows_in_K:
        n_K = len(rows_in_K)
        n_K_pos = sum(1 for r in rows_in_K if r["G_2_full"] > 0)
        log(f"  In K_composite: G_2 > 0: {n_K_pos}/{n_K} ({n_K_pos/n_K*100:.1f}%)")

    # 6. Fit bounds
    log("\n[6] Fitting bounds c_1, c_2, c_3.")
    bounds_K = fit_bounds(rows_in_K)
    bounds_all = fit_bounds(rows_finite)
    log("  Bounds fitted on K_composite-only:")
    for k, v in bounds_K.items():
        log(f"    {k}: {v}")
    log("  Bounds fitted on full sample:")
    for k, v in bounds_all.items():
        log(f"    {k}: {v}")

    # 7. Implication test for varying C
    log("\n[7] Implication test: G_refined^(2)(C) > 0 -> G_2 > 0?")
    impl_K = implication_test(rows_in_K, Cs=(0.5, 1.0, 2.0, 5.0, 10.0))
    impl_all = implication_test(rows_finite, Cs=(0.5, 1.0, 2.0, 5.0, 10.0))
    log("  On K_composite rows:")
    for k, v in impl_K.items():
        log(f"    {k}: {v}")
    log("  On full sample (incl. non-K adversarial):")
    for k, v in impl_all.items():
        log(f"    {k}: {v}")

    # 8. Quantitative test of Passo 1: c_1 estimation, dimension scan
    log("\n[8] Closure check: composing bounds.")
    # G_2 >= G_1_pV_k - |Delta_basket| - |Delta_eps|
    # Check: how often is this composed bound satisfied vs G_2 actual?
    n_composed_OK = 0; n_composed_total = 0
    for r in rows_finite:
        g1 = r["G_1_pV_k_analytical"]
        db = r["Delta_G_basket"]; de = r["Delta_G_eps"]
        if not all(np.isfinite([g1, db, de])):
            continue
        n_composed_total += 1
        composed_lower = g1 - abs(db) - abs(de)
        if composed_lower > 0 and r["G_2_full"] > 0:
            n_composed_OK += 1
    log(f"  Composed lower-bound > 0 AND G_2 > 0: {n_composed_OK}/{n_composed_total}")

    # 9. Dimension-free check of Passo 1: G_1 ≥ c_1 (1-max_share) chi_0
    log("\n[9] Passo 1: Dimension-free c_1 such that G_1 ≥ c_1 (1-max_share) chi_0.")
    if "c_1_min_pos" in bounds_K:
        c1 = bounds_K["c_1_min_pos"]
        c1_q05 = bounds_K["c_1_quantile_05"]
        log(f"  c_1 (min over K) = {c1:.4f}; c_1 (5th %ile over K) = {c1_q05:.4f}")
        log(f"  This is empirical lower bound; analytical proof requires additional spectral hypothesis on A_HH.")
    if "c_1_min_pos" in bounds_all:
        c1a = bounds_all["c_1_min_pos"]
        log(f"  c_1 (min full sample, incl adv) = {c1a:.4f}  -- if negative, dimension-free bound fails outside K.")

    # 10. Save artifacts
    log("\n[10] Saving artifacts.")
    csv_path = out_dir / "08-G2-analytical-closure.csv"
    if rows_all:
        keys = sorted({k for r in rows_all for k in r.keys()})
        with csv_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in rows_all:
                w.writerow({k: r.get(k, "") for k in keys})
        log(f"  CSV saved: {csv_path} ({len(rows_all)} rows)")

    summary_path = out_dir / "08-G2-analytical-closure-summary.json"
    summary = {
        "n_economies": len(all_recs),
        "n_K_composite": sum(r["is_K"] for r in all_recs),
        "n_rows": len(rows_all),
        "n_finite": n,
        "n_g2_pos": n_g2_pos,
        "n_K_g2_pos": int(n_K_pos) if rows_in_K else 0,
        "n_K_total": int(n_K) if rows_in_K else 0,
        "decomposition_residual_relative_median": (
            float(np.median(valid_resid) / max(np.median(valid_full), 1e-15))
            if valid_resid and valid_full else float("nan")
        ),
        "bounds_K": bounds_K,
        "bounds_all": bounds_all,
        "implication_K": impl_K,
        "implication_all": impl_all,
        "elapsed_sec": time.time() - t0,
    }
    with summary_path.open("w") as f:
        json.dump(summary, f, indent=2)
    log(f"  Summary saved: {summary_path}")

    log_path = out_dir / "08-G2-analytical-closure.log"
    with log_path.open("w") as f:
        f.write("\n".join(log_lines))

    log("\n" + "=" * 78)
    log(f"Total elapsed: {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
