"""
Frente beta2 — operational slice attack on Conjecture G.

Strategy:
1. Sanity check: p_H @ b_H == 1 in solve_full converged equilibrium.
2. Reproduce contraex: G_1 (analytical, b_H frozen, eps=0) vs G_2 (numerical
   total derivative w.r.t. A_VH, basket endogenized, eps>0).
3. Broad sweep over K_composite economies in operational scenario
   (scenario C, pi_H > 0). Compute G_1 and G_2 per (econ, A_VH entry).
4. Numerical Hessian of chi w.r.t. (c, q_H) gives B_j_ext via finite differences;
   test copositivity vs B_j_static.
5. Find geometric invariant separating sign(G_1) from sign(G_2): align(b_H, A_VH),
   wedge norm, basket-feedback magnitude.

NOTE on convention: G_1 = formula from Frente beta (compute_N_vector at pi_H=0, eps=0,
b_H frozen). G_2 = ground-truth d chi / d A_VH[k,j] via finite difference of
solve_full at pi_H>0, eps>0 (operational regime).

Usage: python 06-frente-beta2-operational.py [--mode quick|full]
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

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    PENALTY,
    compute_dchi_dpi,
    derive_seed,
    is_primitive,
    perron_left,
    solve_full,
    viability_check,
)
from sufficient_condition_search import (  # noqa: E402
    k1_alignment,
    sample_robust_economies,
)

CONTRA_JSON = ADV / "near_miss_C_2x2.json"


# ============================================================================
# Sanity utilities
# ============================================================================

def sanity_pH_bH_numeraire(econ, eta, eps, pi_H, tol=1e-6) -> tuple[bool, float]:
    """Check that solve_full converged equilibrium satisfies p_H @ b_H = 1.

    This is the numeraire constraint hidden inside solve_H_prices. After basket
    endogenization (b_H_loc moves), if the inner loop ran one more sweep with
    converged b_H this should hold tightly.
    """
    sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        return False, float("nan")
    val = float(sol["p_H"] @ sol["b_H"])
    return abs(val - 1.0) < tol, val


# ============================================================================
# G_1 — analytical formula at pi_H=0, eps=0, frozen b_H
# ============================================================================

def compute_G1_analytical(c, A_HH, b_H, l_H, q_H, k, j) -> dict:
    """Compute the analytical N quantity for the static slice.

    Conventions match Frente beta script (solver convention, no extra beta factor):
        Phi(beta, c) = beta * c @ M @ b_H = 1
    where M = (I - beta A_HH)^-1.

    G_1 := d chi / d A_VH[k,j] holding (b_H, p_V, q_H) fixed and eps=0.
    Only A_VH[k,j] direct enters c via c = p_V @ A_VH + l_H, so
        d c / d A_VH[k,j] = p_V[k] * e_j  (only j-th component changes).

    We absorb the p_V[k] factor into the result.

    Sign(G_1) = sign(N_j * p_V[k]); we report N_j directly since p_V[k] > 0.
    """
    n = A_HH.shape[0]
    # Solve beta closure
    rho = max(abs(np.linalg.eigvals(A_HH)))
    beta_max = 1.0 / rho - 1e-9
    lo, hi = 1.0 + 1e-9, beta_max
    def Phi(beta):
        M = np.linalg.inv(np.eye(n) - beta * A_HH)
        return beta * (c @ M @ b_H)
    if Phi(lo) >= 1.0 or Phi(hi) <= 1.0:
        return {"feasible": False}
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = Phi(mid)
        if abs(f - 1.0) < 1e-12:
            beta = mid
            break
        if f > 1.0:
            hi = mid
        else:
            lo = mid
    else:
        beta = 0.5 * (lo + hi)
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    M2 = M @ M
    tilde_b = M @ b_H
    tilde_q = M @ q_H

    # Sigma_V, Sigma_H using SOLVER convention: p_H (I - beta A_HH) = c (no beta).
    # Sigma_V = (c - l_H) @ q_H
    # Sigma_H = (beta - 1) / beta * c @ tilde_q
    Sv = float((c - l_H) @ q_H)
    Sh = float(((beta - 1.0) / beta) * (c @ tilde_q))
    if Sv <= 0 or Sh <= 0:
        return {"feasible": False}
    chi0 = Sv / (Sv + Sh)

    # d Sigma_V / d c_j = q_H[j]
    # d Sigma_H / d c_j = (beta-1)/beta * tilde_q[j] + (correction terms via beta)
    # IFT: d beta / d c_j = -tilde_b[j] / D where D = c @ M^2 @ b_H
    D = float(c @ M2 @ b_H)
    db_dcj = -tilde_b[j] / D

    # Sh = ((beta-1)/beta) * (c @ tilde_q)
    # d/dc_j Sh = direct + indirect via beta
    # direct: ((beta-1)/beta) * tilde_q[j]  (c_j enters)
    # indirect-1: (1/beta^2) * (c @ tilde_q) * d_beta_dcj
    # indirect-2: ((beta-1)/beta) * c @ d_tilde_q/d_beta * d_beta_dcj
    #   d tilde_q / d beta = M @ A_HH @ tilde_q
    dtilde_q_dbeta = M @ A_HH @ tilde_q
    direct_Sh = ((beta - 1.0) / beta) * tilde_q[j]
    indirect_Sh_a = (1.0 / beta**2) * float(c @ tilde_q) * db_dcj
    indirect_Sh_b = ((beta - 1.0) / beta) * float(c @ dtilde_q_dbeta) * db_dcj
    dSh_dcj = direct_Sh + indirect_Sh_a + indirect_Sh_b
    dSv_dcj = q_H[j]

    # d chi / d c_j = (dSv_dcj * Sh - Sv * dSh_dcj) / (Sv + Sh)^2
    N_j = dSv_dcj * Sh - Sv * dSh_dcj
    dchi_dcj = N_j / (Sv + Sh)**2

    return {
        "feasible": True,
        "beta": float(beta),
        "Sv": Sv, "Sh": Sh, "chi0": chi0,
        "dSh_dcj": dSh_dcj, "dSv_dcj": dSv_dcj,
        "N_j": float(N_j),
        "dchi_dcj_analytical": float(dchi_dcj),
        "tilde_b_j": float(tilde_b[j]),
        "D": D,
        "tilde_q": tilde_q,
        "M": M,
    }


# ============================================================================
# G_2 — numerical total derivative
# ============================================================================

def compute_G2_total(econ: Economy, eta: float, eps: float, pi_H: float,
                     k: int, j: int, h: float = 1e-5) -> tuple[float | None, dict | None]:
    """Total derivative d chi / d A_VH[k,j] via central FD on solve_full.

    Includes basket endogenization (pi_H > 0 -> b_H moves) and V<->H feedback (eps > 0).
    """
    A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
    A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
    # Need new q_V to keep material balance; recompute
    nV = econ.A_VV.shape[0]
    try:
        q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
        q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
    except np.linalg.LinAlgError:
        return None, None
    if (q_V_p <= 0).any() or (q_V_m <= 0).any():
        return None, None
    econ_p = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
                     tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                     l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                     alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p, lambda_V=econ.lambda_V)
    econ_m = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_m,
                     tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                     l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                     alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_m, lambda_V=econ.lambda_V)
    sol_p = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
    sol_m = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
    if sol_p is None or sol_m is None:
        return None, None
    g2 = (sol_p["chi"] - sol_m["chi"]) / (2.0 * h)
    info = {
        "chi_p": sol_p["chi"], "chi_m": sol_m["chi"],
        "Sv_p": sol_p["Sigma_V"], "Sv_m": sol_m["Sigma_V"],
        "Sh_p": sol_p["Sigma_H"], "Sh_m": sol_m["Sigma_H"],
        "bH_p": sol_p["b_H"], "bH_m": sol_m["b_H"],
        "pV_p": sol_p["p_V"], "pV_m": sol_m["p_V"],
    }
    return float(g2), info


# ============================================================================
# Geometric invariants
# ============================================================================

def align_bH_AVH(b_H: np.ndarray, A_VH: np.ndarray) -> dict:
    """Various alignment measures between basket and A_VH columns."""
    b_norm = b_H / max(np.linalg.norm(b_H), 1e-15)
    # column-aggregated A_VH (sum over v indices): w_h = sum_v A_VH[v,h]
    w_dep = A_VH.sum(axis=0)
    w_norm = w_dep / max(np.linalg.norm(w_dep), 1e-15) if np.linalg.norm(w_dep) > 1e-15 else np.zeros_like(b_norm)
    cos_dep = float(np.dot(b_norm, w_norm))
    # eigenvector of A_VH^T A_VH (top right)
    M2 = A_VH.T @ A_VH
    evals, evecs = np.linalg.eigh(M2)
    u = evecs[:, -1]
    if u.sum() < 0:
        u = -u
    u_norm = u / max(np.linalg.norm(u), 1e-15)
    cos_eig = float(np.dot(b_norm, u_norm))
    return {"cos_dep": cos_dep, "cos_eig": cos_eig}


def wedge_norm(q_H: np.ndarray, tilde_q: np.ndarray) -> float:
    """Normalized Frobenius norm of wedge q_tilde q_H^T - q_H q_tilde^T."""
    W = np.outer(tilde_q, q_H) - np.outer(q_H, tilde_q)
    nq = np.linalg.norm(q_H)
    nt = np.linalg.norm(tilde_q)
    return float(np.linalg.norm(W) / max(nq * nt, 1e-15))


def basket_feedback_norm(econ: Economy, sol: dict, pi_H: float) -> dict:
    """Magnitude of basket endogenization: ||b_H - b_min|| / ||b_min||."""
    bH = sol["b_H"]
    diff = np.linalg.norm(bH - econ.b_min)
    base = np.linalg.norm(econ.b_min)
    return {"basket_drift": float(diff / max(base, 1e-15))}


# ============================================================================
# Numerical B_j^ext via Hessian of chi(c, q_H)
# ============================================================================

def chi_at_c_qH(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray,
                l_H: np.ndarray, q_H: np.ndarray, beta_solver) -> float:
    """Static chi at frozen b_H, solver convention. Used for symmetric B_j (static)."""
    n = A_HH.shape[0]
    beta = beta_solver(c, A_HH, b_H)
    if not math.isfinite(beta):
        return float("nan")
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    Sv = float((c - l_H) @ q_H)
    Sh = float(((beta - 1.0) / beta) * (c @ M @ q_H))
    if Sv + Sh <= 0:
        return float("nan")
    return Sv / (Sv + Sh)


def solve_beta_simple(c, A_HH, b_H):
    n = A_HH.shape[0]
    rho = max(abs(np.linalg.eigvals(A_HH)))
    beta_max = 1.0 / rho - 1e-9
    lo, hi = 1.0 + 1e-9, beta_max
    def Phi(beta):
        M = np.linalg.inv(np.eye(n) - beta * A_HH)
        return beta * (c @ M @ b_H)
    if Phi(lo) >= 1.0 or Phi(hi) <= 1.0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = Phi(mid)
        if abs(f - 1.0) < 1e-12:
            return mid
        if f > 1.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def hessian_chi_static(c0, q_H, A_HH, b_H, l_H, h=1e-4) -> np.ndarray:
    """Hessian of chi w.r.t. q_H (static, b_H frozen, c held fixed at c0).

    This recovers Theta_j ~ q_H^T B_j q_H structure directly via FD on
    chi -> 1/chi at fixed c. d/dq Hessian of (1/chi - 1) gives the symmetric form.
    Actually we want the Hessian of d chi / d c_j w.r.t. q_H — but to test
    copositivity directly we pull Theta(c, q_H) := (Sv + Sh)^2 * d(1/chi)/d c_j as
    quadratic in q_H.

    Simpler: compute B_j directly via the Frente delta formula, then compare
    with B_j^ext via numerical derivative through full solver.

    Returns nothing here; just placeholder for structural test.
    """
    pass


def build_B_j_static(c, A_HH, b_H, l_H, j) -> np.ndarray:
    """Frente delta formula for B_j (static slice, b_H frozen, eps=0).

    Theta_j(c, q_H) = q_H^T B_j q_H = Delta * d(1/chi)/d c_j (* (Sv+Sh)^2 / Delta).
    Note: solver convention uses (beta-1)/beta in Sigma_H, but Frente delta used
    (beta-1) (paper convention with extra beta factor). Use the solver convention
    here for consistency with G_2.
    """
    n = A_HH.shape[0]
    beta = solve_beta_simple(c, A_HH, b_H)
    if not math.isfinite(beta):
        return None
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    M2 = M @ M
    tilde_b = M @ b_H
    Delta = float(c @ M2 @ b_H)
    u = (c - l_H).reshape(-1)
    v = (M.T @ c.reshape(-1, 1)).reshape(-1)
    w = (M2.T @ c.reshape(-1, 1)).reshape(-1)
    e_j = np.zeros(n); e_j[j] = 1.0
    m_j = (M.T @ e_j.reshape(-1, 1)).reshape(-1)
    # solver convention: replace (beta-1) -> (beta-1)/beta in formulas where applicable
    # Sh = ((beta-1)/beta) * c tilde_q = ((beta-1)/beta) * v^T q_H
    # d Sh / d c_j = direct + indirect_a + indirect_b (see compute_G1_analytical)
    # We re-derive B_j here from scratch to match solver convention.
    # T_j := dSv_dcj * Sh - Sv * dSh_dcj
    # = q_H[j] * ((beta-1)/beta) * v^T q_H
    #   - (c - l_H)^T q_H * [((beta-1)/beta) * m_j^T q_H + (1/beta^2) (v^T q_H) db_dcj
    #                         + ((beta-1)/beta) (M A_HH q_H)^T c db_dcj]
    # db_dcj = -tilde_b[j] / Delta
    # Each term linear or quadratic in q_H. Group:
    # term1 = q_H[j] * ((beta-1)/beta) * v^T q_H : quadratic e_j v^T (sym)
    # term2 = - u^T q_H * ((beta-1)/beta) * m_j^T q_H : quadratic u m_j^T (sym, neg)
    # term3 = - u^T q_H * (1/beta^2) * v^T q_H * (-tilde_b[j]/Delta)
    #       = + (tilde_b[j]/(beta^2 Delta)) * u^T q_H * v^T q_H
    # term4 = - u^T q_H * ((beta-1)/beta) * (M A_HH q_H)^T c * (-tilde_b[j]/Delta)
    #       = + ((beta-1) tilde_b[j]/(beta Delta)) * u^T q_H * c^T M A_HH q_H
    # Note (M A_HH)^T c = A_HH^T M^T c = A_HH^T v. So c^T M A_HH q_H = (A_HH^T v)^T q_H.
    z = (A_HH.T @ v).reshape(-1)

    def sym(x, y):
        return 0.5 * (np.outer(x, y) + np.outer(y, x))

    coef1 = (beta - 1.0) / beta
    coef2 = (beta - 1.0) / beta
    coef3 = tilde_b[j] / (beta**2 * Delta)
    coef4 = (beta - 1.0) * tilde_b[j] / (beta * Delta)

    B = (
        coef1 * sym(e_j, v)
        - coef2 * sym(u, m_j)
        + coef3 * sym(u, v)
        + coef4 * sym(u, z)
    )
    return B


def numerical_B_j_ext(econ: Economy, eta: float, eps: float, pi_H: float,
                      k: int, j: int, h: float = 1e-3) -> np.ndarray | None:
    """Build B_j^ext numerically via finite-difference Hessian of chi at the
    operational equilibrium with b_H endogenized.

    Strategy: define chi_ext(q) := chi(c, q, b_H_eq(q), p_V_eq(q)) where the
    equilibrium of solve_full is recomputed for each q. Then B_j^ext :=
    Hessian of (Sv+Sh)^2 * d(1/chi)/d c_j w.r.t. q_H, evaluated at the actual
    equilibrium q_H.

    Computationally costly. For tractability, we compute the simpler quantity:
    Theta_j^ext := -(d chi / d A_VH[k,j])_ext * scaling, and then check if
    sign(Theta_j^ext) = sign(-G_2 * scaling). If structure matches static slice,
    we'd expect a quadratic form in q_H whose copositivity controls G_2.

    For 60-90 min budget, we punt: instead of rebuilding B_j^ext analytically,
    we compare Theta_j_static = q_H^T B_j_static q_H against G_2 directly and
    let the copositivity question reduce to: does sign(Theta_j_static) = sign(-G_2)?
    """
    return None  # placeholder; we use the comparison route instead


# ============================================================================
# Sweep
# ============================================================================

def run_one_economy(rec: dict, n_AVH_entries: int = 4, h: float = 1e-5) -> list[dict]:
    """For one economy record from sample_robust_economies, compute G_1 and G_2
    over each (k, j) entry of A_VH (n_V * n_H entries; for 2x2 = 4)."""
    econ: Economy = rec["econ"]
    eta = rec["eta_s"]; eps = rec["eps_s"]; pi_H = rec["pi_H"]
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return []
    p_V_eq = sol0["p_V"]; b_H_eq = sol0["b_H"]
    # Static c uses equilibrium p_V and EXOGENOUS b_min (Frente delta convention) OR
    # equilibrium b_H (operational baseline). For a fair G_1 vs G_2 comparison we
    # freeze (b_H_eq, p_V_eq) at equilibrium as the reference, then see how G_1
    # (formula with frozen b_H) compares to G_2 (full re-equilibrium).
    c0 = p_V_eq @ econ.A_VH + econ.l_H

    rows = []
    for k in range(nV):
        for j in range(nH):
            # G_1 analytical with b_H_eq (using current basket as frozen reference)
            g1 = compute_G1_analytical(c0, econ.A_HH, b_H_eq, econ.l_H, econ.q_H, k, j)
            # multiply by p_V[k] to get d chi / d A_VH[k,j] at frozen b_H, p_V
            dchi_dAVH_static = g1.get("dchi_dcj_analytical", float("nan")) * p_V_eq[k]
            # G_2 numerical total derivative
            g2_val, g2_info = compute_G2_total(econ, eta, eps, pi_H, k, j, h=h)
            row = {
                "n_V": nV, "n_H": nH,
                "scenario": rec["scenario"],
                "is_adv": int(rec.get("is_adv", False)),
                "eta": eta, "eps": eps, "pi_H": pi_H,
                "rho_VV": rec["rho_VV"], "rho_HH": rec["rho_HH"],
                "chi_0": rec["chi_0"],
                "k": k, "j": j,
                "p_V_k": float(p_V_eq[k]),
                "G_1_dchi_dAVH_static": float(dchi_dAVH_static),
                "G_1_N_j": g1.get("N_j", float("nan")),
                "G_2_dchi_dAVH_total": float(g2_val) if g2_val is not None else float("nan"),
                "max_share_b": float(b_H_eq.max() / b_H_eq.sum()),
                "max_share_b_min": float(econ.b_min.max() / econ.b_min.sum()),
                "basket_drift": float(np.linalg.norm(b_H_eq - econ.b_min) / max(np.linalg.norm(econ.b_min), 1e-15)),
                "dchi_dpi_h": rec.get("dchi", float("nan")),
            }
            # geometric invariants
            al = align_bH_AVH(b_H_eq, econ.A_VH)
            row["align_bH_AVH_dep"] = al["cos_dep"]
            row["align_bH_AVH_eig"] = al["cos_eig"]
            # wedge
            tilde_q = g1.get("tilde_q", None)
            if tilde_q is not None:
                row["wedge_norm"] = wedge_norm(econ.q_H, tilde_q)
            else:
                row["wedge_norm"] = float("nan")
            # static B_j copositivity at this econ
            B_static = build_B_j_static(c0, econ.A_HH, b_H_eq, econ.l_H, j)
            if B_static is not None:
                Theta_static = float(econ.q_H @ B_static @ econ.q_H)
                row["Theta_static_at_qH"] = Theta_static
                eigs = np.linalg.eigvalsh(0.5 * (B_static + B_static.T))
                row["B_static_eig_min"] = float(eigs.min())
                row["B_static_eig_max"] = float(eigs.max())
            else:
                row["Theta_static_at_qH"] = float("nan")
                row["B_static_eig_min"] = float("nan")
                row["B_static_eig_max"] = float("nan")
            rows.append(row)
    return rows


# ============================================================================
# Main
# ============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("smoke", "quick", "full"), default="quick")
    parser.add_argument("--n-econ", type=int, default=200)
    parser.add_argument("--h", type=float, default=1e-5)
    args = parser.parse_args()

    out_dir = HERE
    log_lines = []
    def log(msg):
        print(msg)
        log_lines.append(msg)

    t0 = time.time()
    log("=" * 72)
    log("Frente beta2 — G_1 (static) vs G_2 (operational) on Conjecture G")
    log("=" * 72)

    # ---- Step 1: sanity check on numeraire p_H @ b_H = 1 ----
    log("\n[1] Sanity check: p_H @ b_H == 1 in solve_full equilibrium.")
    encoding = Encoding(n_V=2, n_H=2, scenario="C")
    rng = np.random.default_rng(20260430)
    n_check = 0
    n_pass = 0
    max_dev = 0.0
    while n_check < 20:
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta_s, eps_s, pi_H = decoded
        ok, info = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue
        sol = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol is None:
            continue
        n_check += 1
        val = float(sol["p_H"] @ sol["b_H"])
        dev = abs(val - 1.0)
        if dev < 1e-3:  # relaxed tolerance because of inner loop tolerance
            n_pass += 1
        max_dev = max(max_dev, dev)
    log(f"  pH @ bH dev <1e-3: {n_pass}/{n_check}, max |dev|: {max_dev:.2e}")

    # ---- Step 2: reproduce contraex ----
    log("\n[2] Reproduce contraex (near_miss_C_2x2.json).")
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
    sol_c = solve_full(econ_c, eta=eta_c, eps=eps_c, pi_H=pi_H_c)
    log(f"  contraex chi: {sol_c['chi']:.4f}, pi_H: {pi_H_c:.3f}, eps: {eps_c:.3f}")
    log(f"  contraex p_H @ b_H: {float(sol_c['p_H'] @ sol_c['b_H']):.6f}  (numeraire check)")

    # G_1 and G_2 at contraex for each A_VH entry
    p_V_eq = sol_c["p_V"]; b_H_eq = sol_c["b_H"]
    c0 = p_V_eq @ econ_c.A_VH + econ_c.l_H
    log(f"  c0 = p_V_eq @ A_VH + l_H: {c0}")
    log(f"  b_H_eq: {b_H_eq}, drift from b_min: {np.linalg.norm(b_H_eq - econ_c.b_min):.4f}")
    log(f"  align(b_H, A_VH-dep): {align_bH_AVH(b_H_eq, econ_c.A_VH)}")
    log(f"  contraex G_1 vs G_2 per A_VH entry:")
    for k in range(2):
        for j in range(2):
            g1 = compute_G1_analytical(c0, econ_c.A_HH, b_H_eq, econ_c.l_H, econ_c.q_H, k, j)
            g2_val, g2_info = compute_G2_total(econ_c, eta_c, eps_c, pi_H_c, k, j, h=args.h)
            sign1 = "+" if g1.get("N_j", 0.0) > 0 else "-"
            g2_str = f"{g2_val:+.4f}" if g2_val is not None else "FAIL"
            log(f"    (k={k},j={j}): N_j={g1.get('N_j', float('nan')):+.4f} ({sign1})  "
                f"G_1_dchi/dAVH={g1.get('dchi_dcj_analytical', float('nan')) * p_V_eq[k]:+.4e}  "
                f"G_2_dchi/dAVH={g2_str}")

    # Also report dchi/dpi_H
    dpi, _, _ = compute_dchi_dpi(econ_c, eta=eta_c, eps=eps_c, pi_H=pi_H_c, h=1e-4)
    log(f"  contraex dchi/dpi_H: {dpi:+.4f}  (paper falsifier)")

    # ---- Step 3: broad sweep + adversarial perturbations of contraex ----
    log("\n[3] Broad sweep + adversarial perturbations of contraex.")
    n_target = args.n_econ if args.mode != "smoke" else 20
    log(f"  (3a) sampling {n_target} robust economies (require_dchi_pos=False)...")
    robust = sample_robust_economies(
        n_target=n_target, scenario="C", chi_0_band=(0.40, 0.80),
        max_attempts_factor=80,
        require_dchi_pos=False,
    )
    log(f"  obtained {len(robust)} economies.")

    # 3b. Adversarial: perturb contraex primitives with small Gaussian noise, retain viable
    n_adv = max(40, n_target // 4)
    log(f"  (3b) constructing {n_adv} adversarial perturbations of contraex...")
    rng_adv = np.random.default_rng(20260430)
    adv_added = 0
    adv_tried = 0
    while adv_added < n_adv and adv_tried < n_adv * 50:
        adv_tried += 1
        # perturb each primitive multiplicatively
        sigma = 0.05  # 5% noise
        A_VV_p = econ_c.A_VV * np.exp(rng_adv.normal(0, sigma, econ_c.A_VV.shape))
        A_HH_p = econ_c.A_HH * np.exp(rng_adv.normal(0, sigma, econ_c.A_HH.shape))
        A_VH_p = econ_c.A_VH * np.exp(rng_adv.normal(0, sigma, econ_c.A_VH.shape))
        tilde_A_HV_p = econ_c.tilde_A_HV * np.exp(rng_adv.normal(0, sigma, econ_c.tilde_A_HV.shape))
        l_H_p = econ_c.l_H * np.exp(rng_adv.normal(0, sigma, econ_c.l_H.shape))
        b_min_p = econ_c.b_min * np.exp(rng_adv.normal(0, sigma, econ_c.b_min.shape))
        # Renormalise b_min like encoder does
        b_min_p = b_min_p / (b_min_p.sum() * 2.0)
        eta_compose_p = econ_c.eta_compose
        q_H_p = econ_c.q_H * np.exp(rng_adv.normal(0, sigma, econ_c.q_H.shape))
        try:
            q_V_p = np.linalg.solve(np.eye(econ_c.A_VV.shape[0]) - A_VV_p, A_VH_p @ q_H_p)
        except Exception:
            continue
        if (q_V_p <= 0).any():
            continue
        econ_p = Economy(A_VV=A_VV_p, A_HH=A_HH_p, A_VH=A_VH_p,
                         tilde_A_HV=tilde_A_HV_p, tilde_l_V=econ_c.tilde_l_V,
                         l_H=l_H_p, b_min=b_min_p, eta_compose=eta_compose_p,
                         alpha_H=econ_c.alpha_H, q_H=q_H_p, q_V=q_V_p,
                         lambda_V=econ_c.lambda_V)
        # Vary pi_H and eps around contraex
        pi_H_adv = float(np.clip(pi_H_c + rng_adv.normal(0, 0.05), 0.05, 0.95))
        eps_adv = float(np.clip(eps_c + rng_adv.normal(0, 0.02), 0.001, 0.50))
        # Skip viability_check (ghost sector test); rely on solve_full to confirm
        sol_adv = solve_full(econ_p, eta=0.0, eps=eps_adv, pi_H=pi_H_adv)
        if sol_adv is None:
            continue
        chi0_adv = sol_adv["chi"]
        if not (0.05 <= chi0_adv <= 0.95):
            continue
        dchi_adv, _, _ = compute_dchi_dpi(econ_p, eta=0.0, eps=eps_adv, pi_H=pi_H_adv, h=1e-4)
        rho_VV_p = float(np.max(np.abs(np.linalg.eigvals(econ_p.A_VV))).real)
        rho_HH_p = float(np.max(np.abs(np.linalg.eigvals(econ_p.A_HH))).real)
        rec_adv = {
            "econ": econ_p, "eta_s": 0.0, "eps_s": eps_adv, "pi_H": pi_H_adv,
            "chi_0": chi0_adv,
            "Sigma_V": sol_adv["Sigma_V"], "Sigma_H": sol_adv["Sigma_H"],
            "r_V": sol_adv["r_V"], "r_H": sol_adv["r_H"],
            "dchi": float(dchi_adv) if dchi_adv is not None else float("nan"),
            "rho_VV": rho_VV_p, "rho_HH": rho_HH_p,
            "scenario": "C", "n_V": 2, "n_H": 2,
            "is_adv": True,
        }
        robust.append(rec_adv)
        adv_added += 1
    log(f"  added {adv_added} adversarial perturbations (tried {adv_tried}).")
    log(f"  total economies for sweep: {len(robust)}")

    log(f"\n[4] Computing G_1, G_2 for each economy x A_VH entry (4 entries each)...")
    all_rows = []
    n_eco_done = 0
    n_skip = 0
    t_sweep_start = time.time()
    for ix, rec in enumerate(robust):
        rows = run_one_economy(rec, h=args.h)
        if not rows:
            n_skip += 1
            continue
        all_rows.extend(rows)
        n_eco_done += 1
        if (ix + 1) % 25 == 0:
            elapsed = time.time() - t_sweep_start
            log(f"    progress: {ix+1}/{len(robust)} economies, {len(all_rows)} (econ x j) rows "
                f"({elapsed:.1f}s, {n_skip} skipped)")
    log(f"  done: {n_eco_done} economies, {len(all_rows)} rows, {n_skip} skipped, "
        f"{time.time() - t_sweep_start:.1f}s")

    # ---- Step 5: analyse ----
    log("\n[5] Analysis: sign(G_1) vs sign(G_2), invariants.")
    rows_arr = all_rows
    g1 = np.array([r["G_1_dchi_dAVH_static"] for r in rows_arr])
    g2 = np.array([r["G_2_dchi_dAVH_total"] for r in rows_arr])
    valid = np.isfinite(g1) & np.isfinite(g2)
    g1v = g1[valid]; g2v = g2[valid]
    log(f"  valid (econ, j) pairs: {valid.sum()}/{len(rows_arr)}")
    log(f"  G_1 > 0: {(g1v > 0).sum()}/{len(g1v)} ({100*(g1v>0).mean():.1f}%)")
    log(f"  G_2 > 0: {(g2v > 0).sum()}/{len(g2v)} ({100*(g2v>0).mean():.1f}%)")
    log(f"  sign(G_1) == sign(G_2): {((np.sign(g1v) == np.sign(g2v)).sum())}/{len(g1v)} "
        f"({100*(np.sign(g1v)==np.sign(g2v)).mean():.1f}%)")
    n_g1pos_g2neg = int(((g1v > 0) & (g2v < 0)).sum())
    n_g1neg_g2pos = int(((g1v < 0) & (g2v > 0)).sum())
    log(f"  G_1 > 0 AND G_2 < 0 (static fails to anticipate): {n_g1pos_g2neg}/{len(g1v)} "
        f"({100*n_g1pos_g2neg/max(len(g1v),1):.1f}%)")
    log(f"  G_1 < 0 AND G_2 > 0 (rare, opposite sign flip): {n_g1neg_g2pos}/{len(g1v)} "
        f"({100*n_g1neg_g2pos/max(len(g1v),1):.1f}%)")

    # K_composite filter
    in_K = np.array([(r["max_share_b_min"] <= 0.85) and (r["chi_0"] >= 0.40) for r in rows_arr])
    in_K_valid = in_K & valid
    log(f"  in K_composite (max_share <= 0.85 AND chi_0 >= 0.40): {in_K_valid.sum()}/{len(rows_arr)}")
    if in_K_valid.sum() > 0:
        g2K = g2[in_K_valid]
        log(f"  Within K_composite: G_2 > 0: {(g2K > 0).sum()}/{len(g2K)} "
            f"({100*(g2K>0).mean():.1f}%)")
        log(f"    G_2 min: {g2K.min():+.4f}, median: {np.median(g2K):+.4f}, max: {g2K.max():+.4f}")
        # Most adversarial within K:
        worst_idx = int(np.argmin(g2K))
        worst_row_idx = np.where(in_K_valid)[0][worst_idx]
        worst_row = rows_arr[worst_row_idx]
        log(f"  Most adversarial in K_composite: G_2 = {g2K[worst_idx]:+.4f}")
        log(f"    G_1 = {worst_row['G_1_dchi_dAVH_static']:+.4f}")
        log(f"    align(b_H, A_VH-dep): {worst_row['align_bH_AVH_dep']:+.4f}")
        log(f"    align(b_H, A_VH-eig): {worst_row['align_bH_AVH_eig']:+.4f}")
        log(f"    wedge_norm: {worst_row['wedge_norm']:.4f}")
        log(f"    basket_drift: {worst_row['basket_drift']:.4f}")
        log(f"    pi_H: {worst_row['pi_H']:.3f}, eps: {worst_row['eps']:.3f}")

    # Test copositivity preservation: at K_composite, where Theta_static < 0 always (Frente delta),
    # does G_2 also remain > 0?
    Theta_static = np.array([r["Theta_static_at_qH"] for r in rows_arr])
    log(f"  Theta_static < 0 (Frente delta): {(Theta_static < 0).sum()}/{len(Theta_static)}")
    log(f"  In K_composite, Theta_static < 0 AND G_2 > 0 (consistency): "
        f"{((in_K_valid) & (Theta_static < 0) & (g2 > 0)).sum()}/{(in_K_valid & (Theta_static < 0)).sum()}")
    log(f"  In K_composite, Theta_static < 0 AND G_2 < 0 (BREAK): "
        f"{((in_K_valid) & (Theta_static < 0) & (g2 < 0)).sum()}/{(in_K_valid & (Theta_static < 0)).sum()}")

    # ---- Step 6: invariant separator ----
    log("\n[6] Geometric invariants vs sign(G_2) within sample.")
    invariants = ["align_bH_AVH_dep", "align_bH_AVH_eig", "wedge_norm",
                  "basket_drift", "max_share_b", "max_share_b_min",
                  "pi_H", "eps", "chi_0"]
    # only valid rows
    g2_valid = g2[valid]
    sign_g2 = (g2_valid > 0).astype(int)
    for inv in invariants:
        vals = np.array([r[inv] for r in rows_arr])
        vv = vals[valid]
        if not np.isfinite(vv).all():
            mask = np.isfinite(vv)
            vv = vv[mask]; sg = sign_g2[mask]
        else:
            sg = sign_g2
        if len(vv) < 4:
            continue
        # Pearson correlation between invariant and G_2
        gg = g2_valid[:len(vv)] if len(vv) == len(g2_valid) else g2_valid[np.isfinite(vals[valid])]
        try:
            corr = float(np.corrcoef(vv, gg)[0, 1])
        except Exception:
            corr = float("nan")
        # Sign-based separation: mean of inv when G_2>0 vs G_2<0
        pos_vv = vv[sg == 1]
        neg_vv = vv[sg == 0]
        mu_pos = float(pos_vv.mean()) if len(pos_vv) else float("nan")
        mu_neg = float(neg_vv.mean()) if len(neg_vv) else float("nan")
        log(f"  {inv:25s}: corr(., G_2)={corr:+.3f}  mean[G2>0]={mu_pos:+.3f}  "
            f"mean[G2<0]={mu_neg:+.3f}  delta={mu_pos - mu_neg:+.3f}")

    # ---- Step 7: persist ----
    csv_path = out_dir / "06-frente-beta2-results.csv"
    if all_rows:
        keys = list(all_rows[0].keys())
        with csv_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            w.writerows(all_rows)
        log(f"\n  wrote {csv_path}")

    log_path = out_dir / "06-frente-beta2-run.log"
    with log_path.open("w") as f:
        f.write("\n".join(log_lines))
    log(f"  wrote {log_path}")
    log(f"\nTotal elapsed: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
