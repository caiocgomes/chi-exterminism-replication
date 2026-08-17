"""
Frente (b) — Schur-complement / operator-norm attack on $B_j^{(\text{ext})}$.

Strategy (per advisor guidance):
1. Avoid SymPy (Frente delta already established explosion; 18-176 monomials).
2. Operate at OPERATOR / NORM level:
   - $B_j^{(0)}$ closed-form (Frente delta) for the static slice.
   - $B_j^{(\varepsilon)}$ and $B_j^{(\text{basket})}$ as perturbations of B_j^{(0)},
     with operator norms estimated via finite-difference Hessian at the
     equilibrium point.
3. Schur as PERTURBATION of copositivity gap, not as block-by-index:
     gamma(B_j^{(0)}; q) := -q^T B_j^{(0)} q > 0 uniformly under viability.
     Then -q^T B_j^{(ext)} q >= gamma_0 - eps ||B_eps||_op ||q||^2 - ||B_basket||_op ||q||^2.
4. Extract C as explicit function of:
   - rho(A_VV), rho(A_HH)  via Sraffa-style amplifiers
   - ||tilde A_HV||         via cost-loop coupling
   - alpha_H, pi_H          via basket-feedback gain
   - rho(K_b)               via implicit-function-theorem inverse
5. Verify on 200 economies in K_composite that the formula-derived C falls
   in the empirical band [0.5, 2.0].

Usage: python 10-frente-b-schur-complement.py
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from dataclasses import asdict, dataclass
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

RNG = np.random.default_rng(20260430)


# ============================================================================
# Static B_j^{(0)} — copia da formula de Frente delta (5)
# ============================================================================

def solve_beta_static(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray,
                     tol: float = 1e-12) -> float:
    """beta * c @ (I - beta A_HH)^-1 b_H = 1, in (1, 1/rho).

    NOTE: this uses paper-convention (beta factor outside). For consistency with
    operational comparisons we'll also use solver-convention separately.
    """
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
        if abs(f - 1.0) < tol:
            return mid
        if f > 1.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def build_B0_j(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray,
               l_H: np.ndarray, j: int) -> tuple[np.ndarray, dict]:
    """Closed-form B_j^{(0)} from Frente delta (paper convention).

    B_j = 0.5 * [ (beta-1) * Delta * (m_j u^T + u m_j^T)
                  - beta * tilde_b_j * (s u^T + u s^T)
                  - (beta-1) * Delta * (v e_j^T + e_j v^T) ]
    """
    n = A_HH.shape[0]
    beta = solve_beta_static(c, A_HH, b_H)
    if not math.isfinite(beta):
        raise ValueError("infeasible")
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    M2 = M @ M
    tilde_b = M @ b_H
    Delta = float(c @ M2 @ b_H)
    u = (c - l_H).reshape(-1)
    v = (M.T @ c.reshape(-1, 1)).reshape(-1)
    w = (M2.T @ c.reshape(-1, 1)).reshape(-1)
    r = c.reshape(-1)
    e_j = np.zeros(n); e_j[j] = 1.0
    m_j = (M.T @ e_j).reshape(-1)
    s = v + ((beta - 1.0) / beta) * (w - r)
    tb_j = float(tilde_b[j])

    def sym(x, y):
        return 0.5 * (np.outer(x, y) + np.outer(y, x))

    B = (
        (beta - 1.0) * Delta * sym(m_j, u)
        - beta * tb_j * sym(s, u)
        - (beta - 1.0) * Delta * sym(v, e_j)
    )
    info = {"beta": beta, "Delta": Delta, "M": M, "tilde_b": tilde_b}
    return 0.5 * (B + B.T), info


# ============================================================================
# Operational equilibrium and perturbations (numerical)
# ============================================================================

def chi_at_qH(econ: Economy, q_H: np.ndarray, eta: float, eps: float,
              pi_H: float) -> Optional[float]:
    """Evaluate chi at a perturbed q_H. Recomputes q_V via material balance."""
    n_V = econ.A_VV.shape[0]
    try:
        q_V = np.linalg.solve(np.eye(n_V) - econ.A_VV, econ.A_VH @ q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V <= 0).any():
        return None
    econ_q = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=q_H, q_V=q_V, lambda_V=econ.lambda_V,
    )
    sol = solve_full(econ_q, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        return None
    return float(sol["chi"])


def hessian_chi_q(econ: Economy, eta: float, eps: float, pi_H: float,
                  h: float = 1e-3) -> Optional[np.ndarray]:
    """Numerical Hessian of chi(q_H) at equilibrium, including basket+eps feedback.

    Returns symmetric matrix H_chi of shape (n_H, n_H). Used to estimate operator
    norm of B_j^{(\text{ext})} via a related quadratic form.
    """
    n = econ.q_H.shape[0]
    q0 = econ.q_H.copy()
    f00 = chi_at_qH(econ, q0, eta, eps, pi_H)
    if f00 is None:
        return None
    H = np.zeros((n, n))
    for i in range(n):
        for jj in range(i, n):
            qpp = q0.copy(); qpp[i] += h; qpp[jj] += h
            qmm = q0.copy(); qmm[i] -= h; qmm[jj] -= h
            qpm = q0.copy(); qpm[i] += h; qpm[jj] -= h
            qmp = q0.copy(); qmp[i] -= h; qmp[jj] += h
            f_pp = chi_at_qH(econ, qpp, eta, eps, pi_H)
            f_mm = chi_at_qH(econ, qmm, eta, eps, pi_H)
            f_pm = chi_at_qH(econ, qpm, eta, eps, pi_H)
            f_mp = chi_at_qH(econ, qmp, eta, eps, pi_H)
            if any(x is None for x in (f_pp, f_mm, f_pm, f_mp)):
                return None
            H[i, jj] = (f_pp + f_mm - f_pm - f_mp) / (4 * h * h)
            H[jj, i] = H[i, jj]
    return 0.5 * (H + H.T)


# ============================================================================
# Spectral primitives for operator-norm bound
# ============================================================================

def perron_root(A: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(A))).real)


def sraffa_norm(A: np.ndarray, beta: float) -> float:
    """||(I - beta A)^-1||_2 (spectral) — diverges as beta -> 1/rho(A)."""
    n = A.shape[0]
    M = np.linalg.inv(np.eye(n) - beta * A)
    return float(np.linalg.norm(M, ord=2))


def estimate_K_b(econ: Economy, sol: dict, pi_H: float,
                 h: float = 1e-4) -> tuple[np.ndarray, float]:
    """Estimate K_b = (pi_H alpha_H / L_H) eta_compose * grad_b Sigma_H, by finite
    differences on the basket coordinates inside solve_full.

    Returns (K_b matrix, rho(K_b)).
    """
    n = econ.b_min.shape[0]
    L_H = float(econ.l_H @ econ.q_H)
    K_b = np.zeros((n, n))
    Sigma_H_0 = float(sol["Sigma_H"])
    for k in range(n):
        b_p = econ.b_min.copy(); b_p[k] += h
        b_m = econ.b_min.copy(); b_m[k] -= h
        if (b_p <= 0).any() or (b_m <= 0).any():
            return K_b, float("nan")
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
        # Use pi_H = 0 to freeze basket so we get d Sigma_H / d b
        sol_p = solve_full(econ_p, eta=0.0, eps=0.0, pi_H=0.0)
        sol_m = solve_full(econ_m, eta=0.0, eps=0.0, pi_H=0.0)
        if sol_p is None or sol_m is None:
            return K_b, float("nan")
        dSigma_H_dbk = (sol_p["Sigma_H"] - sol_m["Sigma_H"]) / (2 * h)
        # K_b[h, k] := (pi_H * alpha_H / L_H) * eta_compose[h] * dSigma_H/dbk
        for hh in range(n):
            K_b[hh, k] = (pi_H * econ.alpha_H / max(L_H, 1e-12)) * econ.eta_compose[hh] * dSigma_H_dbk
    rho_Kb = perron_root(K_b)
    return K_b, rho_Kb


# ============================================================================
# Estimation of B_j^{(eps)} and B_j^{(basket)} operator norms via FD
# ============================================================================

def estimate_Bext_norm_via_FD(econ: Economy, j: int, eta: float, eps: float,
                               pi_H: float, h_q: float = 1e-3, h_c: float = 1e-5
                               ) -> Optional[dict]:
    """Estimate operator norms of B_j^{(0)}, B_j^{(\varepsilon)}, B_j^{(basket)}
    via numerical Hessians of chi w.r.t. q at three operational points:
      - eta=0, eps=0, pi_H=0   : static slice (gives B^{(0)} structure)
      - eta=0, eps>0, pi_H=0   : eps-only slice (B^{(0)} + eps B^{(eps)})
      - eta=0, eps=0, pi_H>0   : basket-only slice (B^{(0)} + B^{(basket)})

    Then ||B^{(eps)}||_op ~ ||H_eps - H_0||_op / eps and similarly for basket.
    """
    H_0 = hessian_chi_q(econ, eta=0.0, eps=0.0, pi_H=0.0, h=h_q)
    if H_0 is None:
        return None
    H_eps = hessian_chi_q(econ, eta=0.0, eps=eps, pi_H=0.0, h=h_q)
    H_bsk = hessian_chi_q(econ, eta=0.0, eps=0.0, pi_H=pi_H, h=h_q)
    if H_eps is None or H_bsk is None:
        return None
    # Note: these are hessians of chi, not B_j directly. We use them as proxies
    # for operator norms relative to the static baseline. The interpretation:
    # delta_H = H_eps - H_0 has scale eps * ||B_j^{(eps)}|| up to constants;
    # delta_H_bsk = H_bsk - H_0 has scale ||B_j^{(basket)}||.
    norm_H0 = float(np.linalg.norm(H_0, ord=2))
    norm_dHeps = float(np.linalg.norm(H_eps - H_0, ord=2))
    norm_dHbsk = float(np.linalg.norm(H_bsk - H_0, ord=2))
    return {
        "norm_H0": norm_H0,
        "norm_dHeps": norm_dHeps,
        "norm_dHbsk": norm_dHbsk,
        "norm_dHeps_per_eps": norm_dHeps / max(eps, 1e-12),
        "norm_dHbsk_per_piH": norm_dHbsk / max(pi_H, 1e-12),
        "H_0": H_0,
        "H_eps": H_eps,
        "H_bsk": H_bsk,
    }


# ============================================================================
# Operator-norm formula for C (theoretical bound)
# ============================================================================

def C_theoretical(econ: Economy, sol: dict, eps: float, pi_H: float,
                  K_b_norm: float) -> dict:
    """Theoretical operator-norm bound on C from the Schur perturbation argument:

      C_theo = ||B_j^{(basket)}||_op / [c1 * (1 - max_h) * chi0 * pi_H * max_h * align]
             ~ alpha_H / L_H * pi_H * ||(I - K_b)^-1|| * ||eta||
                * ||grad_c Sigma_H||_op / [c1 * (1-max_h) * chi0 * pi_H * max_h * align]

    We track also:
      eps_amplifier = ||tilde A_HV|| * ||(I - (1+r_V) A_VV)^-1||
      basket_amplifier = pi_H * alpha_H / L_H * ||(I - K_b)^-1|| * ||eta||
      sraffa_amplifier = ||(I - beta A_HH)^-1|| (paper convention)
    """
    rho_HH = perron_root(econ.A_HH)
    rho_VV = perron_root(econ.A_VV)
    n_V = econ.A_VV.shape[0]
    n_H = econ.A_HH.shape[0]
    L_H = float(econ.l_H @ econ.q_H)
    p_V = sol["p_V"]
    p_H = sol["p_H"]
    r_V = sol["r_V"]
    r_H = sol["r_H"]
    chi0 = float(sol["chi"])

    # Spectral amplifiers
    sraffa_VV = sraffa_norm(econ.A_VV, 1.0 + r_V)
    sraffa_HH = sraffa_norm(econ.A_HH, 1.0 + r_H)
    norm_AHV = float(np.linalg.norm(econ.tilde_A_HV, ord=2))
    norm_AVH = float(np.linalg.norm(econ.A_VH, ord=2))
    norm_eta = float(np.linalg.norm(econ.eta_compose, ord=2))
    max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-12))

    # eps amplifier
    eps_amp = eps * norm_AHV * sraffa_VV

    # basket amplifier
    if K_b_norm < 1.0 and math.isfinite(K_b_norm):
        IKb_inv_norm = 1.0 / max(1.0 - K_b_norm, 1e-12)
    else:
        IKb_inv_norm = float("nan")
    basket_amp = (pi_H * econ.alpha_H / max(L_H, 1e-12)) * IKb_inv_norm * norm_eta

    # alignment via cosine
    bH_norm = float(np.linalg.norm(econ.b_min)) + 1e-15
    AVH_proj = econ.A_VH @ econ.b_min
    align = float(np.linalg.norm(AVH_proj) / (bH_norm * float(np.linalg.norm(econ.A_VH))) ) if float(np.linalg.norm(econ.A_VH)) > 0 else 0.0

    # Note: $c_1$ is the inferior bound constant from Frente 08 (~0.126 empirical).
    # We use that as fixed scale to avoid circularity.
    c1_emp = 0.126

    # Theoretical C bound (loose form):
    #   C_theo = basket_amp * sraffa_HH * norm_AVH / [c1 * (1 - max_h) * chi0 * max_h * align]
    # The basket-feedback magnitude scales as $\pi_H \cdot \max_h \cdot$ align in
    # G_refined, so when we strip those out we get the C in front.
    denom = max(c1_emp * (1.0 - max_share) * chi0 * max(max_share, 1e-3) * max(align, 1e-3), 1e-12)
    C_theo = basket_amp * sraffa_HH * norm_AVH / denom
    # Extra bound from eps channel (typically dominated by basket)
    C_theo_eps = eps_amp * sraffa_HH * norm_AVH / denom

    return {
        "rho_HH": rho_HH,
        "rho_VV": rho_VV,
        "sraffa_VV": sraffa_VV,
        "sraffa_HH": sraffa_HH,
        "norm_AHV": norm_AHV,
        "norm_AVH": norm_AVH,
        "norm_eta": norm_eta,
        "max_share": max_share,
        "chi0": chi0,
        "alpha_H": econ.alpha_H,
        "pi_H": pi_H,
        "eps": eps,
        "L_H": L_H,
        "K_b_norm": K_b_norm,
        "IKb_inv_norm": IKb_inv_norm,
        "eps_amplifier": eps_amp,
        "basket_amplifier": basket_amp,
        "align": align,
        "C_theo_basket": C_theo,
        "C_theo_eps": C_theo_eps,
        "C_theo": max(C_theo, C_theo_eps),
    }


# ============================================================================
# Empirical C from G_2 vs G_refined^(2) decomposition
# ============================================================================

def empirical_C(econ: Economy, eta: float, eps: float, pi_H: float, k: int, j: int,
                h: float = 1e-5) -> Optional[dict]:
    """Compute G_2 = d chi / d A_VH[k,j] via central FD on solve_full,
    G_1 (static, eps=0, pi_H=0), and the basket-only and eps-only components.

    Returns delta_basket = G2_basket - G2_static, delta_eps similarly,
    plus ratios used to back out an empirical C in the bound.
    """
    A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
    A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
    n_V = econ.A_VV.shape[0]
    try:
        q_V_p = np.linalg.solve(np.eye(n_V) - econ.A_VV, A_VH_p @ econ.q_H)
        q_V_m = np.linalg.solve(np.eye(n_V) - econ.A_VV, A_VH_m @ econ.q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V_p <= 0).any() or (q_V_m <= 0).any():
        return None
    econ_p = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p, lambda_V=econ.lambda_V,
    )
    econ_m = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_m,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_m, lambda_V=econ.lambda_V,
    )

    def fd(eta_, eps_, pi_):
        sp = solve_full(econ_p, eta=eta_, eps=eps_, pi_H=pi_)
        sm = solve_full(econ_m, eta=eta_, eps=eps_, pi_H=pi_)
        if sp is None or sm is None:
            return None
        return (sp["chi"] - sm["chi"]) / (2.0 * h)

    G2_full = fd(eta, eps, pi_H)
    G2_static = fd(0.0, 0.0, 0.0)
    G2_basket = fd(0.0, 0.0, pi_H)
    G2_eps = fd(0.0, eps, 0.0)
    if any(x is None for x in (G2_full, G2_static, G2_basket, G2_eps)):
        return None
    return {
        "G2_full": G2_full,
        "G2_static": G2_static,
        "G2_basket": G2_basket,
        "G2_eps": G2_eps,
        "delta_basket": G2_basket - G2_static,
        "delta_eps": G2_eps - G2_static,
        "residual": G2_full - (G2_static + (G2_basket - G2_static) + (G2_eps - G2_static)),
    }


# ============================================================================
# Driver
# ============================================================================

def run_economies(target: int = 200, n_V: int = 2, n_H: int = 2,
                  scenario: str = "C", out_csv: Path | None = None,
                  log_every: int = 10) -> dict:
    """Sample target K_composite economies, compute theoretical C and empirical C
    via the decomposition in Frente 08. Compare."""

    if out_csv is None:
        out_csv = HERE / "10-frente-b-schur-complement.csv"

    # Use the existing K_composite sampler
    print(f"[setup] sampling {target} K_composite economies, n_V={n_V}, n_H={n_H}, scenario={scenario}")
    t0 = time.time()
    economies = sample_robust_economies(
        n_target=target, n_V=n_V, n_H=n_H, scenario=scenario,
        base_seed=20260430,
    )
    print(f"[setup] sampled {len(economies)} economies in {time.time() - t0:.1f}s")

    rows = []
    accepted = 0
    skipped_solver = 0
    skipped_hess = 0
    for idx, item in enumerate(economies):
        econ: Economy = item["econ"]
        eta_ = float(item.get("eta_s", 0.0))
        eps_ = float(item.get("eps_s", 0.05))
        pi_H_ = float(item.get("pi_H", 0.5))

        sol = solve_full(econ, eta=eta_, eps=eps_, pi_H=pi_H_)
        if sol is None:
            skipped_solver += 1
            continue
        # K_b estimation
        K_b, rho_Kb = estimate_K_b(econ, sol, pi_H_, h=1e-4)
        if not math.isfinite(rho_Kb):
            skipped_hess += 1
            continue
        # Theoretical C
        C_theo = C_theoretical(econ, sol, eps_, pi_H_, rho_Kb)

        # Empirical C: pick (k=0, j=0) entry; could iterate but cost is high
        emp = empirical_C(econ, eta_, eps_, pi_H_, k=0, j=0, h=1e-5)
        if emp is None:
            skipped_solver += 1
            continue

        # Composite G_refined^(2) form: (1 - max_h) * chi0 - C * align * pi_H * max_h
        # Implied C from empirical decomposition:
        # delta_basket ~ - C * align * pi_H * max_h * (something), so
        #   |delta_basket| / (align * pi_H * max_h) gives empirical scale of C
        max_share = C_theo["max_share"]
        align = C_theo["align"]
        pi_H = C_theo["pi_H"]
        chi0 = C_theo["chi0"]
        denom_emp = max(align * pi_H * max_share, 1e-6)
        # |delta_basket / G2_static| normalizes scale; then divide by denom for C
        if abs(emp["G2_static"]) > 1e-9:
            C_emp_basket = abs(emp["delta_basket"] / emp["G2_static"]) / denom_emp
            C_emp_eps = abs(emp["delta_eps"] / emp["G2_static"]) / denom_emp
        else:
            C_emp_basket = float("nan")
            C_emp_eps = float("nan")

        row = {
            "idx": idx,
            "n_V": n_V,
            "n_H": n_H,
            "rho_HH": C_theo["rho_HH"],
            "rho_VV": C_theo["rho_VV"],
            "sraffa_VV": C_theo["sraffa_VV"],
            "sraffa_HH": C_theo["sraffa_HH"],
            "norm_AHV": C_theo["norm_AHV"],
            "norm_AVH": C_theo["norm_AVH"],
            "K_b_norm": rho_Kb,
            "IKb_inv_norm": C_theo["IKb_inv_norm"],
            "eps_amplifier": C_theo["eps_amplifier"],
            "basket_amplifier": C_theo["basket_amplifier"],
            "max_share": max_share,
            "chi0": chi0,
            "align": align,
            "pi_H": pi_H,
            "eps": eps_,
            "alpha_H": econ.alpha_H,
            "C_theo_basket": C_theo["C_theo_basket"],
            "C_theo_eps": C_theo["C_theo_eps"],
            "C_theo": C_theo["C_theo"],
            "G2_full": emp["G2_full"],
            "G2_static": emp["G2_static"],
            "G2_basket": emp["G2_basket"],
            "G2_eps": emp["G2_eps"],
            "delta_basket": emp["delta_basket"],
            "delta_eps": emp["delta_eps"],
            "residual": emp["residual"],
            "C_emp_basket": C_emp_basket,
            "C_emp_eps": C_emp_eps,
            "G2_full_positive": emp["G2_full"] > 0,
        }
        rows.append(row)
        accepted += 1
        if accepted % log_every == 0:
            print(f"  [progress] accepted {accepted}, last C_theo={C_theo['C_theo']:.3e}, "
                  f"K_b_norm={rho_Kb:.3f}, G2_full={emp['G2_full']:+.3e}")

    print(f"[done] accepted {accepted}, skipped solver={skipped_solver}, skipped hess={skipped_hess}")
    if rows:
        keys = list(rows[0].keys())
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"[done] wrote {out_csv}")

    # ============================== summary ==============================
    if not rows:
        return {"accepted": 0}
    arr = lambda key: np.array([r[key] for r in rows], dtype=float)

    summary = {
        "accepted": accepted,
        "skipped_solver": skipped_solver,
        "skipped_hess": skipped_hess,
        "G2_positive_pct": 100.0 * float(np.mean(arr("G2_full") > 0)),
        # K_b stability: under K_composite, rho(K_b) should be < 1
        "K_b_norm_max": float(np.nanmax(arr("K_b_norm"))),
        "K_b_norm_mean": float(np.nanmean(arr("K_b_norm"))),
        "K_b_norm_q95": float(np.nanpercentile(arr("K_b_norm"), 95)),
        "K_b_lt_1_pct": 100.0 * float(np.mean(arr("K_b_norm") < 1.0)),
        # C theoretical vs empirical
        "C_theo_median": float(np.nanmedian(arr("C_theo"))),
        "C_theo_q05": float(np.nanpercentile(arr("C_theo"), 5)),
        "C_theo_q95": float(np.nanpercentile(arr("C_theo"), 95)),
        "C_emp_basket_median": float(np.nanmedian(arr("C_emp_basket"))),
        "C_emp_basket_q05": float(np.nanpercentile(arr("C_emp_basket"), 5)),
        "C_emp_basket_q95": float(np.nanpercentile(arr("C_emp_basket"), 95)),
        # Sraffa amplifier behavior
        "sraffa_HH_max": float(np.max(arr("sraffa_HH"))),
        "sraffa_HH_median": float(np.median(arr("sraffa_HH"))),
        "sraffa_HH_q95": float(np.percentile(arr("sraffa_HH"), 95)),
        # Decomposition residual
        "residual_relative_median": float(np.nanmedian(np.abs(arr("residual")) / np.maximum(np.abs(arr("G2_full")), 1e-12))),
        "residual_relative_q95": float(np.nanpercentile(np.abs(arr("residual")) / np.maximum(np.abs(arr("G2_full")), 1e-12), 95)),
    }
    print("\n[summary]")
    for k, v in summary.items():
        print(f"  {k}: {v}")

    # Persist summary
    with open(HERE / "10-frente-b-schur-complement-summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[done] wrote summary JSON")

    return summary


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--target", type=int, default=200)
    p.add_argument("--mode", choices=["smoke", "full"], default="full")
    args = p.parse_args()
    target = 30 if args.mode == "smoke" else args.target
    run_economies(target=target, n_V=2, n_H=2, scenario="C")
