r"""
Canonical adversarial search for counterexamples to Q8: \partial chi / \partial pi_H > 0.

This is a corrected version of adversarial_search.py.  The original solver
diverged from the appendix's published F1-F6 system (apendice-perturbacao-AHV.tex
+ outputs/.drafts/Ahv-perturbation/proof-base-Ahv.md, sec. 1.2) on FOUR points:

1. F1 with extra (1+r_V) factor on RHS perturbation:
       original: p_V (I - (1+r_V) A_VV) = (1+r_V) * eps * p_H tilde_A_HV
       paper:    p_V (I - (1+r_V) A_VV) =           eps * p_H tilde_A_HV
   Difference is (1+r_V_min) ~= 3.3 in the JSON's regime.

2. r_V bracket saturating at upper bound (lo, hi = 0, r_V_min*0.999),
   masking that bisection f(r_V) = sum(p_V) - target_norm has no zero
   in this range with the wrong RHS.

3. lambda_V markup baked into f(r_V) target as
       target_norm = lambda_V * (1+r_V_min) * sum(p_V_PF @ A_VV)
   Appendix F4 is e^T p_V = 1.  lambda_V is a separate monopoly axiom
   not part of F1-F4 -- keeping it in F4 is the original's "componente
   PF artificial" that the user flagged.

4. Convention A (q_H exogenous) instead of Convention B (q_H endogenous
   via F5).  Appendix declares Convention B primary because canal (S_H)
   only operates under it.

This file fixes all four.  Convention adopted: take L_H_exog = l_H @ q_H_decoded
as the exogenous H-sector labour input (equals econ.q_H times l_H at the
encoded primitives), and let q_H solve F5 endogenously.  q_V is eliminated
explicitly via F6.

State: x = (p_V [n_V], p_H [n_H], r_V, r_H, q_H [n_H]), dim 2*n_H + n_V + 2.
Residuals (in same order):
    F1: p_V (I - (1+r_V) A_VV) - eps * p_H @ tilde_A_HV
    F2: p_H (I - (1+r_H) A_HH) - p_V @ A_VH - l_H
    F3: p_H @ b_H(pi_H) - 1                       (numeraire; b_H from Sigma_H)
    F4: e^T p_V - 1                                (internal V normalization)
    F5: q_H - (I - A_HH)^{-1} [eps * tilde_A_HV @ q_V + b_H * L_H_exog]
        with q_V = (I - A_VV)^{-1} A_VH @ q_H   (F6 substituted)

Sigma_V definition uses the OPERATIONAL form from proof-base-Ahv.md eq. above
the dual identity verification (line 204):
    Sigma_V = p_V A_VH q_H - eta * tilde_l_V @ q_V - eps * p_H @ tilde_A_HV @ q_V

Sigma_H = (r_H/(1+r_H)) * p_H @ q_H

chi = Sigma_V / (Sigma_V + Sigma_H)

Solver: scipy.optimize.root with hybr/lm + eps-homotopy from 0.  Hard
residual gate: aborts evaluation if max residual > 1e-10.

Encoding inherits from adversarial_search.py but lambda_V is dropped from F4
(kept in encoding for backward compat but unused by solver).  r_V bracket
issue is moot because we solve F1-F5 jointly via root, no bisection.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import root


HERE = Path(__file__).resolve().parent
RNG_SEED_GLOBAL = 0
np.random.seed(RNG_SEED_GLOBAL)

PENALTY = 1e6
RES_TOL = 1e-10  # hard residual gate for canonical F1-F5 system
N_HOMOTOPY = 40  # eps homotopy steps; can extend if convergence issues


# ============================================================================
# CANONICAL SOLVER (F1-F5, Convention B, no lambda_V in F4, no PF artifact)
# ============================================================================

@dataclass
class Economy:
    A_VV: np.ndarray
    A_HH: np.ndarray
    A_VH: np.ndarray
    tilde_A_HV: np.ndarray
    tilde_l_V: np.ndarray
    l_H: np.ndarray
    b_min: np.ndarray
    eta_compose: np.ndarray
    alpha_H: float
    q_H_decoded: np.ndarray  # decoded (used to anchor L_H_exog)
    L_H_exog: float          # = l_H @ q_H_decoded; exogenous in Convention B
    lambda_V: float          # kept for compat; UNUSED by canonical solver


def perron_left(M: np.ndarray) -> tuple[float, np.ndarray]:
    eigvals, eigvecs = np.linalg.eig(M.T)
    idx = int(np.argmax(np.abs(eigvals)))
    rho = float(np.real(eigvals[idx]))
    v = np.real(eigvecs[:, idx])
    if v.sum() < 0:
        v = -v
    if (v < -1e-9).any():
        v = np.abs(v)
    s = v.sum()
    if s <= 0:
        return rho, np.ones_like(v) / len(v)
    return rho, v / s


def system_residuals(x: np.ndarray, econ: Economy, eta: float, eps: float, pi_H: float) -> np.ndarray:
    """Residuals of canonical F1-F5 (Convention B) at given (eps, pi_H, eta)."""
    n_V = econ.A_VV.shape[0]
    n_H = econ.A_HH.shape[0]

    p_V = x[:n_V]
    p_H = x[n_V:n_V + n_H]
    r_V = x[n_V + n_H]
    r_H = x[n_V + n_H + 1]
    q_H = x[n_V + n_H + 2:]

    # Endogenous q_V via F6
    M_VV_qV = np.eye(n_V) - econ.A_VV
    try:
        q_V = np.linalg.solve(M_VV_qV, econ.A_VH @ q_H)
    except np.linalg.LinAlgError:
        return np.full_like(x, 1e6)

    # Endogenous Sigma_H -> b_H
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    b_H = econ.b_min + pi_H * econ.alpha_H * (Sigma_H / econ.L_H_exog) * econ.eta_compose

    M_VV = np.eye(n_V) - (1.0 + r_V) * econ.A_VV
    M_HH = np.eye(n_H) - (1.0 + r_H) * econ.A_HH

    res = np.empty_like(x)
    # F1 (no extra (1+r_V)): p_V M_VV = eta * tilde_l_V + eps * p_H @ tilde_A_HV
    res[:n_V] = p_V @ M_VV - eta * econ.tilde_l_V - eps * (p_H @ econ.tilde_A_HV)
    # F2: p_H M_HH = p_V A_VH + l_H
    res[n_V:n_V + n_H] = p_H @ M_HH - p_V @ econ.A_VH - econ.l_H
    # F3: p_H @ b_H = 1 (numeraire)
    res[n_V + n_H] = p_H @ b_H - 1.0
    # F4: sum p_V = 1
    res[n_V + n_H + 1] = p_V.sum() - 1.0
    # F5: q_H = (I-A_HH)^-1 [eps tilde_A_HV q_V + b_H L_H]
    M_HH_q = np.eye(n_H) - econ.A_HH
    try:
        q_H_target = np.linalg.solve(M_HH_q, eps * (econ.tilde_A_HV @ q_V) + b_H * econ.L_H_exog)
    except np.linalg.LinAlgError:
        return np.full_like(x, 1e6)
    res[n_V + n_H + 2:] = q_H - q_H_target
    return res


def solve_canonical(econ: Economy, eta: float, eps: float, pi_H: float,
                    x_warm: np.ndarray | None = None,
                    n_homotopy: int = N_HOMOTOPY) -> dict | None:
    """
    Solve F1-F5 (Convention B) at given (eta, eps, pi_H) via eps-homotopy
    starting from eps=0 (where q_H = q_H_decoded by L_H_exog construction).

    Returns dict with all primitives + residuals, or None on failure.
    """
    n_V = econ.A_VV.shape[0]
    n_H = econ.A_HH.shape[0]

    # eps=0 warm start: solve baseline analytically.
    # At eps=eta=0:
    #   F1 collapses to p_V (I - (1+r_V) A_VV) = 0 => r_V = r_V_min, p_V = PF.
    #   F4: sum p_V = 1.
    #   F2: p_H (I - (1+r_H) A_HH) = p_V A_VH + l_H. r_H by F3.
    #   F5: q_H = (I-A_HH)^-1 b_H L_H. (Convention B at eps=0 gives back q_H_decoded by anchoring.)

    if x_warm is None:
        # Warm start at eps=0 via Perron decomposition.
        rho_VV, p_V_pf = perron_left(econ.A_VV)
        if rho_VV <= 0 or rho_VV >= 1:
            return None
        r_V_min = 1.0 / rho_VV - 1.0
        # F4: sum p_V = 1, so p_V = p_V_pf (already sum-normalized to 1).
        p_V0 = p_V_pf

        # Solve H block at eta=eps=0.
        rho_HH = float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real)
        if rho_HH <= 0 or rho_HH >= 1:
            return None
        r_H_max = 1.0 / rho_HH - 1.0

        # Bisect r_H to satisfy F3 with b_H = b_min (pi_H=0 baseline first).
        # Use pi_H_decoded baseline -- start with pi_H = 0 b_H = b_min then iterate.
        p_V_AVH = p_V0 @ econ.A_VH

        def f_rH(r_H_val: float) -> tuple[float, np.ndarray | None]:
            M_HH = np.eye(n_H) - (1.0 + r_H_val) * econ.A_HH
            try:
                p_H = np.linalg.solve(M_HH.T, p_V_AVH + econ.l_H)
            except np.linalg.LinAlgError:
                return float("nan"), None
            if (p_H < 0).any():
                return float("nan"), p_H
            return float(p_H @ econ.b_min) - 1.0, p_H

        lo, hi = 1e-6, r_H_max * 0.9999
        v_lo, _ = f_rH(lo)
        v_hi, _ = f_rH(hi)
        if not (np.isfinite(v_lo) and np.isfinite(v_hi)) or v_lo * v_hi > 0:
            # Try wider bracket
            lo = 1e-9
            v_lo, _ = f_rH(lo)
            if not np.isfinite(v_lo) or v_lo * v_hi > 0:
                return None
        for _ in range(120):
            mid = 0.5 * (lo + hi)
            v_mid, _ = f_rH(mid)
            if not np.isfinite(v_mid):
                return None
            if abs(v_mid) < 1e-13:
                lo = hi = mid
                break
            if v_mid * v_lo < 0:
                hi = mid
            else:
                lo = mid
                v_lo = v_mid
        r_H0 = 0.5 * (lo + hi)
        _, p_H0 = f_rH(r_H0)
        if p_H0 is None:
            return None

        # q_H from F5 at eps=0: q_H = (I-A_HH)^-1 b_min L_H (using b_min as pi_H=0 b_H)
        # But pi_H>0 changes b_H. We do iterative refinement during homotopy.
        # Start q_H from decoded (anchors L_H_exog).
        q_H0 = econ.q_H_decoded.copy()

        x = np.concatenate([p_V0, p_H0, [r_V_min * 0.95], [r_H0], q_H0])
    else:
        x = x_warm.copy()

    # Homotopy from 0 to (eta, eps) with pi_H locked.
    eta_path = np.linspace(0.0, eta, n_homotopy + 1)
    eps_path = np.linspace(0.0, eps, n_homotopy + 1)

    last_x = x.copy()
    for k in range(n_homotopy + 1):
        eta_k = eta_path[k]
        eps_k = eps_path[k]
        # Solve at (eta_k, eps_k)
        sol = root(system_residuals, last_x,
                   args=(econ, eta_k, eps_k, pi_H),
                   method="hybr", tol=1e-14)
        if not sol.success:
            sol = root(system_residuals, last_x,
                       args=(econ, eta_k, eps_k, pi_H),
                       method="lm", tol=1e-14, options={"maxiter": 2000})
        if not sol.success:
            return None
        last_x = sol.x

    x_final = last_x
    p_V = x_final[:n_V]
    p_H = x_final[n_V:n_V + n_H]
    r_V = float(x_final[n_V + n_H])
    r_H = float(x_final[n_V + n_H + 1])
    q_H = x_final[n_V + n_H + 2:]

    # Residual gate
    res_final = system_residuals(x_final, econ, eta, eps, pi_H)
    res_inf = float(np.max(np.abs(res_final)))
    if res_inf > RES_TOL:
        return None

    # Sanity: positive prices, valid r_V/r_H
    if (p_V < -1e-9).any() or (p_H < -1e-9).any():
        return None
    if r_V < 1e-6 or r_H < 1e-6:
        return None
    if (q_H < 0).any():
        return None

    # F6: q_V endogenous
    try:
        q_V = np.linalg.solve(np.eye(n_V) - econ.A_VV, econ.A_VH @ q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V < 0).any():
        return None

    revenue_V = float(p_V @ econ.A_VH @ q_H)
    wage_V = eta * float(econ.tilde_l_V @ q_V)
    cost_V_from_H = eps * float(p_H @ econ.tilde_A_HV @ q_V)
    Sigma_V = revenue_V - wage_V - cost_V_from_H
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if not (np.isfinite(Sigma_V) and np.isfinite(Sigma_H)):
        return None
    if Sigma_V + Sigma_H <= 0:
        return None
    chi = Sigma_V / (Sigma_V + Sigma_H)
    if not np.isfinite(chi):
        return None

    Sigma_H_used = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    b_H = econ.b_min + pi_H * econ.alpha_H * (Sigma_H_used / econ.L_H_exog) * econ.eta_compose

    return {
        "x": x_final, "p_V": p_V, "p_H": p_H, "r_V": r_V, "r_H": r_H, "q_H": q_H, "q_V": q_V,
        "Sigma_V": Sigma_V, "Sigma_H": Sigma_H, "chi": chi, "b_H": b_H,
        "revenue_V": revenue_V, "wage_V": wage_V, "cost_V_from_H": cost_V_from_H,
        "residual_inf": res_inf,
    }


def compute_dchi_dpi(econ: Economy, eta: float, eps: float, pi_H: float, h: float = 1e-3,
                     x_warm: np.ndarray | None = None
                     ) -> tuple[float | None, dict | None, dict | None]:
    if pi_H - h < 1e-6 or pi_H + h > 1 - 1e-6:
        h = max(min(h, pi_H - 1e-6, 1.0 - pi_H - 1e-6) * 0.5, 1e-6)
        if h < 1e-6:
            return None, None, None
    sol_p = solve_canonical(econ, eta, eps, pi_H + h, x_warm=x_warm)
    sol_m = solve_canonical(econ, eta, eps, pi_H - h, x_warm=x_warm)
    if sol_p is None or sol_m is None:
        return None, sol_p, sol_m
    return (sol_p["chi"] - sol_m["chi"]) / (2.0 * h), sol_p, sol_m


# ============================================================================
# ENCODING (inherited; lambda_V kept in space but unused by solver)
# ============================================================================

def softplus(x: np.ndarray) -> np.ndarray:
    return np.log1p(np.exp(np.clip(x, -50, 50)))


def sigmoid(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -50, 50)))


@dataclass
class Encoding:
    n_V: int
    n_H: int
    scenario: str  # 'A', 'B', 'C', 'D'

    @property
    def dim(self) -> int:
        nV, nH = self.n_V, self.n_H
        d = nV*nV + nH*nH + nV*nH + nH*nV + nV + nH + nH + nH + nH + 7
        if self.scenario in ('B', 'D'):
            d += 1
        if self.scenario in ('C', 'D'):
            d += 1
        return d

    def offsets(self) -> dict:
        nV, nH = self.n_V, self.n_H
        o = {}
        i = 0
        o['A_VV'] = i; i += nV*nV
        o['A_HH'] = i; i += nH*nH
        o['A_VH'] = i; i += nV*nH
        o['tilde_A_HV'] = i; i += nH*nV
        o['tilde_l_V'] = i; i += nV
        o['l_H'] = i; i += nH
        o['b_min'] = i; i += nH
        o['eta_compose'] = i; i += nH
        o['q_H'] = i; i += nH
        o['rho_VV'] = i; i += 1
        o['rho_HH'] = i; i += 1
        o['lambda_V'] = i; i += 1
        o['alpha_H'] = i; i += 1
        o['pi_H'] = i; i += 1
        o['a_vh_max'] = i; i += 1
        o['a_hv_max'] = i; i += 1
        if self.scenario in ('B', 'D'):
            o['eta_strength'] = i; i += 1
        if self.scenario in ('C', 'D'):
            o['eps_strength'] = i; i += 1
        return o

    def decode(self, theta: np.ndarray):
        nV, nH = self.n_V, self.n_H
        i = 0
        A_VV_raw = softplus(theta[i:i + nV*nV]) + 0.01; A_VV_raw = A_VV_raw.reshape(nV, nV); i += nV*nV
        A_HH_raw = softplus(theta[i:i + nH*nH]) + 0.01; A_HH_raw = A_HH_raw.reshape(nH, nH); i += nH*nH
        A_VH_raw = sigmoid(theta[i:i + nV*nH]).reshape(nV, nH); i += nV*nH
        tilde_A_HV_raw = sigmoid(theta[i:i + nH*nV]).reshape(nH, nV); i += nH*nV
        tilde_l_V = 0.05 + 0.5 * sigmoid(theta[i:i + nV]); i += nV
        l_H = 0.10 + 1.4 * sigmoid(theta[i:i + nH]); i += nH
        b_min_raw = 0.01 + sigmoid(theta[i:i + nH]); i += nH
        eta_compose_raw = 0.5 + sigmoid(theta[i:i + nH]); i += nH
        q_H = 0.50 + 1.0 * sigmoid(theta[i:i + nH]); i += nH

        rho_VV_target = 0.30 + 0.65 * float(sigmoid(theta[i])); i += 1
        rho_HH_target = 0.20 + 0.50 * float(sigmoid(theta[i])); i += 1
        lambda_V = 1.05 + 2.5 * float(sigmoid(theta[i])); i += 1
        alpha_H = 0.02 + 0.20 * float(sigmoid(theta[i])); i += 1
        pi_H = 0.02 + 0.96 * float(sigmoid(theta[i])); i += 1
        a_vh_max = 0.10 + 1.4 * float(sigmoid(theta[i])); i += 1
        a_hv_max = 0.10 + 0.4 * float(sigmoid(theta[i])); i += 1
        A_VH = A_VH_raw * a_vh_max
        tilde_A_HV = tilde_A_HV_raw * a_hv_max

        if self.scenario in ('B', 'D'):
            eta_strength = 0.20 * float(sigmoid(theta[i])); i += 1
        else:
            eta_strength = 0.0
        if self.scenario in ('C', 'D'):
            eps_strength = 0.20 * float(sigmoid(theta[i])); i += 1
        else:
            eps_strength = 0.0

        try:
            rho_raw = float(np.max(np.abs(np.linalg.eigvals(A_VV_raw))).real)
            rho_HH_raw = float(np.max(np.abs(np.linalg.eigvals(A_HH_raw))).real)
        except np.linalg.LinAlgError:
            return None
        if rho_raw <= 1e-8 or rho_HH_raw <= 1e-8:
            return None
        A_VV = A_VV_raw * (rho_VV_target / rho_raw)
        A_HH = A_HH_raw * (rho_HH_target / rho_HH_raw)

        b_min = b_min_raw / (b_min_raw.sum() * 2.0)
        eta_compose = eta_compose_raw / eta_compose_raw.sum() * nH

        L_H_exog = float(l_H @ q_H)
        if L_H_exog <= 0:
            return None

        econ = Economy(
            A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
            tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
            alpha_H=alpha_H, q_H_decoded=q_H, L_H_exog=L_H_exog, lambda_V=lambda_V,
        )
        return econ, eta_strength, eps_strength, pi_H


# ============================================================================
# OBJECTIVE & VIABILITY
# ============================================================================

PI_H_VIABILITY_GRID = (0.10, 0.25, 0.50, 0.75, 0.90)
PI_H_VIABILITY_THRESHOLD = 4
DEGENERACY_RATIO_MIN = 1e-3


def viability_check(econ: Economy, eta: float, eps: float) -> tuple[bool, dict]:
    qH_min, qH_max = float(econ.q_H_decoded.min()), float(econ.q_H_decoded.max())
    if qH_max <= 0:
        return False, {"reason": "q_zero"}
    if qH_min / qH_max < DEGENERACY_RATIO_MIN:
        return False, {"reason": "ghost_qH"}
    AVH_row_sums = econ.A_VH.sum(axis=1)
    if AVH_row_sums.min() < DEGENERACY_RATIO_MIN * AVH_row_sums.max():
        return False, {"reason": "ghost_AVH"}

    n_converged = 0
    chi_at_grid = []
    for pi_H_g in PI_H_VIABILITY_GRID:
        sol = solve_canonical(econ, eta, eps, pi_H_g)
        if sol is not None and sol['Sigma_V'] > 0 and sol['Sigma_H'] > 0 \
                and sol['r_V'] > 1e-6 and sol['r_H'] > 1e-6 \
                and 0.001 < sol['chi'] < 0.999:
            n_converged += 1
            chi_at_grid.append(sol['chi'])
    if n_converged < PI_H_VIABILITY_THRESHOLD:
        return False, {"reason": "pi_H_needle", "n_converged": n_converged}
    return True, {"n_converged": n_converged, "chi_at_grid": chi_at_grid}


def evaluate(theta: np.ndarray, encoding: Encoding,
             return_details: bool = False):
    decoded = encoding.decode(theta)
    if decoded is None:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded
    if encoding.scenario == 'A':
        eta_s, eps_s = 0.0, 0.0

    ok, info = viability_check(econ, eta_s, eps_s)
    if not ok:
        return PENALTY if not return_details else {"obj": PENALTY, **info}

    sol0 = solve_canonical(econ, eta_s, eps_s, pi_H)
    if sol0 is None:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "baseline_failed"}
    if sol0['Sigma_V'] <= 1e-9 or sol0['Sigma_H'] <= 1e-9:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "Sigma_nonpositive"}
    chi0 = sol0['chi']
    if chi0 <= 0.001 or chi0 >= 0.999:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "chi_degenerate"}

    dchi, sol_p, sol_m = compute_dchi_dpi(econ, eta_s, eps_s, pi_H, h=1e-3, x_warm=sol0['x'])
    if dchi is None or not np.isfinite(dchi):
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "dchi_failed"}

    if return_details:
        return {
            "obj": float(dchi),
            "chi0": chi0, "r_V": sol0['r_V'], "r_H": sol0['r_H'],
            "Sigma_V": sol0['Sigma_V'], "Sigma_H": sol0['Sigma_H'],
            "pi_H": pi_H, "eta": eta_s, "eps": eps_s,
            "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real),
            "lambda_V": econ.lambda_V, "alpha_H": econ.alpha_H,
            "n_V": encoding.n_V, "n_H": encoding.n_H, "scenario": encoding.scenario,
            "residual_inf": sol0['residual_inf'],
        }
    return float(dchi)


def reverify(theta: np.ndarray, encoding: Encoding,
             h_list=(1e-2, 1e-3, 1e-4, 1e-5)) -> dict:
    decoded = encoding.decode(theta)
    if decoded is None:
        return {"verified": False, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded
    if encoding.scenario == 'A':
        eta_s, eps_s = 0.0, 0.0

    sol0 = solve_canonical(econ, eta_s, eps_s, pi_H)
    if sol0 is None:
        return {"verified": False, "reason": "baseline_failed"}

    dchi_by_h = {}
    for h in h_list:
        dchi, _, _ = compute_dchi_dpi(econ, eta_s, eps_s, pi_H, h=h, x_warm=sol0['x'])
        dchi_by_h[h] = float(dchi) if (dchi is not None and np.isfinite(dchi)) else None

    valid = [v for v in dchi_by_h.values() if v is not None]
    if not valid:
        return {"verified": False, "reason": "all_h_failed"}
    sign_consistent = all(v < 0 for v in valid) or all(v > 0 for v in valid)
    min_abs = min(abs(v) for v in valid)
    sigma_ratio = sol0['Sigma_V'] / sol0['Sigma_H']
    margin_ok = (sol0['r_V'] > 0.005 and sol0['r_H'] > 0.005 and sigma_ratio > 0.005
                 and 0.005 < sol0['chi'] < 0.995)
    viab_ok, viab_info = viability_check(econ, eta_s, eps_s)
    return {
        "verified": sign_consistent and margin_ok and viab_ok,
        "dchi_by_h": dchi_by_h,
        "sign_consistent": sign_consistent, "margin_ok": margin_ok,
        "viability_ok": viab_ok, "viability_info": viab_info,
        "min_abs_dchi": min_abs, "sample_dchi": valid[0],
        "all_negative": all(v < 0 for v in valid),
        "r_V": sol0['r_V'], "r_H": sol0['r_H'],
        "Sigma_V": sol0['Sigma_V'], "Sigma_H": sol0['Sigma_H'], "chi0": sol0['chi'],
        "pi_H": pi_H, "eta": eta_s, "eps": eps_s,
        "residual_inf": sol0['residual_inf'],
    }


# ============================================================================
# INITIALIZERS (inherited from adversarial_search.py)
# ============================================================================

def _logit(p: float) -> float:
    p = max(min(p, 0.999), 0.001)
    return float(np.log(p / (1 - p)))


def _set_logit(theta: np.ndarray, idx: int, p_target: float):
    p = max(min(p_target, 0.99), 0.01)
    theta[idx] = np.log(p / (1 - p))


def init_random(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    theta = rng.normal(0, 0.3, encoding.dim)
    o = encoding.offsets()
    _set_logit(theta, o['rho_VV'], 0.5)
    _set_logit(theta, o['rho_HH'], 0.4)
    _set_logit(theta, o['lambda_V'], 0.2)
    _set_logit(theta, o['alpha_H'], 0.4)
    _set_logit(theta, o['pi_H'], 0.3)
    _set_logit(theta, o['a_vh_max'], 0.3)
    _set_logit(theta, o['a_hv_max'], 0.4)
    return theta


def init_concentrated_basket(encoding: Encoding, rng: np.random.Generator,
                              col_idx: int = 0) -> np.ndarray:
    nV, nH = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    j_target = col_idx % nV
    h_target = col_idx % nH
    AHV_block = theta[o['tilde_A_HV']:o['tilde_A_HV'] + nH*nV].reshape(nH, nV)
    AHV_block[:, j_target] += 1.5
    theta[o['tilde_A_HV']:o['tilde_A_HV'] + nH*nV] = AHV_block.flatten()
    theta[o['b_min'] + h_target] += 2.0
    theta[o['eta_compose'] + h_target] += 2.0
    return theta


def init_quasi_imprimitive(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    nV, _ = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    if nV >= 2:
        AVV_target = np.zeros((nV, nV))
        for k in range(nV):
            AVV_target[k, (k + 1) % nV] = 0.5
        AVV_target += rng.uniform(0.005, 0.05, (nV, nV))
        x = np.maximum(AVV_target - 0.01, 1e-3)
        theta_target = np.log(np.exp(x) - 1.0 + 1e-12)
        theta[o['A_VV']:o['A_VV'] + nV*nV] = theta_target.flatten()
    return theta


def init_high_chi0(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    nV, nH = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    theta[o['l_H']:o['l_H'] + nH] -= 1.0
    _set_logit(theta, o['rho_VV'], (0.75 - 0.30) / 0.65)
    _set_logit(theta, o['lambda_V'], (2.5 - 1.05) / 2.5)
    _set_logit(theta, o['alpha_H'], (0.15 - 0.02) / 0.20)
    _set_logit(theta, o['pi_H'], (0.30 - 0.02) / 0.96)
    _set_logit(theta, o['a_vh_max'], (1.0 - 0.10) / 1.4)
    return theta


def init_low_chi0(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    nV, nH = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    theta[o['l_H']:o['l_H'] + nH] += 0.8
    _set_logit(theta, o['rho_VV'], (0.85 - 0.30) / 0.65)
    _set_logit(theta, o['lambda_V'], (1.20 - 1.05) / 2.5)
    _set_logit(theta, o['alpha_H'], (0.15 - 0.02) / 0.20)
    _set_logit(theta, o['pi_H'], (0.10 - 0.02) / 0.96)
    _set_logit(theta, o['a_vh_max'], (0.40 - 0.10) / 1.4)
    return theta


def init_near_imprimitive(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    return init_quasi_imprimitive(encoding, rng)


INIT_FUNCS = {
    'random': init_random,
    'concentrated_basket': init_concentrated_basket,
    'low_chi0': init_low_chi0,
    'high_chi0': init_high_chi0,
    'near_imprimitive': init_near_imprimitive,
}


# ============================================================================
# SEARCH ENGINE
# ============================================================================

def derive_seed(*parts) -> int:
    s = "|".join(str(p) for p in parts)
    return int(hashlib.md5(s.encode()).hexdigest()[:8], 16)


def run_cma(encoding: Encoding, x0: np.ndarray, seed: int,
            sigma0: float = 0.5, popsize: int | None = None,
            max_evals: int = 1500) -> dict:
    try:
        import cma
    except ImportError:
        raise RuntimeError("cma package required")
    if popsize is None:
        popsize = 4 + int(3 * np.log(encoding.dim))
    opts = {
        'seed': seed, 'verbose': -9, 'maxfevals': max_evals,
        'popsize': popsize, 'tolfun': 1e-9, 'tolx': 1e-9,
    }
    es = cma.CMAEvolutionStrategy(x0, sigma0, opts)
    trajectory = []
    n_evals = 0
    best_obj = np.inf
    best_theta = x0.copy()
    while not es.stop() and n_evals < max_evals:
        sols = es.ask()
        objs = [evaluate(s, encoding) for s in sols]
        es.tell(sols, objs)
        n_evals += len(sols)
        for s, o in zip(sols, objs):
            if o < best_obj:
                best_obj = o
                best_theta = s.copy()
            trajectory.append({"n_evals": n_evals, "best_obj": float(best_obj), "obj": float(o)})
    return {
        "best_theta": best_theta, "best_obj": float(best_obj),
        "n_evals": n_evals, "trajectory": trajectory, "algo": "CMA-ES",
    }


def search_scenario(scenario: str, n_V: int, n_H: int,
                    init_strategies: list[str],
                    n_restarts_per_strategy: int = 2,
                    max_evals_per_run: int = 1000,
                    base_seed: int = 0,
                    log_fn=print) -> dict:
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    log_fn(f"\n[{scenario} | n={n_V},{n_H} | dim={encoding.dim}] strategies={init_strategies} "
           f"restarts={n_restarts_per_strategy} max_evals={max_evals_per_run}")

    runs = []
    global_best_obj = np.inf
    global_best_theta = None
    global_best_meta = None
    counterexample_found = False

    for strat in init_strategies:
        if strat not in INIT_FUNCS:
            log_fn(f"  Unknown strategy: {strat}; skip")
            continue
        init_fn = INIT_FUNCS[strat]
        for r in range(n_restarts_per_strategy):
            seed = derive_seed(scenario, n_V, n_H, strat, r, base_seed)
            rng = np.random.default_rng(seed)
            x0 = init_fn(encoding, rng)
            t0 = time.time()
            result = run_cma(encoding, x0, seed=seed, max_evals=max_evals_per_run)
            dt = time.time() - t0
            best_obj = result['best_obj']
            log_fn(f"  [{strat} r{r}] best={best_obj:+.6f} n_evals={result['n_evals']} "
                   f"time={dt:.1f}s")
            if best_obj < global_best_obj and best_obj < PENALTY * 0.99:
                global_best_obj = best_obj
                global_best_theta = result['best_theta'].copy()
                global_best_meta = {"strategy": strat, "restart": r, "seed": seed}
            runs.append({
                "scenario": scenario, "n_V": n_V, "n_H": n_H,
                "strategy": strat, "restart": r, "seed": seed,
                "best_obj": float(best_obj), "n_evals": result['n_evals'],
                "elapsed_s": dt,
                "trajectory": result['trajectory'][-50:] if len(result['trajectory']) > 50 else result['trajectory'],
            })
            if best_obj < -1e-6:
                rev = reverify(result['best_theta'], encoding)
                if rev.get('verified') and rev.get('all_negative'):
                    log_fn(f"  *** COUNTEREXAMPLE CANDIDATE confirmed by reverify ***")
                    log_fn(f"      dchi_by_h: {rev['dchi_by_h']}")
                    log_fn(f"      r_V={rev['r_V']:.4f} r_H={rev['r_H']:.4f} "
                           f"chi0={rev['chi0']:.4f} pi_H={rev['pi_H']:.4f}")
                    counterexample_found = True
                    return {
                        "scenario": scenario, "n_V": n_V, "n_H": n_H,
                        "runs": runs, "global_best_obj": global_best_obj,
                        "global_best_theta": global_best_theta.tolist() if global_best_theta is not None else None,
                        "global_best_meta": global_best_meta,
                        "counterexample_found": True,
                        "counterexample_reverify": rev,
                        "stopped_early": True,
                    }
                else:
                    log_fn(f"  candidate REJECTED by reverify: verified={rev.get('verified')} "
                           f"reason={rev.get('reason','-')}")

    return {
        "scenario": scenario, "n_V": n_V, "n_H": n_H,
        "runs": runs, "global_best_obj": float(global_best_obj),
        "global_best_theta": global_best_theta.tolist() if global_best_theta is not None else None,
        "global_best_meta": global_best_meta,
        "counterexample_found": False, "stopped_early": False,
    }


# ============================================================================
# CLI MAIN
# ============================================================================

def smoke_test(out_dir: Path, log_fn=print):
    """Sanity: 100 random thetas, count viable + check JSON primitives."""
    log_fn("=== SMOKE TEST: viability rate of canonical solver ===")
    encoding = Encoding(n_V=2, n_H=2, scenario='C')
    rng = np.random.default_rng(42)
    n_decoded_ok = 0
    n_viable = 0
    n_baseline_ok = 0
    n_dchi_ok = 0
    chi_samples = []
    dchi_samples = []
    for _ in range(100):
        theta = rng.normal(0, 0.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        n_decoded_ok += 1
        econ, eta_s, eps_s, pi_H = decoded
        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue
        n_viable += 1
        sol0 = solve_canonical(econ, eta_s, eps_s, pi_H)
        if sol0 is None:
            continue
        n_baseline_ok += 1
        chi_samples.append(sol0['chi'])
        dchi, _, _ = compute_dchi_dpi(econ, eta_s, eps_s, pi_H, x_warm=sol0['x'])
        if dchi is None or not np.isfinite(dchi):
            continue
        n_dchi_ok += 1
        dchi_samples.append(dchi)
    log_fn(f"  decoded_ok: {n_decoded_ok}/100")
    log_fn(f"  viable:     {n_viable}/100")
    log_fn(f"  baseline:   {n_baseline_ok}/100")
    log_fn(f"  dchi_ok:    {n_dchi_ok}/100")
    if chi_samples:
        log_fn(f"  chi: min={min(chi_samples):.4f} median={np.median(chi_samples):.4f} max={max(chi_samples):.4f}")
    if dchi_samples:
        arr = np.array(dchi_samples)
        log_fn(f"  dchi: min={arr.min():+.6f} median={float(np.median(arr)):+.6f} max={arr.max():+.6f} "
               f"frac_neg={float((arr<0).mean()):.2%}")

    # JSON primitive sanity
    try:
        json_path = HERE / "near_miss_C_2x2.json"
        if json_path.exists():
            with open(json_path) as f:
                data = json.load(f)
            A_VV = np.array(data['A_VV']); A_HH = np.array(data['A_HH'])
            A_VH = np.array(data['A_VH']); tilde_A_HV = np.array(data['tilde_A_HV'])
            tilde_l_V = np.array(data['tilde_l_V']); l_H = np.array(data['l_H'])
            b_min = np.array(data['b_min']); eta_compose = np.array(data['eta_compose'])
            q_H = np.array(data['q_H'])
            alpha_H = data['alpha_H']
            econ = Economy(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                           tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min,
                           eta_compose=eta_compose, alpha_H=alpha_H,
                           q_H_decoded=q_H, L_H_exog=float(l_H @ q_H),
                           lambda_V=data['lambda_V'])
            log_fn("\n  --- JSON primitive sanity check ---")
            for pi_H in [0.50, 0.97, 0.99]:
                sol = solve_canonical(econ, eta=0.0, eps=data['eps'], pi_H=pi_H)
                if sol is None:
                    log_fn(f"    pi_H={pi_H:.2f}: solve FAILED")
                    continue
                dchi, _, _ = compute_dchi_dpi(econ, eta=0.0, eps=data['eps'], pi_H=pi_H,
                                              x_warm=sol['x'])
                log_fn(f"    pi_H={pi_H:.2f}: chi={sol['chi']:.6f} "
                       f"r_V={sol['r_V']:.4f} r_H={sol['r_H']:.4f} "
                       f"dchi/dpi={dchi if dchi is None else f'{dchi:+.6f}'} "
                       f"res={sol['residual_inf']:.2e}")
    except Exception as e:
        log_fn(f"  JSON sanity skipped: {e}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", default="full",
                        choices=["smoke", "quick", "full"])
    parser.add_argument("--out_dir", default=str(HERE / "canonical_run"))
    parser.add_argument("--max_evals", type=int, default=1000)
    parser.add_argument("--restarts", type=int, default=2)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "canonical_run.log"
    log_f = open(log_path, "w")
    def log(msg=""):
        print(msg)
        log_f.write(str(msg) + "\n")
        log_f.flush()

    if args.mode == "smoke":
        smoke_test(out_dir, log_fn=log)
        log_f.close()
        return

    log("=== CANONICAL ADVERSARIAL SEARCH (F1-F5 Convention B) ===")
    smoke_test(out_dir, log_fn=log)

    if args.mode == "quick":
        scenarios = ['C']
        dims = [(2, 2)]
        strategies = ['random', 'concentrated_basket']
        restarts = 1
        max_evals = args.max_evals
    else:
        # Focused full: scenarios C and D (eps perturbs F1) first; then A, B
        scenarios = ['C', 'D', 'A', 'B']
        dims = [(2, 2)]
        strategies = ['random', 'concentrated_basket', 'low_chi0', 'high_chi0', 'near_imprimitive']
        restarts = args.restarts
        max_evals = args.max_evals

    all_results = []
    extreme_economies = []
    search_traj_rows = []
    counterexample_global = False

    for scenario in scenarios:
        for n_V, n_H in dims:
            res = search_scenario(scenario, n_V, n_H, strategies,
                                  n_restarts_per_strategy=restarts,
                                  max_evals_per_run=max_evals,
                                  log_fn=log)
            all_results.append(res)
            if res['counterexample_found']:
                counterexample_global = True
                # Save canonical counterexample
                encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
                theta_ce = np.array(res['global_best_theta'])
                decoded = encoding.decode(theta_ce)
                if decoded is not None:
                    econ, eta_s, eps_s, pi_H = decoded
                    sol = solve_canonical(econ, eta_s, eps_s, pi_H)
                    rev = res.get('counterexample_reverify', {})
                    payload = {
                        "scenario": scenario, "n_V": n_V, "n_H": n_H,
                        "A_VV": econ.A_VV.tolist(), "A_HH": econ.A_HH.tolist(),
                        "A_VH": econ.A_VH.tolist(), "tilde_A_HV": econ.tilde_A_HV.tolist(),
                        "tilde_l_V": econ.tilde_l_V.tolist(), "l_H": econ.l_H.tolist(),
                        "b_min": econ.b_min.tolist(), "eta_compose": econ.eta_compose.tolist(),
                        "q_H_decoded": econ.q_H_decoded.tolist(), "L_H_exog": econ.L_H_exog,
                        "alpha_H": econ.alpha_H, "lambda_V": econ.lambda_V,
                        "pi_H": pi_H, "eta": eta_s, "eps": eps_s,
                        "best_obj": res['global_best_obj'],
                        "reverify": {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                                     for k, v in rev.items()
                                     if not isinstance(v, np.ndarray)},
                    }
                    with open(out_dir / f"counterexample_canonical_{n_V}x{n_H}.json", "w") as f:
                        json.dump(payload, f, indent=2, default=str)

            encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
            if res['global_best_theta'] is not None:
                theta_best = np.array(res['global_best_theta'])
                det = evaluate(theta_best, encoding, return_details=True)
                if isinstance(det, dict):
                    rev = reverify(theta_best, encoding)
                    extreme_economies.append({
                        **{k: v for k, v in det.items() if not isinstance(v, (list, tuple, np.ndarray))},
                        "min_abs_dchi_reverify": rev.get('min_abs_dchi'),
                        "verified_reverify": rev.get('verified'),
                        "all_negative_reverify": rev.get('all_negative', False),
                        "init_strategy": res['global_best_meta']['strategy'] if res['global_best_meta'] else "",
                        "restart": res['global_best_meta']['restart'] if res['global_best_meta'] else "",
                    })
            for run in res['runs']:
                for tr in run['trajectory']:
                    search_traj_rows.append({
                        "scenario": run['scenario'], "n_V": run['n_V'], "n_H": run['n_H'],
                        "strategy": run['strategy'], "restart": run['restart'],
                        "seed": run['seed'], "n_evals": tr['n_evals'],
                        "best_obj": tr['best_obj'], "obj": tr['obj'],
                    })

            if counterexample_global:
                log("\n*** STOPPING: counterexample found and verified ***")
                break
        if counterexample_global:
            break

    # Outputs
    extreme_csv = out_dir / "extreme_economies_canonical.csv"
    with extreme_csv.open("w", newline="") as f:
        if extreme_economies:
            keys = sorted({k for r in extreme_economies for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in extreme_economies:
                w.writerow({k: row.get(k, "") for k in keys})
    log(f"\nWrote {extreme_csv}")

    traj_csv = out_dir / "search_trajectory_canonical.csv"
    with traj_csv.open("w", newline="") as f:
        if search_traj_rows:
            keys = ["scenario", "n_V", "n_H", "strategy", "restart", "seed",
                    "n_evals", "best_obj", "obj"]
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in search_traj_rows:
                w.writerow(row)
    log(f"Wrote {traj_csv}")

    summary = {
        "scenarios": scenarios, "dims": dims, "strategies": strategies,
        "restarts": restarts, "max_evals": max_evals,
        "counterexample_found_anywhere": counterexample_global,
        "by_run": [{
            "scenario": r['scenario'], "n_V": r['n_V'], "n_H": r['n_H'],
            "global_best_obj": r['global_best_obj'],
            "counterexample_found": r['counterexample_found'],
            "global_best_meta": r['global_best_meta'],
        } for r in all_results],
    }
    with (out_dir / "summary_canonical.json").open("w") as f:
        json.dump(summary, f, indent=2, default=str)
    log(f"Summary saved to {out_dir / 'summary_canonical.json'}")

    log("\n=== HEADLINE: ===")
    for r in all_results:
        log(f"  [{r['scenario']} n={r['n_V']},{r['n_H']}] best={r['global_best_obj']:+.6f} "
            f"counterex={r['counterexample_found']}")
    log_f.close()


if __name__ == "__main__":
    main()
