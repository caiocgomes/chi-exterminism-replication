r"""
Adversarial search for counterexamples to Q8: \partial chi / \partial pi_H > 0.
--- CORRECTED VERSION ---

Fixes applied (2026-05-03, per spectral-results-report.md):

1. **F1 convention (root cause of -2.31 artifact):** Removed extra (1+r_V) factor
   from RHS of the V-price equation (line 130 of original). The paper's F1-AHV
   reads p_V (I - (1+r_V) A_VV) = eps * p_H * tilde_A_HV + eta * tilde_l_V, but
   the original had p_V (I - (1+r_V) A_VV) = (1+r_V) * (eps * p_H * tilde_A_HV
   + eta * tilde_l_V). The extra factor gave ~3.3x larger RHS in the JSON's regime.

2. **F4 normalization (e^T p_V = 1):** Replaced lambda_V-based target_norm with
   target_norm = 1.0 per appendix F4-AHV. The original used
   target_norm = lambda_V (a separate monopoly axiom), scaling all V prices by
   lambda_V and introducing inconsistency with the published system.

3. **r_V bracket saturation:** Original code returned saturated boundary values
   when f(r_V) had no zero in [0, r_V_min*0.999]. Now returns None (failure),
   matching the paper's system where r_V is determined endogenously.

Verification: `python adversarial_search_corrected.py --verify` runs the
corrected solver on the near_miss_C_2x2.json primitives and compares chi,
dchi/dpi_H, r_V, r_H against the spectral-results-report values (chi ~ 0.001,
dchi/dpi_H ~ +0.00026, r_V ~ 2.33, r_H ~ 1.78).

Solver structure unchanged: bisection-based, Convention A (q_H exogenous).
For Convention B (q_H endogenous via F5-F6), see adversarial_search_canonical.py.

Original docstring below:
---

Estrategia: codificar primitivos (A_VV, A_HH, A_VH, tilde A_HV, tilde l_V, l_H,
b_min, eta_compose, q_H, lambda_V, alpha_H, pi_H, eta_strength, eps_strength)
como vetor flat e usar CMA-ES para minimizar dchi/dpi_H.

Solver canonico herdado de:
- /Users/cgomes/Documents/Ideias/marx-automacao-exterminismo/outputs/.drafts/q8-perturbation/q8_perturbation_numerical.py
- /Users/cgomes/Documents/Ideias/marx-automacao-exterminismo/outputs/.drafts/Ahv-perturbation/Ahv_perturbation_numerical.py

Bug fixes preservados:
- Sigma_V subtrai pagamentos (eta * tilde_l_V @ q_V + eps * p_H @ tilde_A_HV @ q_V)
- q_V balanceado materialmente: q_V = (I - A_VV)^{-1} A_VH q_H

Cenarios:
- A: l_V = 0, A_HV = 0  (base)
- B: l_V = eta * tilde_l_V, A_HV = 0 (perturbacao salarial)
- C: l_V = 0, A_HV = eps * tilde_A_HV (perturbacao material)
- D: l_V = eta * tilde_l_V, A_HV = eps * tilde_A_HV (dupla)

Quality gates:
- penalty finita +1e6 quando solver falha ou constraints violados
- pi_H no espaco de busca
- determinismo via CMAOptions['seed'] e numpy.random.seed
- inicializacao por mecanismos plausiveis (cesta concentrada, autovalores quase-degenerados, etc.)
- re-verification harness com h variavel para confirmar contraexemplos
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
import time
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Callable

import numpy as np


HERE = Path(__file__).resolve().parent
RNG_SEED_GLOBAL = 0
np.random.seed(RNG_SEED_GLOBAL)

PENALTY = 1e6  # finite penalty for invalid evaluations


# ============================================================================
# CANONICAL SOLVER (herdado e consolidado dos solvers anteriores)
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
    q_H: np.ndarray
    q_V: np.ndarray
    lambda_V: float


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


def is_primitive(A: np.ndarray, max_k: int | None = None) -> bool:
    """Primitividade: existe k tal que A^k > 0."""
    n = A.shape[0]
    if (A < 0).any():
        return False
    if max_k is None:
        max_k = (n - 1) ** 2 + 1  # Wielandt bound
    M = np.eye(n)
    for _ in range(max_k):
        M = M @ A
        if (M > 1e-15).all():
            return True
    return False


def solve_V_prices_given_pH(
    A_VV: np.ndarray,
    lambda_V: float,
    eta: float,
    tilde_l_V: np.ndarray,
    eps: float,
    p_H: np.ndarray,
    tilde_A_HV: np.ndarray,
) -> tuple[np.ndarray | None, float | None]:
    n_V = A_VV.shape[0]
    rho_VV, p_V_pf = perron_left(A_VV)
    if rho_VV <= 0 or rho_VV >= 1:
        return None, None
    r_V_min = 1.0 / rho_VV - 1.0

    # FIX (F4): target_norm = 1.0 (e^T p_V = 1 per appendix F4-AHV),
    # removing lambda_V markup that is a separate monopoly axiom.
    target_norm = 1.0

    rhs_pert = eta * tilde_l_V + eps * (p_H @ tilde_A_HV)

    if eta == 0.0 and eps == 0.0:
        # At eps=eta=0: F1 reduces to Perron-Frobenius, p_V = PF eigenvector.
        # F4: sum(p_V) = 1, so return PF vector directly (sum-normalized by perron_left).
        return p_V_pf, r_V_min

    def p_V_of_r(r_V: float) -> np.ndarray | None:
        M = np.eye(n_V) - (1.0 + r_V) * A_VV
        # FIX (F1): No (1+r_V) factor on RHS — appendix-consistent.
        # Paper F1-AHV: p_V (I - (1+r_V)A_VV) = eps * p_H * tilde_A_HV + eta * tilde_l_V
        rhs = rhs_pert
        try:
            p_V = np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None
        if (p_V < -1e-9).any():
            return None
        return p_V

    def f(r_V: float) -> float:
        p_V = p_V_of_r(r_V)
        if p_V is None:
            return np.nan
        return float(np.sum(p_V)) - target_norm

    # FIX (r_V bracket): Use proper bracket. With corrected F1, f(r_V) -> +inf
    # as r_V -> r_V_min (p_V blows up near singularity). If f(0) < 0, there is a
    # unique root in (0, r_V_min). Treat outside-bracket cases as failures (was
    # returning saturated boundary values).
    lo, hi = 0.0, r_V_min * 0.9999
    f_lo = f(lo)
    f_hi = f(hi)
    if np.isnan(f_lo) or np.isnan(f_hi):
        return None, None
    if f_lo > 0 or f_hi < 0:
        return None, None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f_mid = f(mid)
        if np.isnan(f_mid):
            return None, None
        if abs(f_mid) < 1e-10 * max(target_norm, 1e-9):
            lo = hi = mid
            break
        if f_mid < 0:
            lo = mid
        else:
            hi = mid
    r_V = 0.5 * (lo + hi)
    return p_V_of_r(r_V), r_V


def solve_H_prices(
    A_HH: np.ndarray,
    p_V_AVH: np.ndarray,
    l_H: np.ndarray,
    b_H: np.ndarray,
) -> tuple[np.ndarray | None, float | None]:
    n_H = A_HH.shape[0]
    rho_HH = float(np.max(np.abs(np.linalg.eigvals(A_HH))).real)
    if rho_HH <= 0 or rho_HH >= 1:
        return None, None
    r_max_tech = 1.0 / rho_HH - 1.0

    def p_H_of_r(r_H: float) -> np.ndarray | None:
        M = np.eye(n_H) - (1.0 + r_H) * A_HH
        rhs = p_V_AVH + l_H
        try:
            return np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None

    def f(r_H: float) -> float:
        p_H = p_H_of_r(r_H)
        if p_H is None or (p_H < 0).any():
            return np.nan
        return float(p_H @ b_H) - 1.0

    lo, hi = 1e-6, r_max_tech * 0.999
    f_lo, f_hi = f(lo), f(hi)
    if np.isnan(f_lo) or np.isnan(f_hi):
        return None, None
    if f_lo > 0:
        return None, None
    if f_hi < 0:
        return None, None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f_mid = f(mid)
        if np.isnan(f_mid):
            return None, None
        if abs(f_mid) < 1e-12:
            lo = hi = mid
            break
        if f_mid < 0:
            lo = mid
        else:
            hi = mid
    r_H = 0.5 * (lo + hi)
    return p_H_of_r(r_H), r_H


def solve_full(
    econ: Economy,
    eta: float,
    eps: float,
    pi_H: float,
    max_outer: int = 60,
    max_inner: int = 40,
    tol: float = 1e-10,
) -> dict | None:
    n_H = econ.A_HH.shape[0]
    L_H = float(econ.l_H @ econ.q_H)
    if L_H <= 0:
        return None

    p_H = np.ones(n_H)
    p_V, r_V, r_H = None, None, None
    b_H = econ.b_min.copy()

    for outer in range(max_outer):
        p_V_new, r_V_new = solve_V_prices_given_pH(
            econ.A_VV, econ.lambda_V, eta, econ.tilde_l_V, eps, p_H, econ.tilde_A_HV,
        )
        if p_V_new is None:
            return None

        p_V_AVH = p_V_new @ econ.A_VH
        p_H_new, r_H_new = None, None
        b_H_loc = b_H.copy()
        for inner in range(max_inner):
            p_H_try, r_H_try = solve_H_prices(econ.A_HH, p_V_AVH, econ.l_H, b_H_loc)
            if p_H_try is None:
                return None
            Sigma_H_try = (r_H_try / (1.0 + r_H_try)) * float(p_H_try @ econ.q_H)
            b_H_next = (
                econ.b_min
                + pi_H * econ.alpha_H * (Sigma_H_try / max(L_H, 1e-12)) * econ.eta_compose
            )
            db = float(np.linalg.norm(b_H_next - b_H_loc))
            b_H_loc = b_H_next
            p_H_new = p_H_try
            r_H_new = r_H_try
            if db < tol:
                break

        dp_V = np.linalg.norm(p_V_new - p_V) if p_V is not None else np.inf
        dp_H = np.linalg.norm(p_H_new - p_H) if p_H is not None else np.inf
        p_V = p_V_new
        p_H = p_H_new
        r_V = r_V_new
        r_H = r_H_new
        b_H = b_H_loc
        if dp_V < tol and dp_H < tol:
            break

    if p_V is None or p_H is None or r_V is None or r_H is None:
        return None

    revenue_V = float(p_V @ econ.A_VH @ econ.q_H)
    wage_V = eta * float(econ.tilde_l_V @ econ.q_V)
    cost_V_from_H = eps * float(p_H @ econ.tilde_A_HV @ econ.q_V)
    Sigma_V = revenue_V - wage_V - cost_V_from_H
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ econ.q_H)
    if not np.isfinite(Sigma_V) or not np.isfinite(Sigma_H):
        return None
    if Sigma_V + Sigma_H <= 0:
        return None
    chi = Sigma_V / (Sigma_V + Sigma_H)
    if not np.isfinite(chi):
        return None

    return {
        "p_V": p_V, "p_H": p_H, "r_V": r_V, "r_H": r_H,
        "Sigma_V": Sigma_V, "Sigma_H": Sigma_H, "L_H": L_H, "chi": chi,
        "b_H": b_H, "revenue_V": revenue_V,
        "wage_V": wage_V, "cost_V_from_H": cost_V_from_H,
    }


def compute_dchi_dpi(
    econ: Economy, eta: float, eps: float, pi_H: float, h: float = 1e-4,
    max_outer: int = 60, max_inner: int = 40, tol: float = 1e-10,
) -> tuple[float | None, dict | None, dict | None]:
    if pi_H - h < 1e-9 or pi_H + h > 1 - 1e-9:
        h = max(min(h, pi_H, 1.0 - pi_H) * 0.5, 1e-9)
        if h < 1e-9:
            return None, None, None
    sol_p = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H + h,
                       max_outer=max_outer, max_inner=max_inner, tol=tol)
    sol_m = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H - h,
                       max_outer=max_outer, max_inner=max_inner, tol=tol)
    if sol_p is None or sol_m is None:
        return None, sol_p, sol_m
    return (sol_p["chi"] - sol_m["chi"]) / (2.0 * h), sol_p, sol_m


# ============================================================================
# ENCODING: theta -> Economy
# ============================================================================

def softplus(x: np.ndarray) -> np.ndarray:
    """positive-valued, smooth."""
    return np.log1p(np.exp(np.clip(x, -50, 50)))


def sigmoid(x: float | np.ndarray) -> float | np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -50, 50)))


@dataclass
class Encoding:
    """Define o layout flat de theta para um par (n_V, n_H) e cenario."""
    n_V: int
    n_H: int
    scenario: str  # 'A', 'B', 'C', 'D'

    @property
    def dim(self) -> int:
        # Layout (em ordem):
        # A_VV (n_V*n_V), A_HH (n_H*n_H), A_VH_raw (n_V*n_H), tilde_A_HV_raw (n_H*n_V),
        # tilde_l_V (n_V), l_H (n_H), b_min (n_H), eta_compose (n_H), q_H (n_H),
        # rho_VV_logit (1), rho_HH_logit (1), lambda_V_logit (1),
        # alpha_H_logit (1), pi_H_logit (1), a_vh_max_logit (1), a_hv_max_logit (1)
        # + eta_strength (1) se B/D
        # + eps_strength (1) se C/D
        nV, nH = self.n_V, self.n_H
        d = nV*nV + nH*nH + nV*nH + nH*nV + nV + nH + nH + nH + nH + 7
        if self.scenario in ('B', 'D'):
            d += 1
        if self.scenario in ('C', 'D'):
            d += 1
        return d

    def offsets(self) -> dict:
        """Retorna offsets (start indices) de cada bloco em theta."""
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

    def decode(self, theta: np.ndarray) -> tuple[Economy, float, float, float] | None:
        """Decodifica theta para (Economy, eta, eps, pi_H). Retorna None em casos degenerados.

        Bounds calibrados para o regime de economias viaveis (segue distribuicao do
        random_economy original do solver q8_perturbation_numerical / Ahv).
        """
        nV, nH = self.n_V, self.n_H
        i = 0

        # A_VV_raw: rescala posterior para rho. Magnitude relativa.
        A_VV_raw = softplus(theta[i:i + nV*nV]) + 0.01; A_VV_raw = A_VV_raw.reshape(nV, nV); i += nV*nV
        A_HH_raw = softplus(theta[i:i + nH*nH]) + 0.01; A_HH_raw = A_HH_raw.reshape(nH, nH); i += nH*nH
        # A_VH: scaling em [0, a_vh_max] via sigmoid (a_vh_max buscado tambem)
        A_VH_raw = sigmoid(theta[i:i + nV*nH]).reshape(nV, nH); i += nV*nH
        tilde_A_HV_raw = sigmoid(theta[i:i + nH*nV]).reshape(nH, nV); i += nH*nV
        tilde_l_V = 0.05 + 0.5 * sigmoid(theta[i:i + nV]); i += nV  # in [0.05, 0.55]
        l_H = 0.10 + 1.4 * sigmoid(theta[i:i + nH]); i += nH  # in [0.10, 1.50]
        b_min_raw = 0.01 + sigmoid(theta[i:i + nH]); i += nH
        eta_compose_raw = 0.5 + sigmoid(theta[i:i + nH]); i += nH
        q_H = 0.50 + 1.0 * sigmoid(theta[i:i + nH]); i += nH  # in [0.50, 1.50]

        rho_VV_target = 0.30 + 0.65 * float(sigmoid(theta[i])); i += 1  # in [0.30, 0.95]
        rho_HH_target = 0.20 + 0.50 * float(sigmoid(theta[i])); i += 1  # in [0.20, 0.70]
        lambda_V = 1.05 + 2.5 * float(sigmoid(theta[i])); i += 1        # in [1.05, 3.55]
        alpha_H = 0.02 + 0.20 * float(sigmoid(theta[i])); i += 1        # in [0.02, 0.22]
        pi_H = 0.02 + 0.96 * float(sigmoid(theta[i])); i += 1            # in [0.02, 0.98]
        a_vh_max = 0.10 + 1.4 * float(sigmoid(theta[i])); i += 1         # in [0.10, 1.50]
        a_hv_max = 0.10 + 0.4 * float(sigmoid(theta[i])); i += 1         # in [0.10, 0.50]
        # Re-scale A_VH and tilde_A_HV
        A_VH = A_VH_raw * a_vh_max
        tilde_A_HV = tilde_A_HV_raw * a_hv_max

        if self.scenario in ('B', 'D'):
            eta_strength = 0.20 * float(sigmoid(theta[i])); i += 1     # in [0, 0.20]
        else:
            eta_strength = 0.0
        if self.scenario in ('C', 'D'):
            eps_strength = 0.20 * float(sigmoid(theta[i])); i += 1     # in [0, 0.20]
        else:
            eps_strength = 0.0

        # Rescala A_VV para rho target
        try:
            rho_raw = float(np.max(np.abs(np.linalg.eigvals(A_VV_raw))).real)
        except np.linalg.LinAlgError:
            return None
        if rho_raw <= 1e-8:
            return None
        A_VV = A_VV_raw * (rho_VV_target / rho_raw)

        try:
            rho_HH_raw = float(np.max(np.abs(np.linalg.eigvals(A_HH_raw))).real)
        except np.linalg.LinAlgError:
            return None
        if rho_HH_raw <= 1e-8:
            return None
        A_HH = A_HH_raw * (rho_HH_target / rho_HH_raw)

        # b_min: small but positive; soma controlada (soma <= 0.5 para evitar saturar numerario)
        b_min = b_min_raw / (b_min_raw.sum() * 2.0)
        # eta_compose: media ~1
        eta_compose = eta_compose_raw / eta_compose_raw.sum() * nH

        # q_V balanceado materialmente
        try:
            q_V = np.linalg.solve(np.eye(nV) - A_VV, A_VH @ q_H)
        except np.linalg.LinAlgError:
            return None
        if (q_V <= 0).any() or not np.isfinite(q_V).all():
            return None

        econ = Economy(
            A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
            tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
            alpha_H=alpha_H, q_H=q_H, q_V=q_V, lambda_V=lambda_V,
        )
        return econ, eta_strength, eps_strength, pi_H


# ============================================================================
# OBJECTIVE FUNCTION (a minimizar = dchi/dpi_H)
# ============================================================================

PI_H_VIABILITY_GRID = (0.10, 0.25, 0.50, 0.75, 0.90)
PI_H_VIABILITY_THRESHOLD = 4  # min de 4/5 dos pontos do grid devem convergir
DEGENERACY_RATIO_MIN = 1e-3  # min(q)/max(q) > este valor, idem para sums


def viability_check(econ: Economy, eta: float, eps: float) -> tuple[bool, dict]:
    """
    Verifica que economia eh nao-degenerada em primitivos e que o equilibrio
    converge em uma faixa razoavel de pi_H. Antitode ao 'pi_H needle exploit'.
    """
    # 1. Degenerescencia em q_V, q_H, A_VH, tilde_A_HV
    qV_min, qV_max = float(econ.q_V.min()), float(econ.q_V.max())
    qH_min, qH_max = float(econ.q_H.min()), float(econ.q_H.max())
    if qV_max <= 0 or qH_max <= 0:
        return False, {"reason": "q_zero"}
    qV_ratio = qV_min / qV_max
    qH_ratio = qH_min / qH_max
    if qV_ratio < DEGENERACY_RATIO_MIN or qH_ratio < DEGENERACY_RATIO_MIN:
        return False, {"reason": "ghost_sector_q", "qV_ratio": qV_ratio, "qH_ratio": qH_ratio}
    # cada setor V vende algo a H (linhas A_VH)
    AVH_row_sums = econ.A_VH.sum(axis=1)
    if AVH_row_sums.min() < DEGENERACY_RATIO_MIN * AVH_row_sums.max():
        return False, {"reason": "ghost_sector_AVH"}

    # 2. Viabilidade em grid de pi_H
    n_converged = 0
    chi_at_grid = []
    for pi_H_g in PI_H_VIABILITY_GRID:
        sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H_g)
        if sol is not None and sol['Sigma_V'] > 0 and sol['Sigma_H'] > 0 \
                and sol['r_V'] > 1e-6 and sol['r_H'] > 1e-6 \
                and 0.001 < sol['chi'] < 0.999:
            n_converged += 1
            chi_at_grid.append(sol['chi'])
    if n_converged < PI_H_VIABILITY_THRESHOLD:
        return False, {"reason": "pi_H_needle", "n_converged": n_converged}
    return True, {"n_converged": n_converged, "chi_at_grid": chi_at_grid}


def evaluate(theta: np.ndarray, encoding: Encoding,
             return_details: bool = False) -> float | dict:
    """
    Retorna dchi/dpi_H, ou PENALTY se primitivos invalidos.
    Em scenario A, eta=eps=0; em B/C/D conforme decodificacao.

    Patches anti-pi_H-needle:
    - viability_check em grid {0.10, 0.25, 0.50, 0.75, 0.90}
    - rejeita ghost sectors (q ratios extremos)
    """
    decoded = encoding.decode(theta)
    if decoded is None:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded

    if encoding.scenario == 'A':
        eta_s, eps_s = 0.0, 0.0

    # NOVO: viability check (anti-needle)
    ok, info = viability_check(econ, eta_s, eps_s)
    if not ok:
        return PENALTY if not return_details else {"obj": PENALTY, **info}

    # Solver baseline em pi_H decodificado
    sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
    if sol0 is None:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "baseline_solver_failed"}
    if sol0['r_V'] is None or sol0['r_V'] <= 1e-6:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "r_V<=0"}
    if sol0['r_H'] is None or sol0['r_H'] <= 1e-6:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "r_H<=0"}
    if sol0['Sigma_V'] <= 1e-9:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "Sigma_V<=0"}
    if sol0['Sigma_H'] <= 1e-9:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "Sigma_H<=0"}
    chi0 = sol0['chi']
    if chi0 <= 0.001 or chi0 >= 0.999:
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "chi_degenerate"}

    dchi, sol_p, sol_m = compute_dchi_dpi(econ, eta=eta_s, eps=eps_s, pi_H=pi_H, h=1e-4)
    if dchi is None or not np.isfinite(dchi):
        return PENALTY if not return_details else {"obj": PENALTY, "reason": "dchi_failed"}

    if return_details:
        return {
            "obj": float(dchi),
            "chi0": chi0,
            "r_V": sol0['r_V'],
            "r_H": sol0['r_H'],
            "Sigma_V": sol0['Sigma_V'],
            "Sigma_H": sol0['Sigma_H'],
            "pi_H": pi_H,
            "eta": eta_s,
            "eps": eps_s,
            "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real),
            "lambda_V": econ.lambda_V,
            "alpha_H": econ.alpha_H,
            "n_V": encoding.n_V, "n_H": encoding.n_H,
            "scenario": encoding.scenario,
        }
    return float(dchi)


# ============================================================================
# RE-VERIFICATION HARNESS (advisor: confirma sinal estavel em h variavel)
# ============================================================================

def reverify(theta: np.ndarray, encoding: Encoding,
             h_list: list[float] = (1e-3, 1e-4, 1e-5, 1e-6),
             tighten_solver: bool = True) -> dict:
    """
    Recomputa dchi/dpi_H sob multiplos h e tolerancias mais apertadas.
    Retorna estabilidade do sinal e magnitude minima.
    """
    decoded = encoding.decode(theta)
    if decoded is None:
        return {"verified": False, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded
    if encoding.scenario == 'A':
        eta_s, eps_s = 0.0, 0.0

    tol = 1e-12 if tighten_solver else 1e-10
    max_o = 200 if tighten_solver else 60
    max_i = 100 if tighten_solver else 40

    sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H,
                      max_outer=max_o, max_inner=max_i, tol=tol)
    if sol0 is None:
        return {"verified": False, "reason": "baseline_failed_under_tight"}

    dchi_by_h = {}
    for h in h_list:
        dchi, _, _ = compute_dchi_dpi(econ, eta=eta_s, eps=eps_s, pi_H=pi_H, h=h,
                                      max_outer=max_o, max_inner=max_i, tol=tol)
        if dchi is None or not np.isfinite(dchi):
            dchi_by_h[h] = None
        else:
            dchi_by_h[h] = float(dchi)

    valid_dchi = [v for v in dchi_by_h.values() if v is not None]
    if len(valid_dchi) == 0:
        return {"verified": False, "reason": "all_h_failed"}

    sign_consistent = all(v < 0 for v in valid_dchi) or all(v > 0 for v in valid_dchi)
    min_abs = min(abs(v) for v in valid_dchi)
    sigma_ratio = sol0['Sigma_V'] / sol0['Sigma_H']
    margin_ok = (
        sol0['r_V'] > 0.005 and
        sol0['r_H'] > 0.005 and
        sigma_ratio > 0.005 and
        sol0['chi'] > 0.005 and sol0['chi'] < 0.995
    )

    # Viability extended: economia tem que ser viavel em grid de pi_H
    viab_ok, viab_info = viability_check(econ, eta_s, eps_s)

    return {
        "verified": sign_consistent and margin_ok and viab_ok,
        "dchi_by_h": dchi_by_h,
        "sign_consistent": sign_consistent,
        "margin_ok": margin_ok,
        "viability_ok": viab_ok,
        "viability_info": viab_info,
        "min_abs_dchi": min_abs,
        "sample_dchi": valid_dchi[0],
        "all_negative": all(v < 0 for v in valid_dchi),
        "r_V": sol0['r_V'], "r_H": sol0['r_H'],
        "Sigma_V": sol0['Sigma_V'], "Sigma_H": sol0['Sigma_H'],
        "chi0": sol0['chi'],
        "pi_H": pi_H, "eta": eta_s, "eps": eps_s,
    }


# ============================================================================
# INICIALIZADORES BASEADOS EM MECANISMOS PLAUSIVEIS
# ============================================================================

def _logit(p: float) -> float:
    p = max(min(p, 0.999), 0.001)
    return float(np.log(p / (1 - p)))


def init_random(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    """Inicializacao aleatoria moderada (sigma=0.3, distribuicao perto do centro)."""
    theta = rng.normal(0, 0.3, encoding.dim)
    o = encoding.offsets()
    # mid-bias para parametros de escala (rho moderado, lambda baixo, etc.)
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
    """
    Mecanismo 1: cesta b_H concentrada na coordenada `col_idx`,
    e A_HV com coluna `col_idx` grande (penaliza V quando b_j sobe).
    Parte do init_random (economia viavel) + shifts moderados.
    """
    nV, nH = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    j_target = col_idx % nV
    h_target = col_idx % nH
    # tilde_A_HV: boost coluna do consumidor V de interesse
    AHV_block = theta[o['tilde_A_HV']:o['tilde_A_HV'] + nH*nV].reshape(nH, nV)
    AHV_block[:, j_target] += 1.5  # shift moderado
    theta[o['tilde_A_HV']:o['tilde_A_HV'] + nH*nV] = AHV_block.flatten()
    # b_min concentrado: shift apenas a coordenada h_target
    theta[o['b_min'] + h_target] += 2.0
    # eta_compose tambem concentrado
    theta[o['eta_compose'] + h_target] += 2.0
    return theta


def init_quasi_imprimitive(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    """
    Mecanismo 3: A_VV quase imprimitiva (estrutura cíclica + ruido).
    """
    nV, nH = encoding.n_V, encoding.n_H
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    if nV >= 2:
        AVV_target = np.zeros((nV, nV))
        for k in range(nV):
            AVV_target[k, (k + 1) % nV] = 0.5
        AVV_target += rng.uniform(0.005, 0.05, (nV, nV))
        # softplus(theta) + 0.01 = AVV_target, entao softplus(theta) = AVV_target - 0.01
        x = np.maximum(AVV_target - 0.01, 1e-3)
        theta_target = np.log(np.exp(x) - 1.0 + 1e-12)
        theta[o['A_VV']:o['A_VV'] + nV*nV] = theta_target.flatten()
    return theta


def _set_logit(theta: np.ndarray, idx: int, p_target_in_unit: float):
    """theta[idx] = logit do alvo unit (0,1) onde sigmoid(theta) = p_target."""
    p = max(min(p_target_in_unit, 0.99), 0.01)
    theta[idx] = np.log(p / (1 - p))


def init_high_chi0(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    """chi0 alto: A_VH alto (a_vh_max alto), lambda_V alto, l_H baixo, alpha_H grande."""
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
    """chi0 baixo + saturacao rho alta: regime vulneravel."""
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


def init_pi_extreme(encoding: Encoding, rng: np.random.Generator,
                     pi_H_target: float = 0.05) -> np.ndarray:
    """pi_H proximo da borda (0 ou 1)."""
    theta = init_random(encoding, rng)
    o = encoding.offsets()
    _set_logit(theta, o['pi_H'], (pi_H_target - 0.02) / 0.96)
    return theta


def init_perturbation_max(encoding: Encoding, rng: np.random.Generator) -> np.ndarray:
    """Maxima perturbacao (eta, eps), regime vulneravel, pi_H mid."""
    theta = init_low_chi0(encoding, rng)
    o = encoding.offsets()
    if 'eta_strength' in o:
        _set_logit(theta, o['eta_strength'], 0.95)
    if 'eps_strength' in o:
        _set_logit(theta, o['eps_strength'], 0.95)
    return theta


INIT_FUNCS = {
    'random': init_random,
    'concentrated_basket': init_concentrated_basket,
    'quasi_imprimitive': init_quasi_imprimitive,
    'high_chi0': init_high_chi0,
    'low_chi0': init_low_chi0,
    'pi_extreme_low': lambda enc, rng: init_pi_extreme(enc, rng, 0.05),
    'pi_extreme_high': lambda enc, rng: init_pi_extreme(enc, rng, 0.95),
    'perturbation_max': init_perturbation_max,
}


# ============================================================================
# SEARCH ENGINE: CMA-ES (preferred) com fallback differential_evolution
# ============================================================================

def derive_seed(*parts) -> int:
    s = "|".join(str(p) for p in parts)
    return int(hashlib.md5(s.encode()).hexdigest()[:8], 16)


def run_cma(encoding: Encoding, x0: np.ndarray, seed: int,
            sigma0: float = 0.5, popsize: int | None = None,
            max_evals: int = 5000) -> dict:
    """
    CMA-ES optimization. Retorna best theta + obj + trajectory.
    """
    try:
        import cma
    except ImportError:
        return run_de(encoding, x0, seed, max_evals=max_evals)

    if popsize is None:
        popsize = 4 + int(3 * np.log(encoding.dim))
    opts = {
        'seed': seed,
        'verbose': -9,
        'maxfevals': max_evals,
        'popsize': popsize,
        'tolfun': 1e-9,
        'tolx': 1e-9,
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
        "best_theta": best_theta,
        "best_obj": float(best_obj),
        "n_evals": n_evals,
        "trajectory": trajectory,
        "algo": "CMA-ES",
    }


def run_de(encoding: Encoding, x0: np.ndarray, seed: int,
           max_evals: int = 5000) -> dict:
    """Differential evolution fallback."""
    from scipy.optimize import differential_evolution

    bounds = [(-5.0, 5.0)] * encoding.dim
    n_evals = 0
    trajectory = []
    best_obj = np.inf
    best_theta = x0.copy()

    def obj_track(theta):
        nonlocal n_evals, best_obj, best_theta
        v = evaluate(theta, encoding)
        n_evals += 1
        if v < best_obj:
            best_obj = v
            best_theta = theta.copy()
            trajectory.append({"n_evals": n_evals, "best_obj": float(best_obj), "obj": float(v)})
        return v

    popsize = 30
    maxiter = max(10, max_evals // (popsize * encoding.dim))
    res = differential_evolution(
        obj_track, bounds, seed=seed, popsize=popsize, maxiter=maxiter,
        tol=1e-9, polish=True, init='sobol', workers=1, updating='deferred',
    )
    return {
        "best_theta": best_theta,
        "best_obj": float(best_obj),
        "n_evals": n_evals,
        "trajectory": trajectory,
        "algo": "DE",
    }


# ============================================================================
# ORCHESTRATION
# ============================================================================

def search_scenario(scenario: str, n_V: int, n_H: int,
                    init_strategies: list[str],
                    n_restarts_per_strategy: int = 3,
                    max_evals_per_run: int = 1500,
                    base_seed: int = 0) -> dict:
    """
    Roda CMA-ES sob multiplos inicializadores. Retorna achados consolidados.
    """
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    print(f"\n[{scenario} | n={n_V},{n_H} | dim={encoding.dim}] init strategies={init_strategies} "
          f"restarts={n_restarts_per_strategy} max_evals={max_evals_per_run}")

    runs = []
    global_best_obj = np.inf
    global_best_theta = None
    global_best_meta = None
    counterexample_found = False

    for strat in init_strategies:
        if strat not in INIT_FUNCS:
            print(f"  Unknown strategy: {strat}; skip")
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
            print(f"  [{strat} r{r}] best={best_obj:+.6f} n_evals={result['n_evals']} "
                  f"algo={result['algo']} time={dt:.1f}s")

            if best_obj < global_best_obj and best_obj < PENALTY * 0.99:
                global_best_obj = best_obj
                global_best_theta = result['best_theta'].copy()
                global_best_meta = {"strategy": strat, "restart": r, "seed": seed}

            runs.append({
                "scenario": scenario, "n_V": n_V, "n_H": n_H,
                "strategy": strat, "restart": r, "seed": seed,
                "best_obj": float(best_obj), "n_evals": result['n_evals'],
                "algo": result['algo'], "elapsed_s": dt,
                "trajectory": result['trajectory'][-50:] if len(result['trajectory']) > 50 else result['trajectory'],
            })

            # Stop-early hook: se encontrou candidato a contraexemplo (obj < 0)
            if best_obj < -1e-6:
                # Reverify
                rev = reverify(result['best_theta'], encoding)
                if rev.get('verified') and rev.get('all_negative'):
                    print(f"  *** COUNTEREXAMPLE CANDIDATE confirmed by reverify ***")
                    print(f"      dchi_by_h: {rev['dchi_by_h']}")
                    print(f"      r_V={rev['r_V']:.4f} r_H={rev['r_H']:.4f} "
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
                    print(f"  candidate REJECTED by reverify: verified={rev.get('verified')} reason={rev.get('reason','-')}")

    return {
        "scenario": scenario, "n_V": n_V, "n_H": n_H,
        "runs": runs, "global_best_obj": float(global_best_obj),
        "global_best_theta": global_best_theta.tolist() if global_best_theta is not None else None,
        "global_best_meta": global_best_meta,
        "counterexample_found": False,
        "stopped_early": False,
    }


def run_uniform_baseline(scenario: str, n_V: int, n_H: int,
                         n_samples: int = 2000, base_seed: int = 1234) -> list[dict]:
    """
    Amostragem uniforme como baseline para comparacao com search adversarial.
    """
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    rng = np.random.default_rng(derive_seed("uniform_baseline", scenario, n_V, n_H, base_seed))
    samples = []
    for _ in range(n_samples):
        theta = rng.normal(0, 1.5, encoding.dim)
        det = evaluate(theta, encoding, return_details=True)
        if isinstance(det, dict) and det.get("obj", PENALTY) < PENALTY * 0.99:
            samples.append(det)
    return samples


# ============================================================================
# VERIFICATION: corrected solver on near_miss_C_2x2.json
# ============================================================================

def verify_corrected_solver(json_path: str | None = None) -> dict:
    """
    Run corrected solver on near_miss_C_2x2.json primitives.
    Compare against expected values from spectral-results-report.md.
    """
    if json_path is None:
        json_path = str(HERE / "near_miss_C_2x2.json")
    with open(json_path) as f:
        data = json.load(f)

    A_VV = np.array(data['A_VV'])
    A_HH = np.array(data['A_HH'])
    A_VH = np.array(data['A_VH'])
    tilde_A_HV = np.array(data['tilde_A_HV'])
    tilde_l_V = np.array(data['tilde_l_V'])
    l_H = np.array(data['l_H'])
    b_min = np.array(data['b_min'])
    eta_compose = np.array(data['eta_compose'])
    q_H = np.array(data['q_H'])
    q_V = np.array(data['q_V'])
    lambda_V = data['lambda_V']
    alpha_H = data['alpha_H']
    eps = data['eps']
    eta = data.get('eta', 0.0)

    econ = Economy(
        A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
        tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
        alpha_H=alpha_H, q_H=q_H, q_V=q_V, lambda_V=lambda_V,
    )

    print(f"\n{'='*70}")
    print("CORRECTED SOLVER VERIFICATION on near_miss_C_2x2.json")
    print(f"{'='*70}")
    print(f"Primitives: n_V={A_VV.shape[0]}, n_H={A_HH.shape[0]}")
    print(f"  rho_VV = {float(np.max(np.abs(np.linalg.eigvals(A_VV))).real):.4f}")
    print(f"  rho_HH = {float(np.max(np.abs(np.linalg.eigvals(A_HH))).real):.4f}")
    print(f"  eps = {eps:.4f}, eta = {eta:.4f}, lambda_V = {lambda_V:.4f}")
    print(f"  alpha_H = {alpha_H:.6f}")

    results = {}
    for pi_H_test in [0.50, 0.90, 0.97, 0.99]:
        sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H_test)
        if sol is None:
            results[pi_H_test] = {"chi": None, "r_V": None, "r_H": None}
            print(f"\n  pi_H={pi_H_test:.2f}: SOLVER FAILED")
            continue

        # Compute dchi/dpi_H via centered FD at various h
        chi = sol['chi']
        r_V = sol['r_V']
        r_H = sol['r_H']
        Sigma_V = sol['Sigma_V']
        Sigma_H = sol['Sigma_H']

        dchi_results = {}
        for h in [1e-3, 1e-4, 1e-5]:
            dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H_test, h=h)
            if dchi is not None and np.isfinite(dchi):
                dchi_results[h] = float(dchi)

        results[pi_H_test] = {
            "chi": float(chi), "r_V": float(r_V), "r_H": float(r_H),
            "Sigma_V": float(Sigma_V), "Sigma_H": float(Sigma_H),
            "dchi_by_h": dchi_results,
        }
        print(f"\n  pi_H={pi_H_test:.2f}:")
        print(f"    chi = {chi:.6f}  (expected ~0.001 at pi_H=0.99)")
        print(f"    r_V = {r_V:.4f}  (expected ~2.33)")
        print(f"    r_H = {r_H:.4f}  (expected ~1.78)")
        print(f"    Sigma_V = {Sigma_V:.4f}  (expected ~0.003)")
        print(f"    Sigma_H = {Sigma_H:.4f}  (expected ~2.87)")
        if dchi_results:
            for h_val, d_val in dchi_results.items():
                print(f"    dchi/dpi_H (h={h_val:.0e}) = {d_val:+.6f}")
        else:
            print(f"    dchi/dpi_H: ALL FAILED")

    print(f"\n{'='*70}")
    print("COMPARISON WITH JSON SAVED VALUES (ORIGINAL BUGGY SOLVER)")
    print(f"{'='*70}")
    for entry in data.get('pi_H_sweep', []):
        pi = entry['pi_H']
        json_chi = entry.get('chi')
        if json_chi is not None:
            cor_chi = results.get(pi, {}).get('chi', None)
            match = "MATCH" if (cor_chi is not None and abs(cor_chi - json_chi) < 0.01) else "DIFFERS"
            print(f"  pi_H={pi:.2f}: JSON chi={json_chi:.4f}  Corrected chi={cor_chi}  [{match}]")

    # Sweep pi_H from 0.01 to 0.99 to check Q8 sign
    print(f"\n{'='*70}")
    print("Q8 SIGN SWEEP (corrected solver)")
    print(f"{'='*70}")
    chi_vals_at = {}
    for pi in np.linspace(0.05, 0.95, 19):
        sol = solve_full(econ, eta=eta, eps=eps, pi_H=float(pi))
        if sol is not None:
            chi_vals_at[float(pi)] = float(sol['chi'])
    if chi_vals_at:
        chi_list = list(chi_vals_at.values())
        print(f"  chi range: [{min(chi_list):.6f}, {max(chi_list):.6f}]")
        print(f"  max dchi/dpi (approx): {(chi_list[-1] - chi_list[0]):+.6f}")

    print(f"\n{'='*70}")
    print("VERDICT:")
    at_099 = results.get(0.99, {})
    if at_099.get('chi') is not None and at_099['chi'] < 0.01:
        print("  Counterexample does NOT reproduce under corrected solver.")
        print(f"  chi = {at_099['chi']:.6f} << 0.205 (JSON original)")
        dchi_099 = at_099.get('dchi_by_h', {})
        all_pos = all(v > 0 for v in dchi_099.values()) if dchi_099 else False
        if all_pos:
            print(f"  dchi/dpi_H > 0 at all h — Q8 NOT violated.")
        else:
            print(f"  dchi/dpi_H sign: {dchi_099}")
    else:
        print("  Could not determine verdict (solver failed at pi_H=0.99).")

    return results


def verify_cli(json_path: str | None = None):
    """Entry point for --verify CLI mode."""
    verify_corrected_solver(json_path)


# ============================================================================
# CLI MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", default="verify",
                        choices=["smoke", "quick", "full", "uniform_only", "verify"])
    parser.add_argument("--out_dir", default=str(HERE))
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.mode == "verify":
        return verify_cli()

    if args.mode == "smoke":
        # 1 cenario, 1 dim, 1 strategy x 1 restart, evals reduzidos
        print("=== SMOKE TEST ===")
        result = search_scenario("B", 2, 2, ['random'], 1, 200, base_seed=0)
        print(json.dumps({"global_best_obj": result['global_best_obj'],
                          "counterexample_found": result['counterexample_found']}, indent=2))
        return

    if args.mode == "quick":
        scenarios = ['A', 'B', 'C', 'D']
        dims = [(2, 2)]
        strategies = ['random', 'concentrated_basket', 'low_chi0']
        restarts = 2
        max_evals = 800
    elif args.mode == "full":
        scenarios = ['A', 'B', 'C', 'D']
        dims = [(2, 2), (3, 3)]
        strategies = list(INIT_FUNCS.keys())  # all 7
        restarts = 2
        max_evals = 1500
    elif args.mode == "uniform_only":
        # Just baseline uniform sampling
        scenarios = ['A', 'B', 'C', 'D']
        dims = [(2, 2), (3, 3)]
        all_uniform = []
        for sc in scenarios:
            for nV, nH in dims:
                samples = run_uniform_baseline(sc, nV, nH, n_samples=2000)
                for s in samples:
                    all_uniform.append(s)
        with (out_dir / "uniform_baseline.csv").open("w", newline="") as f:
            if all_uniform:
                w = csv.DictWriter(f, fieldnames=all_uniform[0].keys())
                w.writeheader()
                for row in all_uniform:
                    w.writerow(row)
        print(f"Uniform baseline saved: {len(all_uniform)} valid samples")
        return

    all_results = []
    extreme_economies = []
    search_traj_rows = []
    counterexample_global = False

    for scenario in scenarios:
        for n_V, n_H in dims:
            res = search_scenario(scenario, n_V, n_H, strategies,
                                  n_restarts_per_strategy=restarts,
                                  max_evals_per_run=max_evals)
            all_results.append(res)
            if res['counterexample_found']:
                counterexample_global = True

            # extract top-K candidates for extreme_economies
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
                print("\n*** STOPPING: counterexample found and verified ***")
                break
        if counterexample_global:
            break

    # uniform baseline (sempre pra comparacao)
    print("\n=== UNIFORM BASELINE (for comparison) ===")
    uniform_rows = []
    for scenario in scenarios:
        for n_V, n_H in dims:
            samples = run_uniform_baseline(scenario, n_V, n_H, n_samples=1000)
            uniform_rows.extend(samples)
            obj_vals = [s['obj'] for s in samples]
            if obj_vals:
                print(f"  [{scenario} n={n_V},{n_H}] uniform N={len(samples)} "
                      f"min={min(obj_vals):+.4f} median={np.median(obj_vals):+.4f}")

    # Write outputs
    extreme_csv = out_dir / "extreme_economies.csv"
    with extreme_csv.open("w", newline="") as f:
        if extreme_economies:
            keys = sorted({k for r in extreme_economies for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in extreme_economies:
                w.writerow({k: row.get(k, "") for k in keys})
    print(f"\nWrote {extreme_csv}")

    traj_csv = out_dir / "search_trajectory.csv"
    with traj_csv.open("w", newline="") as f:
        if search_traj_rows:
            keys = ["scenario", "n_V", "n_H", "strategy", "restart", "seed",
                    "n_evals", "best_obj", "obj"]
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in search_traj_rows:
                w.writerow(row)
    print(f"Wrote {traj_csv}")

    uniform_csv = out_dir / "uniform_baseline.csv"
    with uniform_csv.open("w", newline="") as f:
        if uniform_rows:
            keys = sorted({k for r in uniform_rows for k in r.keys()})
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in uniform_rows:
                w.writerow({k: row.get(k, "") for k in keys})
    print(f"Wrote {uniform_csv}")

    # JSON resumo
    summary = {
        "scenarios": scenarios,
        "dims": dims,
        "strategies": strategies,
        "restarts_per_strategy": restarts,
        "max_evals_per_run": max_evals,
        "counterexample_found_anywhere": counterexample_global,
        "by_run": [
            {
                "scenario": r['scenario'], "n_V": r['n_V'], "n_H": r['n_H'],
                "global_best_obj": r['global_best_obj'],
                "counterexample_found": r['counterexample_found'],
                "global_best_meta": r['global_best_meta'],
            } for r in all_results
        ],
    }
    with (out_dir / "summary.json").open("w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"\nSummary saved to {out_dir / 'summary.json'}")

    print("\n=== HEADLINE: ===")
    for r in all_results:
        print(f"  [{r['scenario']} n={r['n_V']},{r['n_H']}] best={r['global_best_obj']:+.6f} "
              f"counterex={r['counterexample_found']}")


if __name__ == "__main__":
    main()
