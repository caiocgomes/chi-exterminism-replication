r"""
lib_instrument — solver WA Convention-B instrumentado com causa de morte.

Cópia byte-a-byte da lógica de 25-round4-F0-dictionary.solve_wa_convB, com
rastreio da causa de rejeicao (death cause). Usado para quantificar os filtros
de viabilidade do censo do round 4.

Convencoes canonicas (F0):
  F1: p_V (I - (1+r_V) A_VV) = eta*tilde_l_V + eps * p_H tilde_A_HV
  F2 (WA): p_H (I - (1+r_H) A_HH) = (1+r_H)(p_V A_VH + w l_H)
  F3: w = p_H b_H = 1
  F4: e^T p_V = 1
  F5 (Conv B): q_H = (I - A_HH)^{-1} [eps tilde_A_HV q_V + b_H L_H]
  F6: q_V = (I - A_VV)^{-1} A_VH q_H

Causas de morte (ordem de checagem = ordem do solver original):
  D_RHO      rho(A_VV) ou rho(A_HH) fora de (0,1)
  D_PV_NEG   p_V com entrada negativa (ou LinAlgError em p_V_of)
  D_VB_LO    bissecao V: f(lo) > 0  (exige r_V < 0)
  D_VB_HI    bissecao V: f(hi) < 0  (r_V alem do maximo)
  D_VB_NAN   bissecao V: NaN
  D_PH_NEG   p_H com entrada negativa
  D_HB_LO    bissecao H: f(lo) > 0 em r_H = 1e-9  (r_H > 1e-9 e filtro!)
  D_HB_HI    bissecao H: f(hi) < 0
  D_HB_NAN   bissecao H: NaN
  D_BTIL     rho(Btil) >= 1
  D_QH_NEG   q_H < 0
  D_OUTER    fixed point externo nao converge
  D_SIGMA    Sigma_V + Sigma_H <= 0
  D_RESID    residual do sistema > 1e-8
  D_CHI      filtro do chamador: chi fora de (0,1)

Uso:
  from lib_instrument import solve_wa_convB_instrumented
  sol, cause = solve_wa_convB_instrumented(**kwargs)   # cause = None se viável
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")

RES_TOL = 1e-10          # mesmo gate do solver original
MAX_BISECT = 200
MAX_FIXED_POINT = 400


def spectral_radius(A: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def solve_wa_convB_instrumented(A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min,
                                eta_compose, alpha_H, pi_H, L_H, eps,
                                eta=0.0, tilde_l_V=None, basket="operational",
                                tol=1e-13, max_outer=MAX_FIXED_POINT,
                                rH_floor=1e-9, res_gate=RES_TOL * 100):
    """
    Solver identico ao de referencia com rastreio de causa de morte.

    rH_floor e res_gate sao parametrizaveis para o experimento de filtros
    relaxados (defaults = valores do solver original).
    """
    n_V = A_VV.shape[0]
    n_H = A_HH.shape[0]
    if tilde_l_V is None:
        tilde_l_V = np.zeros(n_V)

    rho_VV = spectral_radius(A_VV)
    rho_HH = spectral_radius(A_HH)
    if not (0.0 < rho_VV < 1.0 and 0.0 < rho_HH < 1.0):
        return None, "D_RHO"
    r_V_min = 1.0 / rho_VV - 1.0
    r_H_max = 1.0 / rho_HH - 1.0
    I_V = np.eye(n_V)
    I_H = np.eye(n_H)
    W_V = np.linalg.solve(I_V - A_VV, I_V)

    def p_V_of(r_V, p_H):
        M = I_V - (1.0 + r_V) * A_VV
        rhs = eta * tilde_l_V + eps * (p_H @ tilde_A_HV)
        try:
            p_V = np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None
        if (p_V < -1e-12).any():
            return None
        return p_V

    def solve_V_block(p_H):
        if eps == 0.0 and eta == 0.0:
            eigvals, eigvecs = np.linalg.eig(A_VV.T)
            idx = int(np.argmax(np.abs(eigvals)))
            v = np.real(eigvecs[:, idx])
            v = np.abs(v)
            s = v.sum()
            if s <= 0:
                return None, None
            return v / s, r_V_min

        def f(r_V):
            p_V = p_V_of(r_V, p_H)
            if p_V is None:
                return np.nan
            return float(p_V.sum()) - 1.0

        lo, hi = 0.0, r_V_min * (1.0 - 1e-9)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi):
            return None, None, "D_VB_NAN"
        if f_lo > 0:
            return None, None, "D_VB_LO"
        if f_hi < 0:
            return None, None, "D_VB_HI"
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None, "D_VB_NAN"
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_V = 0.5 * (lo + hi)
        return p_V_of(r_V, p_H), r_V, None

    def solve_H_block(p_V, b_H):
        rhs0 = p_V @ A_VH + l_H

        def p_H_of(r_H):
            M = I_H - (1.0 + r_H) * A_HH
            try:
                p_H = np.linalg.solve(M.T, (1.0 + r_H) * rhs0)
            except np.linalg.LinAlgError:
                return None
            if (p_H < 0).any():
                return None
            return p_H

        def f(r_H):
            p_H = p_H_of(r_H)
            if p_H is None:
                return np.nan
            return float(p_H @ b_H) - 1.0

        lo, hi = rH_floor, r_H_max * (1.0 - 1e-6)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi):
            return None, None, "D_HB_NAN"
        if f_lo > 0:
            return None, None, "D_HB_LO"
        if f_hi < 0:
            return None, None, "D_HB_HI"
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None, "D_HB_NAN"
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_H = 0.5 * (lo + hi)
        return p_H_of(r_H), r_H, None

    b_H = b_min.copy()
    p_H = np.ones(n_H)
    p_V = r_V = r_H = None
    cause = None
    for _ in range(max_outer):
        p_V_new, r_V_new, c = solve_V_block(p_H)
        if c is not None:
            cause = c
            return None, cause
        if p_V_new is None:
            cause = "D_PV_NEG"
            return None, cause
        p_H_new, r_H_new, c = solve_H_block(p_V_new, b_H)
        if c is not None:
            cause = c
            return None, cause
        if p_H_new is None:
            cause = "D_PH_NEG"
            return None, cause
        Btil = A_HH + eps * tilde_A_HV @ W_V @ A_VH
        if spectral_radius(Btil) >= 1.0:
            cause = "D_BTIL"
            return None, cause
        try:
            q_H = np.linalg.solve(I_H - Btil, b_H * L_H)
        except np.linalg.LinAlgError:
            cause = "D_BTIL"
            return None, cause
        if (q_H < 0).any():
            cause = "D_QH_NEG"
            return None, cause
        Sigma_H = (r_H_new / (1.0 + r_H_new)) * float(p_H_new @ q_H)
        if basket == "linear":
            b_H_next = b_min + pi_H * alpha_H * eta_compose
        else:
            b_H_next = b_min + pi_H * alpha_H * (Sigma_H / L_H) * eta_compose

        dp = (np.linalg.norm(p_V_new - p_V) if p_V is not None else np.inf) \
            + (np.linalg.norm(p_H_new - p_H) if p_H is not None else np.inf) \
            + np.linalg.norm(b_H_next - b_H)
        p_V, r_V, p_H, r_H = p_V_new, r_V_new, p_H_new, r_H_new
        b_H = b_H_next
        if dp < tol:
            break
    else:
        return None, "D_OUTER"

    q_V = W_V @ (A_VH @ q_H)
    revenue_V = float(p_V @ A_VH @ q_H)
    cost_V = eps * float(p_H @ tilde_A_HV @ q_V) + eta * float(tilde_l_V @ q_V)
    Sigma_V = revenue_V - cost_V
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if Sigma_V + Sigma_H <= 0:
        return None, "D_SIGMA"
    chi = Sigma_V / (Sigma_V + Sigma_H)

    res = []
    M_V = I_V - (1.0 + r_V) * A_VV
    res.append(np.max(np.abs(p_V @ M_V - eta * tilde_l_V - eps * (p_H @ tilde_A_HV))))
    M_H = I_H - (1.0 + r_H) * A_HH
    res.append(np.max(np.abs(p_H @ M_H - (1.0 + r_H) * (p_V @ A_VH + l_H))))
    res.append(abs(float(p_H @ b_H) - 1.0))
    res.append(abs(float(p_V.sum()) - 1.0))
    res.append(np.max(np.abs((I_H - A_HH) @ q_H - eps * tilde_A_HV @ q_V - b_H * L_H)))
    res.append(np.max(np.abs((I_V - A_VV) @ q_V - A_VH @ q_H)))
    if max(res) > res_gate:
        return None, "D_RESID"

    return dict(p_V=p_V, p_H=p_H, r_V=r_V, r_H=r_H, q_H=q_H, q_V=q_V,
                b_H=b_H, Sigma_V=Sigma_V, Sigma_H=Sigma_H, chi=chi,
                system_residual=float(max(res))), None


def differential_test(n_econ=2000, seed=777):
    """Original vs instrumentado: decisoes de viabilidade devem ser identicas."""
    rng = np.random.default_rng(seed)
    mism = 0
    n_viable = 0
    for i in range(n_econ):
        n = 2 if (i % 3) else 3
        econ = f0.sample_economy(rng, n)
        kw = dict(eps=0.15, eta=0.0, basket="linear", **econ)
        sol_orig = f0.solve_wa_convB(**kw)
        sol_inst, cause = solve_wa_convB_instrumented(**kw)
        same_viable = (sol_orig is None) == (sol_inst is None)
        if not same_viable:
            mism += 1
            continue
        if sol_orig is not None:
            n_viable += 1
            if sol_orig["chi"] != sol_inst["chi"]:
                mism += 1
    return dict(n_econ=n_econ, n_viable=n_viable, mismatches=mism)


if __name__ == "__main__":
    import json
    print(json.dumps(differential_test(), indent=2))
