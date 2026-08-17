r"""
r5_common.py -- shared machinery of the round-5 symbolic verification front.

Conv-aware wage-advanced Convention-B solver (canonical / wrong_F1 /
wrong_qH), the effective-economy dictionary residual evaluator D1-D7 with
EXPLICIT analytic residual predictions (eta terms), samplers for degenerate
corners (high rho, nilpotent A_HH), and the near-miss economy loader.

Canonical conventions (round-4 F0, 25-round4-F0-conventions.md):
  F1  p_V (I-(1+r_V) A_VV) = eta*tilde_l_V + eps*p_H*tilde_A_HV   [NO (1+r_V) on RHS]
  F2  p_H (I-(1+r_H) A_HH) = (1+r_H)(p_V A_VH + w l_H)            [wage-advanced]
  F3  w = p_H b_H = 1
  F4  e^T p_V = 1
  F5  q_H = (I-A_HH)^{-1} (eps tilde_A_HV q_V + b_H L_H)          [Convention B, L_H present]
  F6  q_V = (I-A_VV)^{-1} A_VH q_H
  Sigma_V = p_V A_VH q_H - eta tilde_l_V q_V - eps p_H tilde_A_HV q_V   (net)
  Sigma_H = (r_H/(1+r_H)) p_H q_H

Dictionary (at equilibrium; R_V = (I-(1+r_V)A_VV)^{-1}, W_V = (I-A_VV)^{-1}):
  Bhat = A_HH + eps tilde_A_HV R_V A_VH
  Btil = A_HH + eps tilde_A_HV W_V A_VH
  Wdg  = Bhat - Btil
  D1  p_V = (eta tilde_l_V + eps p_H tilde_A_HV) R_V             [F1 restated]
  D2  p_H (I-(1+r_H) Bhat) = (1+r_H) w l_H
  D3  (I - Btil) q_H = b_H L_H
  D4  Wdg = eps r_V tilde_A_HV R_V A_VV W_V A_VH
  D5  p_V A_VH q_H = p_H (Bhat - A_HH) q_H
  D6  Sigma_V = p_H Wdg q_H
  D7  p_H(I-A_HH)q_H - p_V A_VH q_H - w l_H q_H = (r_H/(1+r_H)) p_H q_H

ANALYTIC RESIDUALS (this front's hand-derived predictions; verified by
r5-01-dictionary-exactness.py against the computed residuals):
  D1: eta * tilde_l_V R_V
  D2: (1+r_H) * eta * tilde_l_V R_V A_VH
  D3: 0 (exact for all eta, eps)
  D4: 0 (exact for all eta, eps; pure resolvent algebra R_V-W_V = r_V R_V A_VV W_V)
  D5: eta * tilde_l_V R_V A_VH q_H
  D6: eta * tilde_l_V (R_V - W_V) A_VH q_H
  D7: 0 (exact for all eta, eps; pure F2 algebra)
At eta = 0, eps > 0: D1, D2, D5, D6 are EXACT (no eps expansion -- the eps
dependence is fully resummed in R_V).  At eps = 0 exactly the dictionary
degenerates: D1 forces p_V = 0 (contradicting F4), R_V is singular, and
  D2 residual = (1+r_H) p_V A_VH ;  D5 residual = p_V A_VH q_H ;
  D6 residual = p_V A_VH q_H - eta tilde_l_V q_V.
The eps -> 0+ limit of the residuals is 0 (removable singularity).

Wrong conventions for the credibility gate:
  wrong_F1 : RHS of F1 multiplied by (1+r_V)  (the -2.31 bug)
  wrong_qH : L_H factor dropped in F5         (the +2.67 bug)
Detection fingerprint of the dictionary residuals:
  wrong_F1 -> D1 (r_V*(eta lV + eps pH AHV) R_V), D2, D5, D6 fail; D3, D4, D7 hold
  wrong_qH -> D3 ((1-L_H) b_H) fails; D1, D2, D4, D5, D6 (eta=0), D7 hold
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK_DIR = HERE.parents[1]
_CANDIDATES = [
    ATTACK_DIR / "adversarial-search" / "near_miss_C_2x2.json",
    Path(__file__).resolve().parents[2] / "adversarial-search"
    / "near_miss_C_2x2.json",
    Path(__file__).resolve().parents[3] / "adversarial-search"
    / "near_miss_C_2x2.json",
]
NEAR_MISS_JSON = next((p for p in _CANDIDATES if p.exists()), _CANDIDATES[0])

MAX_BISECT = 200
MAX_FIXED_POINT = 400


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def spectral_radius(A: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def relerr(a, b, floor=1e-12):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), floor))


def make_nilpotent_A(n, shift_val=0.4, off_val=0.0):
    """A_HH nilpotent of degree 2: A[i,i+1] = shift_val (superdiagonal)."""
    A = np.zeros((n, n))
    for i in range(n - 1):
        A[i, i + 1] = shift_val
    if off_val:
        for i in range(n):
            for j in range(n):
                if i != j and j != i + 1:
                    A[i, j] = off_val
    return A


def load_near_miss():
    with open(NEAR_MISS_JSON) as f:
        data = json.load(f)
    econ = dict(
        A_VV=np.array(data["A_VV"]), A_HH=np.array(data["A_HH"]),
        A_VH=np.array(data["A_VH"]), tilde_A_HV=np.array(data["tilde_A_HV"]),
        tilde_l_V=np.array(data["tilde_l_V"]), l_H=np.array(data["l_H"]),
        b_min=np.array(data["b_min"]), eta_compose=np.array(data["eta_compose"]),
        alpha_H=float(data["alpha_H"]), lambda_V=float(data["lambda_V"]),
        q_H=np.array(data["q_H"]))
    return econ, data


# ---------------------------------------------------------------------------
# Conv-aware wage-advanced Convention-B solver
# (canonical system of 25-round4-F0-dictionary.py + conv variants + eta)
# ---------------------------------------------------------------------------

def solve_wa_conv(A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min, eta_compose,
                  alpha_H, pi_H, L_H, eps, eta=0.0, tilde_l_V=None,
                  basket="linear", conv="canonical",
                  tol=1e-13, max_outer=MAX_FIXED_POINT):
    """
    Solve the WA Convention-B system F1-F6 under a convention.

    conv: 'canonical' | 'wrong_F1' (extra (1+r_V) on F1 RHS) |
          'wrong_qH'  (L_H factor dropped in F5)
    basket: 'linear' -> b_H = b_min + pi_H*alpha_H*eta_compose
            'operational' -> b_H = b_min + pi_H*alpha_H*(Sigma_H/L_H)*eta_compose
    eta >= 0 feeds F1 (tilde_l_V direct labour in V) and the net Sigma_V.
    Returns dict or None (infeasible).  Prices/quantities O(1).
    """
    n_V = A_VV.shape[0]
    n_H = A_HH.shape[0]
    if tilde_l_V is None:
        tilde_l_V = np.zeros(n_V)

    rho_VV = spectral_radius(A_VV)
    rho_HH = spectral_radius(A_HH)
    if not (0.0 < rho_VV < 1.0 and 0.0 < rho_HH < 1.0):
        return None
    r_V_min = 1.0 / rho_VV - 1.0
    r_H_max = 1.0 / rho_HH - 1.0
    I_V = np.eye(n_V)
    I_H = np.eye(n_H)
    W_V = np.linalg.solve(I_V - A_VV, I_V)          # (I-A_VV)^{-1}

    def p_V_of(r_V, p_H):
        """F1: p_V (I-(1+r_V)A_VV) = eta tilde_l_V + eps p_H tilde_A_HV."""
        M = I_V - (1.0 + r_V) * A_VV
        rhs = eta * tilde_l_V + eps * (p_H @ tilde_A_HV)
        if conv == "wrong_F1":
            rhs = (1.0 + r_V) * rhs
        try:
            p_V = np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None
        if (p_V < -1e-12).any():
            return None
        return p_V

    def solve_V_block(p_H):
        """(p_V, r_V) with sum(p_V) = 1 (F4), given p_H."""
        if eps == 0.0 and eta == 0.0 and conv != "wrong_F1":
            eigvals, eigvecs = np.linalg.eig(A_VV.T)
            idx = int(np.argmax(np.abs(eigvals)))
            v = np.abs(eigvecs[:, idx].real)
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
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_V = 0.5 * (lo + hi)
        return p_V_of(r_V, p_H), r_V

    def solve_H_block(p_V, b_H):
        """WA F2 + F3: p_H (I-(1+r_H)A_HH) = (1+r_H)(p_V A_VH + l_H), p_H b_H = 1."""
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

        lo, hi = 1e-9, r_H_max * (1.0 - 1e-6)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_H = 0.5 * (lo + hi)
        return p_H_of(r_H), r_H

    L_H_F5 = L_H if conv != "wrong_qH" else 1.0

    b_H = b_min.copy()
    p_H = np.ones(n_H)
    p_V = r_V = r_H = None
    for _ in range(max_outer):
        p_V_new, r_V_new = solve_V_block(p_H)
        if p_V_new is None:
            return None
        p_H_new, r_H_new = solve_H_block(p_V_new, b_H)
        if p_H_new is None:
            return None
        Btil = A_HH + eps * tilde_A_HV @ W_V @ A_VH
        if spectral_radius(Btil) >= 1.0:
            return None
        try:
            q_H = np.linalg.solve(I_H - Btil, b_H * L_H_F5)
        except np.linalg.LinAlgError:
            return None
        if (q_H < 0).any():
            return None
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
        return None

    q_V = W_V @ (A_VH @ q_H)
    revenue_V = float(p_V @ A_VH @ q_H)
    cost_V = eps * float(p_H @ tilde_A_HV @ q_V) + eta * float(tilde_l_V @ q_V)
    Sigma_V = revenue_V - cost_V
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if Sigma_V + Sigma_H <= 0:
        return None
    chi = Sigma_V / (Sigma_V + Sigma_H)

    res = []
    M_V = I_V - (1.0 + r_V) * A_VV
    rhs1 = eta * tilde_l_V + eps * (p_H @ tilde_A_HV)
    if conv == "wrong_F1":
        rhs1 = (1.0 + r_V) * rhs1
    res.append(np.max(np.abs(p_V @ M_V - rhs1)))
    M_H = I_H - (1.0 + r_H) * A_HH
    res.append(np.max(np.abs(p_H @ M_H - (1.0 + r_H) * (p_V @ A_VH + l_H))))
    res.append(abs(float(p_H @ b_H) - 1.0))
    res.append(abs(float(p_V.sum()) - 1.0))
    res.append(np.max(np.abs((I_H - A_HH) @ q_H
                             - eps * tilde_A_HV @ q_V - b_H * L_H_F5)))
    res.append(np.max(np.abs((I_V - A_VV) @ q_V - A_VH @ q_H)))

    return dict(p_V=p_V, p_H=p_H, r_V=r_V, r_H=r_H, q_H=q_H, q_V=q_V,
                b_H=b_H, Sigma_V=Sigma_V, Sigma_H=Sigma_H, chi=chi,
                system_residual=float(max(res)))


# ---------------------------------------------------------------------------
# Dictionary residuals: computed vs analytic prediction
# ---------------------------------------------------------------------------

def dictionary_residuals(sol, econ, eps, eta=0.0, tilde_l_V=None,
                         conv="canonical"):
    """
    D1-D7 residuals (computed) plus the analytic residual predictions of this
    front.  Returns (computed: dict, analytic: dict, notes: dict).
    R_V is guarded: at eps=0/eta=0 it is singular (degenerate dictionary);
    identities that do not need R_V are still evaluated.
    """
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    A_VH, AHV = econ["A_VH"], econ["tilde_A_HV"]
    n_V, n_H = A_VV.shape[0], A_HH.shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    if tilde_l_V is None:
        tilde_l_V = np.zeros(n_V)
    p_V, p_H = sol["p_V"], sol["p_H"]
    r_V, r_H = sol["r_V"], sol["r_H"]
    q_H, q_V, b_H = sol["q_H"], sol["q_V"], sol["b_H"]
    L_H = econ["L_H"]

    R_V_ok = True
    try:
        R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    except np.linalg.LinAlgError:
        R_V, R_V_ok = None, False
    W_V = np.linalg.solve(I_V - A_VV, I_V)

    if R_V_ok:
        Bhat = A_HH + eps * AHV @ R_V @ A_VH
        Btil = A_HH + eps * AHV @ W_V @ A_VH
        Wdg = Bhat - Btil
    else:  # degenerate eps=0 corner: eps*AHV*R_V*A_VH is literally 0
        Bhat = A_HH
        Btil = A_HH
        Wdg = np.zeros((n_H, n_H))

    computed = {}
    # D1: p_V = (eta lV + eps p_H AHV) R_V
    if R_V_ok:
        computed["D1"] = np.max(np.abs(
            p_V - (eta * tilde_l_V + eps * (p_H @ AHV)) @ R_V))
    else:
        computed["D1"] = float(np.max(np.abs(p_V)))  # R_V singular: p_V != 0
    # D2: p_H (I-(1+r_H) Bhat) = (1+r_H) l_H   (w = 1)
    computed["D2"] = np.max(np.abs(
        p_H @ (I_H - (1.0 + r_H) * Bhat) - (1.0 + r_H) * econ["l_H"]))
    # D3: (I - Btil) q_H = b_H L_H
    computed["D3"] = np.max(np.abs((I_H - Btil) @ q_H - b_H * L_H))
    # D4: Wdg = eps r_V AHV R_V A_VV W_V A_VH
    if R_V_ok:
        computed["D4"] = np.max(np.abs(
            Wdg - eps * r_V * AHV @ R_V @ A_VV @ W_V @ A_VH))
    else:
        computed["D4"] = 0.0
    # D5: gross V revenue
    computed["D5"] = abs(float(p_V @ A_VH @ q_H)
                         - float(p_H @ (Bhat - A_HH) @ q_H))
    # D6: net Sigma_V = p_H Wdg q_H
    computed["D6"] = abs(sol["Sigma_V"] - float(p_H @ Wdg @ q_H))
    # D7: WA dual identity
    direct = float(p_H @ (I_H - A_HH) @ q_H) - float(p_V @ A_VH @ q_H) \
        - float(econ["l_H"] @ q_H)
    computed["D7"] = abs(direct - sol["Sigma_H"])

    # --- analytic predictions (this front) ---
    analytic = {}
    if R_V_ok:
        # D1 is the F1-consistency residual: p_V is CONSTRUCTED from F1 by
        # the solver, so the residual is 0 at equilibrium for all (eta, eps)
        # (the epsilon term cancels through the same F1 substitution that
        # kills it in D2/D5/D6).  eta*lV*R_V is the VALUE of p_V at eps=0,
        # not the residual.
        analytic["D1"] = 0.0
        analytic["D2"] = np.max(np.abs(
            (1.0 + r_H) * eta * (tilde_l_V @ R_V @ A_VH)))
        analytic["D5"] = abs(eta * float(tilde_l_V @ R_V @ A_VH @ q_H))
        analytic["D6"] = abs(eta * float(
            tilde_l_V @ (R_V - W_V) @ A_VH @ q_H))
    else:
        analytic["D1"] = None
        analytic["D2"] = np.max(np.abs((1.0 + r_H) * (p_V @ A_VH)))
        analytic["D5"] = abs(float(p_V @ A_VH @ q_H))
        analytic["D6"] = abs(float(p_V @ A_VH @ q_H)
                             - eta * float(tilde_l_V @ q_V))
    analytic["D3"] = 0.0
    analytic["D4"] = 0.0
    analytic["D7"] = 0.0

    notes = dict(R_V_ok=R_V_ok,
                 conv=conv,
                 eta=eta, eps=eps,
                 L_H=L_H,
                 r_V=r_V, r_H=r_H,
                 W_min_entry=float(Wdg.min()) if R_V_ok else 0.0,
                 W_max_entry=float(Wdg.max()) if R_V_ok else 0.0)
    return computed, analytic, notes


# ---------------------------------------------------------------------------
# Samplers
# ---------------------------------------------------------------------------

def sample_economy(rng, n, rho_HH_range=(0.15, 0.60), rho_VV_range=(0.05, 0.60)):
    """Random viable economy; spectral ranges configurable for degeneracy runs."""
    def pos_matrix(nr, nc, lo, hi):
        return rng.uniform(lo, hi, size=(nr, nc))

    A_VV = pos_matrix(n, n, 0.05, 1.0)
    A_VV *= rng.uniform(*rho_VV_range) / spectral_radius(A_VV)
    A_HH = pos_matrix(n, n, 0.05, 1.0)
    A_HH *= rng.uniform(*rho_HH_range) / spectral_radius(A_HH)
    A_VH = pos_matrix(n, n, 0.05, 0.5)
    tilde_A_HV = pos_matrix(n, n, 0.05, 0.5)
    tilde_l_V = rng.uniform(0.05, 0.5, size=n)
    l_H = rng.uniform(0.2, 1.0, size=n)
    b_min = rng.uniform(0.05, 0.5, size=n)
    eta_compose = rng.uniform(0.1, 1.0, size=n)
    eta_compose /= eta_compose.sum()
    alpha_H = float(rng.uniform(0.2, 1.5))
    pi_H = float(rng.uniform(0.05, 0.9))
    L_H = float(rng.uniform(0.3, 3.0))
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min,
                eta_compose=eta_compose, alpha_H=alpha_H, pi_H=pi_H,
                L_H=L_H)


def solve_econ(econ, eps, eta, basket="linear", conv="canonical"):
    return solve_wa_conv(eps=eps, eta=eta, basket=basket, conv=conv, **econ)
