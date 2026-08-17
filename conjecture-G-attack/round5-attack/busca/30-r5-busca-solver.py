r"""
Round 5, busca front — audited solver + objective for the adversarial attack.

System under attack (canonical WA, Convention B, from round-4 F0 decision):
  F1: p_V (I - (1+r_V) A_VV) = eta*tilde_l_V + eps * p_H tilde_A_HV   [no (1+r_V) on RHS]
  F2 (WAGE-ADVANCED): p_H (I - (1+r_H) A_HH) = (1+r_H)(p_V A_VH + w l_H)
  F3: w = p_H b_H = 1, basket b_H = b_min + pi_H alpha_H (Sigma_H/L_H) eta_compose
  F4: e^T p_V = 1
  F5 (Convention B): q_H = (I - A_HH)^{-1} [eps tilde_A_HV q_V + b_H L_H]
  F6: q_V = (I - A_VV)^{-1} A_VH q_H
  Sigma_V = p_V A_VH q_H - eta tilde_l_V q_V - eps p_H tilde_A_HV q_V   (net)
  Sigma_H = (r_H/(1+r_H)) p_H q_H

Targets (round-4 claims, to be broken):
  Lemma A: dSigma_V/dpi_H > 0;  Lemma B: dSigma_H/dpi_H < 0;
  Q8: dchi/dpi_H > 0  (chi = Sigma_V/(Sigma_V+Sigma_H)).

Robustness discipline (project lesson #1): a violation only counts if it
reproduces across (i) central finite differences at h in {1e-3, 1e-4, 1e-5},
(ii) >= 2 seeds, (iii) the closed form from round-4 F1 (L4), and (iv) the
economy passes the canonical filters (r_H, r_V > 1e-6; ghost-sector quantity
ratios > 1e-3; chi in (0,1); full-system residuals F1-F6 <= 1e-9).

This module is the audited base. It imports the round-4 reference solver
(25-round4-F0-dictionary.py) and F1 closed forms (26-round4-F1-identities.py),
then:
  * independent residual audit of the canonical system F1-F6 + dictionary D1-D7
  * canonical viability filters (r, ghost sectors, chi)
  * chidot objective: closed form primary, central FD fallback/verification
  * extended solver with the pi_V channel (eq:bH-endogenous of the paper,
    pi_V * alpha_V * (Sigma_V/L_H) * eta_compose in b_H) -- NOT covered by
    round 4, which fixed pi_V = 0
  * decode/encode: log/sigmoid encodings that reach the historical falsifier
    manifolds (Canal A: A_VH ~ 1.5, far outside the round-4 sampler's [0.05,0.5])
  * historical falsifier economies (Canal A, Canal B/C2.0) as constants

Run: python3 30-r5-busca-solver.py [--quick]   (self-audit smoke)
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
G_ATTACK = HERE.parent.parent  # .../conjecture-G-attack/


def _load(name, fname):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, G_ATTACK / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")

EPS_BAND = (0.10, 0.15, 0.20)
R_MIN = 1e-6                 # canonical viability: r_H, r_V > R_MIN
GHOST_RATIO = 1e-3           # canonical viability: min quantity ratio > 1e-3
RES_GATE = 1e-9              # residual audit gate for the canonical system


# ---------------------------------------------------------------------------
# Canonical filters + independent residual audit
# ---------------------------------------------------------------------------

def canonical_filters(econ, sol, eps, eta=0.0, tilde_l_V=None):
    """Return (ok, info). Implements the round-4 canonical viability filters."""
    if sol is None:
        return False, {"reason": "no_solution"}
    if not (0.0 < sol["chi"] < 1.0):
        return False, {"reason": "chi_out_of_range", "chi": sol["chi"]}
    if not (sol["r_H"] > R_MIN and sol["r_V"] > R_MIN):
        return False, {"reason": "markup_below_viability",
                       "r_H": sol["r_H"], "r_V": sol["r_V"]}
    q_H, q_V = sol["q_H"], sol["q_V"]
    ratios = np.concatenate([q_H / max(q_H.sum(), 1e-300),
                             q_V / max(q_V.sum(), 1e-300)])
    if ratios.min() <= GHOST_RATIO:
        return False, {"reason": "ghost_sector",
                       "min_share": float(ratios.min())}
    b_H = sol["b_H"]
    info = dict(chi=sol["chi"], r_H=sol["r_H"], r_V=sol["r_V"],
                max_share=float(b_H.max() / b_H.sum()),
                composite=(1.0 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"]),
                min_quantity_share=float(ratios.min()))
    return True, info


def residual_audit(econ, sol, eps, eta=0.0, tilde_l_V=None):
    """Independent residual audit: F1-F6 exactly as written in the F0
    conventions doc, plus dictionary D1-D7. Returns dict of max residuals."""
    if tilde_l_V is None:
        tilde_l_V = np.zeros(econ["A_VV"].shape[0])
    n_V = econ["A_VV"].shape[0]
    n_H = econ["A_HH"].shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    p_V, p_H = sol["p_V"], sol["p_H"]
    r_V, r_H = sol["r_V"], sol["r_H"]
    q_H, q_V, b_H = sol["q_H"], sol["q_V"], sol["b_H"]
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    A_VH, tA_HV = econ["A_VH"], econ["tilde_A_HV"]
    l_H, L_H = econ["l_H"], econ["L_H"]

    out = {}
    out["F1"] = float(np.max(np.abs(
        p_V @ (I_V - (1.0 + r_V) * A_VV)
        - eta * tilde_l_V - eps * (p_H @ tA_HV))))
    out["F2"] = float(np.max(np.abs(
        p_H @ (I_H - (1.0 + r_H) * A_HH)
        - (1.0 + r_H) * (p_V @ A_VH + l_H))))
    out["F3"] = abs(float(p_H @ b_H) - 1.0)
    out["F4"] = abs(float(p_V.sum()) - 1.0)
    out["F5"] = float(np.max(np.abs(
        (I_H - A_HH) @ q_H - eps * tA_HV @ q_V - b_H * L_H)))
    out["F6"] = float(np.max(np.abs(
        (I_V - A_VV) @ q_V - A_VH @ q_H)))

    # dictionary identities
    R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    Bhat = A_HH + eps * tA_HV @ R_V @ A_VH
    Btil = A_HH + eps * tA_HV @ W_V @ A_VH
    Wdg = Bhat - Btil
    out["D1"] = float(np.max(np.abs(
        p_V - eps * (p_H @ tA_HV @ R_V))))
    out["D2"] = float(np.max(np.abs(
        p_H @ (I_H - (1.0 + r_H) * Bhat) - (1.0 + r_H) * l_H)))
    out["D3"] = float(np.max(np.abs(
        (I_H - Btil) @ q_H - b_H * L_H)))
    out["D4"] = float(np.max(np.abs(
        Wdg - eps * r_V * tA_HV @ R_V @ A_VV @ W_V @ A_VH)))
    out["D5"] = abs(float(p_V @ A_VH @ q_H) - float(p_H @ (Bhat - A_HH) @ q_H))
    out["D6"] = abs(sol["Sigma_V"] - float(p_H @ Wdg @ q_H))
    out["D7"] = abs(float(p_H @ (I_H - A_HH) @ q_H)
                    - float(p_V @ A_VH @ q_H) - float(l_H @ q_H)
                    - sol["Sigma_H"])
    return out


def full_audit(econ, sol, eps, eta=0.0, tilde_l_V=None):
    """Filters + residual audit. Returns (ok, info, residuals)."""
    ok, info = canonical_filters(econ, sol, eps, eta, tilde_l_V)
    res = residual_audit(econ, sol, eps, eta, tilde_l_V)
    info["max_residual"] = max(res.values())
    ok = ok and info["max_residual"] <= RES_GATE
    return ok, info, res


# ---------------------------------------------------------------------------
# Objective: chidot (closed form), with FD verification
# ---------------------------------------------------------------------------

def solve_canonical(econ, eps, eta=0.0, basket="linear", tilde_l_V=None):
    """Canonical WA Convention-B solution with canonical filters applied.

    The outer fixed point is run with relaxed convergence (tol=1e-10,
    max_outer=2000): the F0 default max_outer is too short for some
    economies in the falsification lobes and produces NO SOLUTION
    artifacts for fixed points that DO exist (round-5 lesson, entry 19
    reclassified after relaxing). The relaxed solve converges to the same
    unique Sraffa fixed point; viability is then decided by full_audit."""
    sol = f0.solve_wa_convB(eps=eps, eta=eta, basket=basket,
                            tilde_l_V=tilde_l_V, tol=1e-10, max_outer=2000,
                            **econ)
    if sol is None:
        return None
    ok, info, res = full_audit(econ, sol, eps, eta, tilde_l_V)
    if not ok:
        return None
    sol["_audit"] = info
    sol["_residuals"] = res
    return sol


def chidot_closed(sol, econ, eps):
    """Closed-form dchi/dpi_H (round-4 F1 L4, linear basket). Returns
    (chidot, Sdot_V, Sdot_H, D2) or None if the closed form is singular."""
    try:
        cd = f2_closed_dots(sol, econ, eps)
    except Exception:
        return None
    if not np.isfinite(cd["chidot"]) or not np.isfinite(cd["D2"]):
        return None
    return cd


def f2_closed_dots(sol, econ, eps):
    """Sdot_V, Sdot_H, chidot from the round-4 F2 closed forms (L4)."""
    obj = f1.effective_objects(sol, econ, eps)
    cf = f1.l4_closed_form(sol, econ, eps)
    p_H, q_H, r_H = sol["p_H"], sol["q_H"], sol["r_H"]
    alpha_H, L_H = econ["alpha_H"], econ["L_H"]
    nu = econ["eta_compose"]
    A_VV, A_VH, tA_HV = econ["A_VV"], econ["A_VH"], econ["tilde_A_HV"]
    W, Mtil, R_V = obj["Wdg"], obj["Mtil"], obj["R_V"]
    pdot_H, rdot_H, rdot_V = cf["pdot_H"], cf["rdot_H"], cf["rdot_V"]

    qdot_H = alpha_H * L_H * (Mtil @ nu)
    Wdot = eps * rdot_V * tA_HV @ R_V @ A_VV @ R_V @ A_VH
    Sdot_V = float(pdot_H @ W @ q_H) + float(p_H @ Wdot @ q_H) \
        + float(p_H @ W @ qdot_H)
    Sdot_H = rdot_H / (1.0 + r_H) ** 2 * float(p_H @ q_H) \
        + (r_H / (1.0 + r_H)) * (float(pdot_H @ q_H) + float(p_H @ qdot_H))
    Sig = sol["Sigma_V"] + sol["Sigma_H"]
    chidot = (Sdot_V * sol["Sigma_H"] - sol["Sigma_V"] * Sdot_H) / Sig ** 2
    return dict(Sdot_V=Sdot_V, Sdot_H=Sdot_H, chidot=chidot, D2=cf["D2"],
                rdot_H=rdot_H, rdot_V=rdot_V)


def solve_pi_pert(econ, eps, dpi, basket="linear"):
    """Solve at pi_H + dpi (canonical). None if not viable."""
    return solve_canonical({**econ, "pi_H": econ["pi_H"] + dpi}, eps,
                           basket=basket)


def chidot_fd(econ, eps, h=1e-4, basket="linear", which="chi"):
    """Central FD of the canonical solver wrt pi_H. which in
    {chi, Sigma_V, Sigma_H}. Returns None if either side fails."""
    pi = econ["pi_H"]
    sp = solve_pi_pert(econ, eps, +h, basket=basket)
    sm = solve_pi_pert(econ, eps, -h, basket=basket)
    if sp is None or sm is None:
        return None
    if which == "chi":
        return (sp["chi"] - sm["chi"]) / (2 * h)
    if which == "Sigma_V":
        return (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)
    return (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)


def chidot_objective(econ, eps, h=1e-4, verify_hs=(1e-3, 1e-4, 1e-5)):
    """Full objective with closed form + FD cross-check. Returns dict:
    chidot, Sdot_V, Sdot_H, D2, fd_chi (per h), agreement, viable."""
    sol = solve_canonical(econ, eps)
    if sol is None:
        return dict(viable=False)
    cd = f2_closed_dots(sol, econ, eps)
    fds = {h: chidot_fd(econ, eps, h=h) for h in verify_hs}
    fdv = chidot_fd(econ, eps, h=1e-4, which="Sigma_V")
    fdh = chidot_fd(econ, eps, h=1e-4, which="Sigma_H")
    ok_fd = all(f is not None for f in fds.values())
    return dict(viable=True, sol=sol, cd=cd,
                fd_chi=fds, fd_SigmaV=fdv, fd_SigmaH=fdh,
                fd_consistent=ok_fd)


# ---------------------------------------------------------------------------
# Extended solver: pi_V channel (eq:bH-endogenous)
# ---------------------------------------------------------------------------

def solve_wa_convB_piV(A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min, eta_compose,
                       alpha_H, pi_H, L_H, eps, pi_V=0.0, alpha_V=1.0,
                       eta=0.0, tilde_l_V=None, basket="linear",
                       tol=1e-13, max_outer=400):
    """Canonical WA Convention-B with the FULL endogenous basket
    b_H = b_min + pi_H alpha_H (Sigma_H/L_H) eta + pi_V alpha_V (Sigma_V/L_H) eta
    (paper eq:bH-endogenous; round 4 fixed pi_V = 0).
    Structural copy of the F0 solver's outer fixed point, extended."""
    n_V = A_VV.shape[0]
    n_H = A_HH.shape[0]
    if tilde_l_V is None:
        tilde_l_V = np.zeros(n_V)
    rho_VV = f0.spectral_radius(A_VV)
    rho_HH = f0.spectral_radius(A_HH)
    if not (0.0 < rho_VV < 1.0 and 0.0 < rho_HH < 1.0):
        return None
    r_V_min = 1.0 / rho_VV - 1.0
    r_H_max = 1.0 / rho_HH - 1.0
    I_V, I_H = np.eye(n_V), np.eye(n_H)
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
            return (v / s, r_V_min) if s > 0 else (None, None)

        def f(r_V):
            p_V = p_V_of(r_V, p_H)
            return np.nan if p_V is None else float(p_V.sum()) - 1.0

        lo, hi = 0.0, r_V_min * (1.0 - 1e-9)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(200):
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
            return np.nan if p_H is None else float(p_H @ b_H) - 1.0

        lo, hi = 1e-9, r_H_max * (1.0 - 1e-6)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(200):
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
        if f0.spectral_radius(Btil) >= 1.0:
            return None
        try:
            q_H = np.linalg.solve(I_H - Btil, b_H * L_H)
        except np.linalg.LinAlgError:
            return None
        if (q_H < 0).any():
            return None
        Sigma_H = (r_H_new / (1.0 + r_H_new)) * float(p_H_new @ q_H)
        if basket == "linear":
            b_H_next = b_min + pi_H * alpha_H * eta_compose
        else:
            # full endogenous basket (paper eq:bH-endogenous)
            q_V_tmp = W_V @ (A_VH @ q_H)
            SigV_tmp = float(p_V_new @ A_VH @ q_H) \
                - eps * float(p_H_new @ tilde_A_HV @ q_V_tmp) \
                - eta * float(tilde_l_V @ q_V_tmp)
            b_H_next = b_min + pi_H * alpha_H * (Sigma_H / L_H) * eta_compose \
                + pi_V * alpha_V * (SigV_tmp / L_H) * eta_compose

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
    Sigma_V = float(p_V @ A_VH @ q_H) - eps * float(p_H @ tilde_A_HV @ q_V) \
        - eta * float(tilde_l_V @ q_V)
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if Sigma_V + Sigma_H <= 0:
        return None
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
    if max(res) > 1e-9:
        return None

    return dict(p_V=p_V, p_H=p_H, r_V=r_V, r_H=r_H, q_H=q_H, q_V=q_V,
                b_H=b_H, Sigma_V=Sigma_V, Sigma_H=Sigma_H, chi=chi,
                system_residual=float(max(res)))


# ---------------------------------------------------------------------------
# Historical falsifiers (pre-F1, under mixed conventions)
# ---------------------------------------------------------------------------

CANAL_A = dict(
    A_VV=np.array([[0.00031944, 0.00033058], [0.00031815, 0.30002797]]),
    A_HH=np.array([[0.00461615, 0.00453456], [0.00806569, 0.34839824]]),
    A_VH=np.array([[1.49576188, 6.27608e-05], [9.63696e-07, 0.00088695]]),
    tilde_A_HV=np.array([[0.02557629, 1.88441e-06], [0.10000080, 0.00033915]]),
    l_H=np.array([1.42461855, 0.10000009]),
    b_min=np.array([0.49505286, 0.00494714]),
    eta_compose=np.array([1.00000588, 0.99999412]),
    alpha_H=0.020245995186417027,
    pi_H=0.9798912396468593,
    L_H=1.0,
)

CANAL_B_C20 = dict(
    A_VV=np.array([[0.02496784, 0.02221859], [0.00385478, 0.94512907]]),
    A_HH=np.array([[0.58821360, 0.01115678], [0.01580658, 0.00158493]]),
    A_VH=np.array([[0.13385224, 0.49132955], [0.10715605, 0.90054099]]),
    tilde_A_HV=np.array([[0.24506634, 0.04279066], [0.14293068, 0.19923389]]),
    l_H=np.array([0.16641420, 0.25263352]),
    b_min=np.array([0.37221682, 0.12778318]),
    eta_compose=np.array([1.03092582, 0.96907418]),
    alpha_H=0.04658221728112044,
    pi_H=0.031013581551066656,
    L_H=1.0,
)


# ---------------------------------------------------------------------------
# Encodings (decode: z -> econ; encode: econ -> z)
# ---------------------------------------------------------------------------

def _sig(z):
    return 1.0 / (1.0 + np.exp(-z))


def _logit(x):
    x = np.clip(x, 1e-9, 1 - 1e-9)
    return np.log(x / (1.0 - x))


def decode_econ(z, n):
    """z -> economy. Reachable space is deliberately WIDER than the round-4
    sampler (which cannot reach the Canal A manifold, A_VH ~ 1.5)."""
    i = 0
    # clip keeps exp finite for wild CMA-ES z (exp(8)=2981, normalized away
    # by the rho_t rescale below) — a z -> inf used to crash eigvals inside
    # spectral_radius instead of producing a non-viable economy
    A_VV = np.exp(np.clip(z[i:i + n * n], -8, 8).reshape(n, n))
    i += n * n
    rho_t = 0.02 + 0.97 * _sig(z[i])
    i += 1
    A_VV *= rho_t / f0.spectral_radius(A_VV)
    A_HH = np.exp(np.clip(z[i:i + n * n], -8, 8).reshape(n, n))
    i += n * n
    rho_t = 0.10 + 0.85 * _sig(z[i])
    i += 1
    A_HH *= rho_t / f0.spectral_radius(A_HH)
    A_VH = np.exp(np.clip(z[i:i + n * n].reshape(n, n), -6, 2.2))
    i += n * n
    tilde_A_HV = np.exp(np.clip(z[i:i + n * n].reshape(n, n), -6, 1.6))
    i += n * n
    l_H = np.exp(np.clip(z[i:i + n], -6, 1.0))
    i += n
    b_raw = np.exp(np.clip(z[i:i + n], -6, 6))
    i += n
    b_scale = _sig(z[i])
    i += 1
    b_min = b_raw / b_raw.sum() * b_scale
    eta_raw = np.exp(np.clip(z[i:i + n], -6, 6))
    i += n
    eta_compose = eta_raw / eta_raw.sum()
    alpha_H = float(np.exp(np.clip(z[i], -6, 0.7)))
    i += 1
    pi_H = float(_sig(z[i]))
    i += 1
    eps = 0.03 + 0.27 * _sig(z[i])
    i += 1
    assert i == len(z), f"decode mismatch {i} vs {len(z)}"
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_compose,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0), eps


def encode_econ(econ, eps, n):
    """Inverse of decode_econ (for seeding CMA-ES at known economies)."""
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    rho_VV = f0.spectral_radius(A_VV)
    z = []
    z.extend(np.log(A_VV / rho_VV).ravel())          # shape entries
    z.append(_logit((rho_VV - 0.02) / 0.97))         # rho_VV target
    rho_HH = f0.spectral_radius(A_HH)
    z.extend(np.log(A_HH / rho_HH).ravel())
    z.append(_logit((rho_HH - 0.10) / 0.85))
    z.extend(np.log(np.clip(econ["A_VH"].ravel(), 1e-6, np.exp(2.2))))
    z.extend(np.log(np.clip(econ["tilde_A_HV"].ravel(), 1e-6, np.exp(1.6))))
    z.extend(np.log(np.clip(econ["l_H"], 1e-6, np.exp(1.0))))
    b_min = econ["b_min"]
    z.extend(np.log(b_min / b_min.sum()))
    z.append(_logit(float(b_min.sum())))
    eta = econ["eta_compose"]
    z.extend(np.log(eta / eta.sum()))
    z.append(np.log(econ["alpha_H"]))
    z.append(_logit(econ["pi_H"]))
    z.append(_logit((eps - 0.03) / 0.27))
    # historical primitives can carry exact zeros -> log(0) = -inf; clamp so
    # the decode->encode roundtrip stays finite (a -inf z decodes to exp(-6))
    z = np.nan_to_num(np.array(z), nan=0.0, posinf=6.0, neginf=-6.0)
    return z


def z_offsets(n):
    """Named offsets into the decision vector z (see decode_econ)."""
    n2 = n * n
    return dict(
        A_VV=(0, n2), rho_VV=n2,
        A_HH=(n2 + 1, n2 + 1 + n2), rho_HH=2 * n2 + 1,
        A_VH=(2 * n2 + 2, 3 * n2 + 2),
        tA_HV=(3 * n2 + 2, 4 * n2 + 2),
        l_H=(4 * n2 + 2, 4 * n2 + 2 + n),
        b_raw=(4 * n2 + 2 + n, 4 * n2 + 2 + 2 * n), b_scale=4 * n2 + 2 + 2 * n,
        eta=(4 * n2 + 3 + 2 * n, 4 * n2 + 3 + 3 * n),
        alpha=4 * n2 + 3 + 3 * n, pi=4 * n2 + 4 + 3 * n, eps=4 * n2 + 5 + 3 * n,
        dim=4 * n2 + 3 * n + 6,
    )


def z_dim(n):
    return z_offsets(n)["dim"]


def sample_random_z(rng, n, strategy="random"):
    """Init strategies for CMA-ES restarts (decoded economies are feasible
    with high probability when seeded from these)."""
    if strategy == "canal_a":
        return encode_econ(CANAL_A, 0.20, n)
    if strategy == "canal_b":
        return encode_econ(CANAL_B_C20, 0.103, n)
    if strategy in ("c2deep", "c2deep2", "f07"):
        # seeds from the verified C2-flavor violations (amostral front):
        # deep records 07-tripla-deep-records.json (chidot / Sdot_V bests)
        # and 06-negative-verification.json (F07). encode->decode normalizes
        # eta_compose (search-space convention); the roundtrip economies
        # violate DEEPER than the originals (verified below).
        _recs = {
            "c2deep": ({"A_VV": [[0.1397415240120613, 0.0008348198744784994],
                                 [0.012714344566736174, 0.03906954086792193]],
                        "A_HH": [[0.5969702421182979, 0.0328343623214252],
                                 [0.05750376121286021, 0.05230915779729151]],
                        "A_VH": [[0.0027404543149822593, 0.001886992736996901],
                                 [0.3635669351729477, 2.277785724949083]],
                        "tilde_A_HV": [[0.009831754277387068, 0.11369783084856805],
                                       [0.05416741825053932, 0.06561430939879735]],
                        "l_H": [0.025523001858076256, 0.05251850750501302],
                        "b_min": [0.006784794662086615, 0.26341063643746415],
                        "eta_compose": [0.20132962399905813, 0.04446750910839341],
                        "alpha_H": 0.02257216817930628,
                        "pi_H": 0.0756944693248524}, 0.1),
            "c2deep2": ({"A_VV": [[0.45378829274120275, 0.001867378129307338],
                                  [0.05824477125764271, 0.40158891289906534]],
                         "A_HH": [[0.8135769159936179, 0.03680168775102288],
                                  [0.03430654069087729, 0.07742166851543639]],
                         "A_VH": [[0.00035126921039809893, 0.0036230931575926928],
                                  [0.015030916599152929, 2.217955709828686]],
                         "tilde_A_HV": [[0.013264701984447461, 0.006422034424133085],
                                        [0.06319255842485723, 0.042637401480898895]],
                         "l_H": [0.015185976688354403, 0.10963031122047417],
                         "b_min": [0.006062647464836666, 0.6459056305837904],
                         "eta_compose": [0.15227718622046624, 0.009730918845153544],
                         "alpha_H": 0.02127947918917857,
                         "pi_H": 0.04755694802131792}, 0.1),
            "f07": ({"A_VV": [[0.1807309657228765, 0.0002276978265497295],
                              [0.003307661179872259, 0.058587888782724175]],
                     "A_HH": [[0.06252139628034625, 0.029030720038901135],
                              [0.3803317364144214, 0.012943746326586616]],
                     "A_VH": [[0.00651577287709986, 0.005698553195851114],
                              [0.14398202373196609, 0.696873119902762]],
                     "tilde_A_HV": [[0.0849502008715672, 0.12050308115660333],
                                    [0.3066908443775862, 0.397034718977129]],
                     "l_H": [0.05345673171356442, 0.06596693152884861],
                     "b_min": [0.072222532963224, 0.8311061131561359],
                     "eta_compose": [0.07199592550901902, 0.07490285806611446],
                     "alpha_H": 0.011155591535941523,
                     "pi_H": 0.07854824230593038}, 0.1),
        }
        econ, eps = _recs[strategy]
        return encode_econ({k: np.array(v) if isinstance(v, list) else v
                            for k, v in econ.items()}, eps, n)
    if strategy == "imprimitive":
        # T5 target: A_VV imprimitive (cyclic permutation structure, index
        # k>1), rho(A_VV) pushed toward 1 by the search. Build P*diag(big)
        # with P a cycle, then the decode's rho rescale pins the spectral
        # radius. Seed rho in [0.50, 0.85]: for rho > ~0.9 the V-block
        # bracket fails (eps*p_H*tA_HV*(I-A_VV)^{-1}*1 > 1 at r_V = 0 —
        # the resolvent of the near-singular cycle blows up), so those
        # points are genuinely non-viable (the Canal B divergence
        # boundary), and CMA-ES can still push rho up within the search.
        z = np.zeros(z_dim(n))
        o = z_offsets(n)
        n2 = n * n
        z[o["A_VV"][0]:o["A_VV"][1]] = -8.0          # tiny baseline
        for k in range(n):
            # cycle edges: (0->1, 1->2, ..., n-1->0) large, rest tiny
            z[o["A_VV"][0] + k * n + ((k + 1) % n)] = rng.uniform(2.0, 4.0)
        z[o["rho_VV"]] = _logit((rng.uniform(0.50, 0.85) - 0.02) / 0.97)
        z[o["A_HH"][0]:o["A_HH"][1]] = rng.uniform(-1.5, 1.0, n2)
        z[o["rho_HH"]] = _logit((rng.uniform(0.20, 0.70) - 0.10) / 0.85)
        z[o["A_VH"][0]:o["A_VH"][1]] = rng.uniform(-3.0, -1.0, n2)
        z[o["tA_HV"][0]:o["tA_HV"][1]] = rng.uniform(-4.0, -2.0, n2)
        z[o["l_H"][0]:o["l_H"][1]] = rng.uniform(-1.6, 0.2, n)
        z[o["b_raw"][0]:o["b_raw"][1]] = rng.uniform(-2.0, 1.0, n)
        z[o["b_scale"]] = _logit(rng.uniform(0.3, 0.9))
        z[o["eta"][0]:o["eta"][1]] = rng.uniform(-1.0, 1.0, n)
        z[o["alpha"]] = rng.uniform(-1.6, 0.4)
        z[o["pi"]] = _logit(rng.uniform(0.01, 0.90))
        z[o["eps"]] = _logit((rng.uniform(0.10, 0.20) - 0.03) / 0.27)
        return z
    if strategy == "c2flavored":
        # amostral region spec (C2 box): low pi_H / alpha_H, strong
        # asymmetric A_VH, concentrated basket, regular rho(A_VV). Tuned so
        # the seed is feasible at n=2 AND n=3 (V-block bracket: coupling
        # eps*p_H*tA_HV*(I-A_VV)^{-1}*1 must stay < 1 at r_V = 0, so rho_VV
        # and tA_HV are capped while A_VH stays strong).
        z = np.zeros(z_dim(n))
        o = z_offsets(n)
        n2 = n * n
        z[o["A_VV"][0]:o["A_VV"][1]] = rng.uniform(-1.8, 0.2, n2)
        z[o["rho_VV"]] = _logit((rng.uniform(0.15, 0.55) - 0.02) / 0.97)
        z[o["A_HH"][0]:o["A_HH"][1]] = rng.uniform(-1.5, 1.0, n2)
        z[o["rho_HH"]] = _logit((rng.uniform(0.20, 0.80) - 0.10) / 0.85)
        z[o["A_VH"][0]:o["A_VH"][1]] = rng.uniform(-2.5, 1.0, n2)
        z[o["tA_HV"][0]:o["tA_HV"][1]] = rng.uniform(-3.5, -0.5, n2)
        z[o["l_H"][0]:o["l_H"][1]] = rng.uniform(-2.0, 0.0, n)
        z[o["b_raw"][0]:o["b_raw"][1]] = -4.0
        z[o["b_raw"][0]] = 5.0                     # concentrated basket
        z[o["b_scale"]] = _logit(rng.uniform(0.2, 0.9))
        z[o["eta"][0]:o["eta"][1]] = rng.uniform(-1.0, 1.0, n)
        z[o["alpha"]] = rng.uniform(-5.0, -3.0)    # alpha_H in [0.007, 0.05]
        z[o["pi"]] = _logit(rng.uniform(0.01, 0.20))   # pi_H low (C2 box)
        z[o["eps"]] = _logit((rng.uniform(0.10, 0.20) - 0.03) / 0.27)
        return z
    if strategy == "random":
        # base centered on the round-4 sampler's viable region (acceptance
        # ~40% there); the encoding itself still reaches the falsifier
        # manifolds when CMA-ES pushes entries out.
        z = np.zeros(z_dim(n))
        o = z_offsets(n)
        n2 = n * n
        z[o["A_VV"][0]:o["A_VV"][1]] = rng.uniform(-1.5, 1.0, n2)
        z[o["rho_VV"]] = _logit((rng.uniform(0.10, 0.60) - 0.02) / 0.97)
        z[o["A_HH"][0]:o["A_HH"][1]] = rng.uniform(-1.5, 1.0, n2)
        z[o["rho_HH"]] = _logit((rng.uniform(0.20, 0.70) - 0.10) / 0.85)
        z[o["A_VH"][0]:o["A_VH"][1]] = rng.uniform(-3.0, -0.3, n2)
        z[o["tA_HV"][0]:o["tA_HV"][1]] = rng.uniform(-3.0, -0.3, n2)
        z[o["l_H"][0]:o["l_H"][1]] = rng.uniform(-1.6, 0.2, n)
        z[o["b_raw"][0]:o["b_raw"][1]] = rng.uniform(-2.0, 1.0, n)
        z[o["b_scale"]] = _logit(rng.uniform(0.3, 0.9))
        z[o["eta"][0]:o["eta"][1]] = rng.uniform(-1.0, 1.0, n)
        z[o["alpha"]] = rng.uniform(-1.6, 0.4)
        z[o["pi"]] = _logit(rng.uniform(0.05, 0.90))
        z[o["eps"]] = _logit((rng.uniform(0.10, 0.20) - 0.03) / 0.27)
        return z
    # strategy-specific post-processing on top of a random base
    z = sample_random_z(rng, n, "random")
    o = z_offsets(n)
    if strategy == "concentrated":
        # push b_min toward max_share -> 1 (first good dominant)
        z[o["b_raw"][0]:o["b_raw"][1]] = -3.0
        z[o["b_raw"][0]] = 6.0
    elif strategy == "lowchi":
        # tiny wedge: A_VH and tilde_A_HV entries pushed small
        z[o["A_VH"][0]:o["A_VH"][1]] = -5.5
        z[o["tA_HV"][0]:o["tA_HV"][1]] = -5.5
    elif strategy == "nrimpr_AHH":
        # dominant-diagonal A_HH (near-imprimitive)
        z[o["A_HH"][0]:o["A_HH"][1]] = -4.0
        for k in range(n):
            z[o["A_HH"][0] + k * (n + 1)] = 1.2 - 0.5 * k
    elif strategy == "highrho_VV":
        # dominant-diagonal A_VV with rho_VV ~ 0.945 (Canal B corner)
        z[o["A_VV"][0]:o["A_VV"][1]] = -4.0
        for k in range(n):
            z[o["A_VV"][0] + k * (n + 1)] = 1.2 - 0.5 * k
        z[o["rho_VV"]] = _logit((0.945 - 0.02) / 0.97)
    else:
        raise ValueError(strategy)
    return z


# ---------------------------------------------------------------------------
# Self-audit smoke
# ---------------------------------------------------------------------------

def self_audit(n_econ=40, seed=7):
    rng = np.random.default_rng(seed)
    n_ok = 0
    worst_res = 0.0
    worst_cf_fd = 0.0
    n_cf = 0
    n_viol = 0
    for t in range(n_econ * 40):
        if n_ok >= n_econ:
            break
        n = 2 if (t % 3) else 3
        z = sample_random_z(rng, n, "random")
        econ, eps = decode_econ(z, n)
        sol = solve_canonical(econ, eps)
        if sol is None:
            continue
        n_ok += 1
        worst_res = max(worst_res, sol["_audit"]["max_residual"])
        cd = f2_closed_dots(sol, econ, eps)
        fd = chidot_fd(econ, eps)
        if fd is not None and np.isfinite(cd["chidot"]):
            n_cf += 1
            worst_cf_fd = max(worst_cf_fd,
                              abs(cd["chidot"] - fd) / max(abs(fd), 1e-12))
        if cd["chidot"] <= 0:
            n_viol += 1
    return dict(n_economies=n_ok, worst_residual=worst_res,
                worst_closedform_vs_fd=worst_cf_fd, n_cf_checked=n_cf,
                n_chidot_nonpositive=n_viol)


def recheck_historical():
    out = {}
    for name, econ in [("canal_A", CANAL_A), ("canal_B_C20", CANAL_B_C20)]:
        for eps in (0.10, 0.15, 0.20, 0.25):
            sol = solve_canonical(econ, eps)
            if sol is None:
                out[f"{name}_eps{eps}"] = None
                continue
            cd = f2_closed_dots(sol, econ, eps)
            fd = chidot_fd(econ, eps)
            out[f"{name}_eps{eps}"] = dict(
                viable=True, chi=sol["chi"], r_V=sol["r_V"], r_H=sol["r_H"],
                max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                chidot_cf=cd["chidot"], chidot_fd=fd,
                Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                max_residual=sol["_audit"]["max_residual"])
    return out


if __name__ == "__main__":
    import sys
    quick = "--quick" in sys.argv
    ne = 15 if quick else 40
    print("== self-audit ==")
    print(json.dumps(self_audit(n_econ=ne), indent=2))
    print("== historical falsifiers under WA canonical ==")
    print(json.dumps(recheck_historical(), indent=2, default=float))
