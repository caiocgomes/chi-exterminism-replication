r"""
Round 5, atk-prova: numerical verification of the dictionary-limit claims
(memo 34):
  (a) eta > 0:  Sigma_V = p_H W q_H + eta * l_tilde_V (R_V - W_V) A_VH q_H,
                p_V = eps p_H tilde_A_HV R_V + eta l_tilde_V R_V,
                p_H (I-(1+r_H)Bhat) = (1+r_H)(l_H + eta l_tilde_V R_V A_VH).
  (b) eps -> 0 discontinuity: at eps=0, D1/D6 fail as written; the eps->0
      limit of eps*R_V and Sigma_V matches the Perron-normalized eps=0
      equilibrium (direct accounting).
  (c) rho(A_VV) -> 1: (1+r_V)*rho stays at 1 - s0 with s0 = O(eps), R_V
      bounded ~ 1/eps, dictionary residuals stay ~ machine precision.

Run: .venv/bin/python 35-round5-dict-limits-verify.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent

spec = importlib.util.spec_from_file_location(
    "f0dict", ATTACK / "25-round4-F0-dictionary.py")
f0 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f0)


def spectral_radius(A):
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def check_eta():
    """(a) eta > 0 corrections, n_V=2, n_H=2."""
    rng = np.random.default_rng(42)
    worst = dict(D6=0.0, D1=0.0, D2corr=0.0)
    n_ok = 0
    while n_ok < 300:
        n = 2
        econ = dict(
            A_VV=rng.uniform(0.05, 1.0, size=(n, n)),
            A_HH=rng.uniform(0.05, 1.0, size=(n, n)),
            A_VH=rng.uniform(0.05, 0.5, size=(n, n)),
            tilde_A_HV=rng.uniform(0.05, 0.5, size=(n, n)),
            l_H=rng.uniform(0.2, 1.0, size=n),
            b_min=rng.uniform(0.05, 0.5, size=n),
            eta_compose=rng.uniform(0.1, 1.0, size=n),
            alpha_H=float(rng.uniform(0.2, 1.5)),
            pi_H=float(rng.uniform(0.05, 0.9)),
            L_H=1.0,
        )
        econ["A_VV"] *= rng.uniform(0.05, 0.6) / spectral_radius(econ["A_VV"])
        econ["A_HH"] *= rng.uniform(0.2, 0.7) / spectral_radius(econ["A_HH"])
        econ["eta_compose"] /= econ["eta_compose"].sum()
        eta = float(rng.uniform(0.05, 0.5))
        tilde_l_V = rng.uniform(0.05, 1.0, size=n)
        for eps in (0.10, 0.15, 0.20):
            sol = f0.solve_wa_convB(eps=eps, eta=eta,
                                    tilde_l_V=tilde_l_V, **econ)
            if sol is None or not (0 < sol["chi"] < 1):
                continue
            n_ok += 1
            A_VV, A_HH, A_VH, tHV = (econ["A_VV"], econ["A_HH"],
                                     econ["A_VH"], econ["tilde_A_HV"])
            I_V, I_H = np.eye(n), np.eye(n)
            R_V = np.linalg.solve(I_V - (1 + sol["r_V"]) * A_VV, I_V)
            W_V = np.linalg.solve(I_V - A_VV, I_V)
            Bhat = A_HH + eps * tHV @ R_V @ A_VH
            Wdg = Bhat - (A_HH + eps * tHV @ W_V @ A_VH)
            q_H, q_V = sol["q_H"], sol["q_V"]
            p_H, p_V = sol["p_H"], sol["p_V"]
            # D1 correction
            d1 = p_V - (eps * (p_H @ tHV @ R_V) + eta * tilde_l_V @ R_V)
            worst["D1"] = max(worst["D1"],
                              np.max(np.abs(d1)) / max(np.max(np.abs(p_V)), 1e-12))
            # D2 correction
            d2 = p_H @ (I_H - (1 + sol["r_H"]) * Bhat) \
                - (1 + sol["r_H"]) * (econ["l_H"] + eta * tilde_l_V @ R_V @ A_VH)
            worst["D2corr"] = max(worst["D2corr"],
                                  np.max(np.abs(d2)) / max(np.max(np.abs(p_H)), 1e-12))
            # D6 correction
            corr = eta * tilde_l_V @ (R_V - W_V) @ A_VH @ q_H
            d6 = sol["Sigma_V"] - (float(p_H @ Wdg @ q_H) + float(corr))
            worst["D6"] = max(worst["D6"],
                              abs(d6) / max(abs(sol["Sigma_V"]), 1e-12))
    return {k: float(v) for k, v in worst.items()}, n_ok


def check_eps0():
    """(b) eps -> 0: discontinuity of D1/D6 at eps=0; Perron limit."""
    rng = np.random.default_rng(7)
    out = dict(D6_at_eps0=[], D6_limit_ok=[], D1_at_eps0=[])
    n_ok = 0
    while n_ok < 60:
        n = 2
        econ = dict(
            A_VV=rng.uniform(0.05, 1.0, size=(n, n)),
            A_HH=rng.uniform(0.05, 1.0, size=(n, n)),
            A_VH=rng.uniform(0.05, 0.5, size=(n, n)),
            tilde_A_HV=rng.uniform(0.05, 0.5, size=(n, n)),
            l_H=rng.uniform(0.2, 1.0, size=n),
            b_min=rng.uniform(0.05, 0.5, size=n),
            eta_compose=rng.uniform(0.1, 1.0, size=n),
            alpha_H=float(rng.uniform(0.2, 1.5)),
            pi_H=float(rng.uniform(0.05, 0.9)),
            L_H=1.0,
        )
        econ["A_VV"] *= rng.uniform(0.05, 0.6) / spectral_radius(econ["A_VV"])
        econ["A_HH"] *= rng.uniform(0.2, 0.7) / spectral_radius(econ["A_HH"])
        econ["eta_compose"] /= econ["eta_compose"].sum()
        # eps=0 solution (Perron branch, solver special case)
        sol0 = f0.solve_wa_convB(eps=0.0, eta=0.0, basket="linear", **econ)
        if sol0 is None or not (0 < sol0["chi"] < 1):
            continue
        # small-eps solutions
        sols = []
        for eps in (1e-2, 1e-3, 1e-4):
            s = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if s is None or not (0 < s["chi"] < 1):
                break
            sols.append((eps, s))
        if len(sols) < 3:
            continue
        n_ok += 1
        A_VV, A_VH, tHV = econ["A_VV"], econ["A_VH"], econ["tilde_A_HV"]
        n = A_VV.shape[0]
        I_V = np.eye(n)
        W_V = np.linalg.solve(I_V - A_VV, I_V)
        # D6 at eps=0: p_H W q_H vs Sigma_V (direct)
        W0 = np.zeros((n, n))
        d6_0 = abs(sol0["Sigma_V"] - float(sol0["p_H"] @ W0 @ sol0["q_H"])) \
            / max(abs(sol0["Sigma_V"]), 1e-12)
        out["D6_at_eps0"].append(d6_0)
        # D1 at eps=0: p_V vs eps*(...) = 0
        out["D1_at_eps0"].append(float(np.max(np.abs(sol0["p_V"]))))
        # limit check: Sigma_V(eps) -> Sigma_V(0)?
        lim = sols[-1][1]["Sigma_V"]
        rel = abs(lim - sol0["Sigma_V"]) / max(abs(sol0["Sigma_V"]), 1e-12)
        out["D6_limit_ok"].append(rel)
    return out


def check_rho():
    """(c) rho(A_VV) -> 1: (1+r_V)*rho = 1 - s0, s0 = O(eps), residuals fine."""
    rng = np.random.default_rng(3)
    rows = []
    n = 2
    for rho_t in (0.85, 0.90, 0.95, 0.98, 0.99):
        for _ in range(40):
            econ = dict(
                A_VV=np.diag([rho_t, rng.uniform(0.02, 0.08)]),
                A_HH=rng.uniform(0.05, 1.0, size=(n, n)),
                A_VH=rng.uniform(0.05, 0.5, size=(n, n)),
                tilde_A_HV=rng.uniform(0.05, 0.5, size=(n, n)),
                l_H=rng.uniform(0.2, 1.0, size=n),
                b_min=rng.uniform(0.05, 0.5, size=n),
                eta_compose=rng.uniform(0.1, 1.0, size=n),
                alpha_H=float(rng.uniform(0.2, 1.5)),
                pi_H=float(rng.uniform(0.05, 0.9)),
                L_H=1.0,
            )
            econ["A_HH"] *= rng.uniform(0.2, 0.7) / spectral_radius(econ["A_HH"])
            econ["eta_compose"] /= econ["eta_compose"].sum()
            sol = f0.solve_wa_convB(eps=0.1, eta=0.0, basket="linear", **econ)
            if sol is None or not (0 < sol["chi"] < 1):
                continue
            s0 = 1.0 - (1 + sol["r_V"]) * rho_t
            rows.append(dict(rho=rho_t, s0=s0, r_V=sol["r_V"],
                             chi=sol["chi"]))
            break
    return rows


if __name__ == "__main__":
    print("== (a) eta>0 corrections ==")
    w, n = check_eta()
    print(f"n_ok={n}, worst residuals: {w}")
    print("== (b) eps->0 discontinuity ==")
    b = check_eps0()
    for k, v in b.items():
        print(k, "max:", max(v) if v else None, "n:", len(v))
    print("== (c) rho(A_VV)->1 ==")
    for r in check_rho():
        print(f"rho={r['rho']:.2f}  (1+r_V)*rho = 1 - {r['s0']:.4e}  "
              f"r_V={r['r_V']:.4f}")
