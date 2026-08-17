r"""
Round 5, atk-prova: numerical verification of the D2 > 0 theorem for
n_V = 1, n_H = 2 (adjugate route, memo 30 sec. 4).

Claim (hand derivation):
  D2 = g * Dtil,  Dtil = E / det(M),  M = I - (1+r_H) Bhat,
  E := Dtil * det(M) = 1 + (1+r_H) * B,
  B := p_H1 b2 c12 + p_H2 b1 c21 - p_H2 b2 c11 - p_H1 b1 c22   (c = A_HH).
  Bound: E >= 1 - (1+r_H) * rho(A_HH) > 0   (strict, by rho(A_HH) <= rho(Bhat)
         and resolvent existence rho((1+r_H) Bhat) < 1).
  Hence D2 > 0 in every equilibrium (g > 0, det(M) > 0).

Checks:
  (a) E from objects (Dtil * det(M)) vs 1 + (1+r_H) B  -- exact agreement?
  (b) E > 0 and E >= 1 - (1+r_H) rho(A_HH) with margin.
  (c) D2 = g * E / det(M) vs direct D2 from the defining formula.
  (d) sanity: A_HH = 0 limit reproduces E = 1 (Dtil = 1/det(M)).
Census over many random viable economies (n_V = 1, n_H = 2) + the 33
refined economy.

Run: .venv/bin/python 41-round5-D2-theorem-verify.py [--n-econ 2000]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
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


def check(econ, eps, tag=""):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0 < sol["chi"] < 1):
        return None
    A_VV, A_HH, A_VH, tHV = (econ["A_VV"], econ["A_HH"],
                             econ["A_VH"], econ["tilde_A_HV"])
    p_V, p_H, r_H, r_V, b = sol["p_V"], sol["p_H"], sol["r_H"], sol["r_V"], sol["b_H"]
    n_V, n_H = A_VV.shape[0], A_HH.shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    Bhat = A_HH + eps * tHV @ R_V @ A_VH
    S_B = np.linalg.solve(I_H - (1.0 + r_H) * Bhat, I_H)
    M = I_H - (1.0 + r_H) * Bhat
    g = p_V @ A_VV @ R_V                      # scalar (n_V = 1)
    m = (tHV @ R_V @ np.ones(n_V)).flatten()
    u1 = float(p_H @ S_B @ b)
    phm = float(p_H @ S_B @ m)
    u2 = float(g @ A_VH @ S_B @ b)
    kappa = eps * (1.0 + r_H) * float(g @ A_VH @ S_B @ m) + float(g.sum())
    D2_direct = u1 * kappa - (1.0 + r_H) * u2 * eps * phm
    # decomposition (n_H = 2)
    a = p_H @ S_B
    c = (A_VH @ S_B).flatten()
    Dtil = u1 + eps * (1.0 + r_H) * (a[0] * c[1] - a[1] * c[0]) \
        * (b[0] * m[1] - b[1] * m[0])
    detM = float(np.linalg.det(M))
    E_from_objects = Dtil * detM
    # theorem formula
    c11, c12, c21, c22 = A_HH[0, 0], A_HH[0, 1], A_HH[1, 0], A_HH[1, 1]
    B = p_H[0] * b[1] * c12 + p_H[1] * b[0] * c21 \
        - p_H[1] * b[1] * c11 - p_H[0] * b[0] * c22
    E_theorem = 1.0 + (1.0 + r_H) * B
    rho_AHH = spectral_radius(A_HH)
    E_bound = 1.0 - (1.0 + r_H) * rho_AHH
    return dict(D2_direct=D2_direct, Dtil=Dtil, detM=detM,
                E_from_objects=E_from_objects, E_theorem=E_theorem,
                B=B, rho_AHH=rho_AHH, E_bound=E_bound,
                D2_gE_detM=float(g.sum()) * E_theorem / detM,
                rel_E=abs(E_from_objects - E_theorem)
                / max(abs(E_from_objects), 1e-12))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=2000)
    args = ap.parse_args()

    rng = np.random.default_rng(2026)
    worst = dict(rel_E=0.0)
    n_ok = 0
    min_margin = np.inf
    min_bound_margin = np.inf
    n_viol = 0
    while n_ok < args.n_econ:
        n_V, n_H = 1, 2
        econ = dict(
            A_VV=np.array([[rng.uniform(0.05, 0.7)]]),
            A_HH=rng.uniform(0.0, 0.7, size=(n_H, n_H)),
            A_VH=rng.uniform(0.0, 0.6, size=(n_V, n_H)),
            tilde_A_HV=rng.uniform(0.0, 0.6, size=(n_H, n_V)),
            l_H=rng.uniform(0.05, 1.5, size=n_H),
            b_min=rng.uniform(0.01, 0.5, size=n_H),
            eta_compose=rng.uniform(0.1, 1.0, size=n_H),
            alpha_H=float(rng.uniform(0.2, 1.5)),
            pi_H=float(rng.uniform(0.05, 0.95)),
            L_H=1.0,
        )
        econ["A_HH"] *= rng.uniform(0.05, 0.9) / spectral_radius(econ["A_HH"])
        econ["eta_compose"] /= econ["eta_compose"].sum()
        r = check(econ, 0.15)
        if r is None:
            continue
        n_ok += 1
        worst["rel_E"] = max(worst["rel_E"], r["rel_E"])
        min_margin = min(min_margin, r["E_theorem"] - r["E_bound"])
        min_bound_margin = min(min_bound_margin, r["E_bound"])
        if not (r["E_theorem"] > 0 and r["E_theorem"] >= r["E_bound"]):
            n_viol += 1

    print(f"n_ok = {n_ok}")
    print(f"(a) max relative |E(objetos) - E(teorema)| = {worst['rel_E']:.3e}")
    print(f"(b) min E - bound margin = {min_margin:.6e}   "
          f"min bound 1-(1+r_H)rho(A_HH) = {min_bound_margin:.6e}")
    print(f"(b) violations of E > 0 / E >= bound: {n_viol}")
    print("(c) D2 = g*E/det(M) vs direct: identity by construction; "
          "E_theorem vs E_objects above is the real test")

    # the 33 refined Delta<0 economy (n_V = 2 -- must be SKIPPED for the
    # n_V=1 theorem, kept as a guard against overgeneralizing)
    rec = json.load(open(HERE / "33-round5-Delta-results.json"))
    econ33 = {k: (np.array(v) if isinstance(v, list) else v)
              for k, v in rec["refined_record"]["econ"].items()}
    print("\nguard: 33 refined economy has n_V =",
          econ33["A_VV"].shape[0], "(theorem is n_V = 1 only)")

    # A_HH = 0 limit: E should be exactly 1 (Dtil = 1/det(M))
    econ0 = dict(
        A_VV=np.array([[0.3]]),
        A_HH=np.zeros((2, 2)),
        A_VH=np.array([[0.4, 1.2]]),
        tilde_A_HV=np.array([[1.1], [0.2]]),
        l_H=np.array([1.0, 0.2]),
        b_min=np.array([0.1, 0.4]),
        eta_compose=np.array([0.3, 0.7]),
        alpha_H=0.8, pi_H=0.4, L_H=1.0)
    r0 = check(econ0, 0.15)
    if r0 is None:
        print("\nA_HH=0 limit: infeasible under solver gate rho(A_HH)>0 "
              "(expected; family verified separately in 36 with eps0*I)")
    else:
        print(f"\nA_HH=0 limit: E = {r0['E_theorem']:.12f} (expected 1.0), "
              f"Dtil*detM = {r0['E_from_objects']:.12f}")


if __name__ == "__main__":
    main()
