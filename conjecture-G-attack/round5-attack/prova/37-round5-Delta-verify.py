r"""
Round 5, atk-prova: independent verification of the Delta < 0 finding
(n_V=2) from the directed search (33-round5-Delta-search.py).

Economy: refined record of 33-round5-Delta-results.json (Delta = -10.35,
margin = +2.24, D2 = 124.7, eps = 0.15).

Checks:
  (0) F0 solver gates on the saved economy: chi in (0,1), r_H, r_V > 1e-6,
      Sigma_V/Sigma_H ratio in (1e-3, 1e3), spectral radii strict.
  (1) Independent recomputation of v, Ttil, Om_eta, Om_b, u1, u2, phm, kappa,
      D2, Delta, margin, dSHLH_dc DIRECTLY from the md formulas
      (29-round4-F3-lemmaB.md sec. 2), using only raw np.linalg objects on
      the solver output -- NOT the f3 module -- then comparison with
      f3.lemmaB_objects (agreement to ~1e-12 would rule out a transcription
      bug in either path).
  (2) Identity chain I-1 / I-2 / I-3 residuals on THIS economy.
  (3) eps-expansion form of Delta (md sec. 3) vs closed form.
  (4) End-to-end finite difference: solve the LINEAR-basket system at
      pi_H (1 +/- d), d = 1e-4, and compare the numerical derivative of
      Sigma_H/L_H w.r.t. c = pi_H*alpha_H against dSHLH_dc from the
      reduction. Pure solver path, zero identity machinery.
  (5) Danger ratio |v*Delta| / (D2*(Ttil+Om_eta)) -- how close margin is
      to 0. > 1 would mean Lemma B fails on this economy.

Run: .venv/bin/python 37-round5-Delta-verify.py
"""

from __future__ import annotations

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
spec = importlib.util.spec_from_file_location(
    "f3lemma", ATTACK / "29-round4-F3-lemmaB.py")
f3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f3)

GHOST_RATIO = 1e-3
R_MIN = 1e-6


def spectral_radius(A):
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def independent_objects(sol, econ, eps):
    """Delta/D2/margin straight from the md formulas, no f3 module."""
    A_VV, A_HH, A_VH, tHV = (econ["A_VV"], econ["A_HH"],
                             econ["A_VH"], econ["tilde_A_HV"])
    n_V, n_H = A_VV.shape[0], A_HH.shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    p_V, p_H, r_H, r_V, b_H = sol["p_V"], sol["p_H"], sol["r_H"], sol["r_V"], sol["b_H"]
    R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    Bhat = A_HH + eps * tHV @ R_V @ A_VH
    Btil = A_HH + eps * tHV @ W_V @ A_VH
    S_B = np.linalg.solve(I_H - (1.0 + r_H) * Bhat, I_H)
    Mtil = np.linalg.solve(I_H - Btil, I_H)
    Wdg = Bhat - Btil
    g = p_V @ A_VV @ R_V                       # 1 x n_V
    m = tHV @ R_V @ np.ones(n_V)               # n_H
    nu = econ["eta_compose"]
    delta = r_H / (1.0 + r_H)

    v = float(p_H @ nu)
    Ttil = float(econ["l_H"] @ Mtil @ nu)
    Om_eta = float(p_H @ Wdg @ Mtil @ nu)
    Om_b = float(p_H @ S_B @ Wdg @ Mtil @ b_H)
    u1 = float(p_H @ S_B @ b_H)
    u2 = float(g @ A_VH @ S_B @ b_H)
    phm = float(p_H @ S_B @ m)
    ge = float(g.sum())
    kappa = eps * (1.0 + r_H) * float(g @ A_VH @ S_B @ m) + ge
    D2 = u1 * kappa - (1.0 + r_H) * u2 * eps * phm

    term_pos = eps * phm * float(g @ A_VH @ Mtil @ b_H)
    exch = eps * (1.0 + r_H) * (
        phm * float(g @ A_VH @ S_B @ Wdg @ Mtil @ b_H)
        - float(g @ A_VH @ S_B @ m) * Om_b)
    term_neg = -ge * Om_b
    Delta = term_pos + exch + term_neg

    dSHLH_dc = -(Ttil + Om_eta) - v * Delta / D2
    margin = (Ttil + Om_eta) + v * Delta / D2
    return dict(v=v, Ttil=Ttil, Om_eta=Om_eta, Om_b=Om_b, u1=u1, u2=u2,
                phm=phm, ge=ge, kappa=kappa, D2=D2, term_pos=term_pos,
                exch=exch, term_neg=term_neg, Delta=Delta,
                dSHLH_dc=dSHLH_dc, margin=margin,
                R_V=R_V, W_V=W_V, S_B=S_B, Mtil=Mtil, Wdg=Wdg)


def expansion_form(sol, econ, eps, ob):
    """Delta = eps^2 { (Pe)(pH G y') + (1+rH)[(Pe)(Qz') - (Qe)(Pz')]
                       - (pH G e)(Pz') }   (md sec. 3)."""
    A_VV, A_VH, tHV = econ["A_VV"], econ["A_VH"], econ["tilde_A_HV"]
    p_H, r_H, r_V, b_H = sol["p_H"], sol["r_H"], sol["r_V"], sol["b_H"]
    n_V = A_VV.shape[0]
    e = np.ones(n_V)
    R_V, W_V, S_B, Mtil = ob["R_V"], ob["W_V"], ob["S_B"], ob["Mtil"]
    G = tHV @ R_V @ A_VV @ R_V                          # n_H x n_V
    yp = A_VH @ Mtil @ b_H                              # n_V
    zp = r_V * A_VV @ W_V @ yp                          # n_V
    P = (p_H @ S_B @ tHV @ R_V).flatten()               # n_V
    Q = (p_H @ G @ A_VH @ S_B @ tHV @ R_V).flatten()    # n_V
    Pe, Pz = float(P @ e), float(P @ zp)
    Qe, Qz = float(Q @ e), float(Q @ zp)
    pHGe = float(p_H @ G @ e)
    pHGy = float(p_H @ G @ yp)
    return eps ** 2 * (Pe * pHGy + (1.0 + r_H) * (Pe * Qz - Qe * Pz)
                       - pHGe * Pz), dict(Pe=Pe, Pz=Pz, Qe=Qe, Qz=Qz,
                                          pHGe=pHGe, pHGy=pHGy)


def finite_difference(sol, econ, eps, ob, d=1e-4):
    """d(Sigma_H/L_H)/dc via central difference, c = pi_H * alpha_H."""
    base = dict(econ)
    vals = {}
    for sgn in (-1.0, 0.0, 1.0):
        ec = dict(base)
        ec["pi_H"] = float(econ["pi_H"] * (1.0 + sgn * d))
        s = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **ec)
        assert s is not None and 0 < s["chi"] < 1, \
            f"solver failed at pi_H*(1{sgn:+g})"
        vals[sgn] = s["Sigma_H"] / econ["L_H"]
    num = (vals[1.0] - vals[-1.0]) / (2.0 * d * econ["pi_H"] * econ["alpha_H"])
    pred = ob["dSHLH_dc"]
    return num, pred, abs(num - pred) / max(abs(pred), 1e-12)


def main():
    rec = json.load(open(HERE / "33-round5-Delta-results.json"))
    econ_raw = rec["refined_record"]["econ"]
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in econ_raw.items()}
    eps = rec["refined_record"]["eps"]

    print("== (0) F0 gates ==")
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    assert sol is not None, "solver returned None on the saved economy"
    chi = sol["chi"]
    r_H, r_V = sol["r_H"], sol["r_V"]
    ratio = sol["Sigma_V"] / sol["Sigma_H"]
    print(f"chi = {chi:.6f}  (in (0,1): {0 < chi < 1})")
    print(f"r_H = {r_H:.6e}  r_V = {r_V:.6e}  (both > 1e-6: "
          f"{r_H > R_MIN and r_V > R_MIN})")
    print(f"Sigma_V/Sigma_H = {ratio:.4f}  (in (1e-3, 1e3): "
          f"{GHOST_RATIO < ratio < 1 / GHOST_RATIO})")
    rho_VV = spectral_radius(econ["A_VV"])
    B_HH = econ["A_HH"]
    rho_BH = spectral_radius(econ["A_HH"])
    print(f"rho(A_VV) = {rho_VV:.6f}  rho(A_HH) = {rho_BH:.6f} "
          f"(strict < 1: {rho_VV < 1 and rho_BH < 1})")

    print("\n== (1) independent recomputation vs f3 module ==")
    ob_i = independent_objects(sol, econ, eps)
    ob_f3 = f3.lemmaB_objects(sol, econ, eps)
    keys = ["v", "Ttil", "Om_eta", "Om_b", "u1", "u2", "phm", "ge", "kappa",
            "D2", "term_pos", "exch", "term_neg", "Delta", "dSHLH_dc",
            "margin"]
    worst = 0.0
    for k in keys:
        a, b = ob_i[k], ob_f3[k]
        rel = abs(a - b) / max(abs(b), 1e-12)
        worst = max(worst, rel)
    print(f"max relative disagreement: {worst:.3e}")
    print(f"Delta = {ob_i['Delta']:.8f}   (f3: {ob_f3['Delta']:.8f})")
    print(f"margin = {ob_i['margin']:.8f}   (f3: {ob_f3['margin']:.8f})")
    print(f"D2 = {ob_i['D2']:.8f}")
    print(f"components: term_pos = {ob_i['term_pos']:.6f}, "
          f"exch = {ob_i['exch']:.6f}, term_neg = {ob_i['term_neg']:.6f}")

    print("\n== (2) identity chain ==")
    res, _ = f3.identity_checks(sol, econ, eps)
    for k, r in res.items():
        print(f"  {k}: {r:.3e}")

    print("\n== (3) eps-expansion of Delta vs closed form ==")
    Delta_exp, comps = expansion_form(sol, econ, eps, ob_i)
    rel = abs(Delta_exp - ob_i["Delta"]) / max(abs(ob_i["Delta"]), 1e-12)
    print(f"Delta(expansion) = {Delta_exp:.8f}  closed = {ob_i['Delta']:.8f} "
          f"rel = {rel:.3e}")
    print(f"  P.e = {comps['Pe']:.6f}  P.z' = {comps['Pz']:.6f}  "
          f"Q.e = {comps['Qe']:.6f}  Q.z' = {comps['Qz']:.6f}  "
          f"pH.G.e = {comps['pHGe']:.6f}  pH.G.y' = {comps['pHGy']:.6f}")

    print("\n== (4) finite difference through the solver ==")
    num, pred, rel_fd = finite_difference(sol, econ, eps, ob_i)
    print(f"numerical d(Sigma_H/L_H)/dc = {num:.8f}")
    print(f"reduction prediction         = {pred:.8f}")
    print(f"relative agreement: {rel_fd:.3e}")

    print("\n== (5) danger ratio ==")
    danger = abs(ob_i["v"] * ob_i["Delta"]) / (ob_i["D2"] * (ob_i["Ttil"] + ob_i["Om_eta"]))
    print(f"v = {ob_i['v']:.6f},  Ttil + Om_eta = "
          f"{ob_i['Ttil'] + ob_i['Om_eta']:.6f}")
    print(f"|v*Delta| / (D2*(Ttil+Om_eta)) = {danger:.6f}   "
          f"(> 1 would mean margin < 0)")
    print(f"margin = {ob_i['margin']:.6f}  => Lemma B holds: "
          f"{ob_i['margin'] > 0}")


if __name__ == "__main__":
    main()
