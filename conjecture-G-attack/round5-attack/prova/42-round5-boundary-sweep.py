r"""
Round 5, atk-prova: boundary sweep on the Delta < 0 economy (33 refined).

Question: can margin = (Ttil+Om_eta) + v*Delta/D2 cross zero by pushing the
near-boundary structure further? Scale A_HH up toward rho((1+r_H) Bhat) -> 1
(Delta < 0 was driven by S_B blow-up via Omega_b) and track the signed ratio
rho_s = v*Delta/(D2*(Ttil+Om_eta)). If rho_s -> -infinity as the boundary is
approached, margin < 0 is reachable; if rho_s saturates (or margin rises),
there is a structural barrier and Lemma B is safe on this route.

Also sweep the coupling scale (A_VH, tilde_A_HV) up and down.

Run: .venv/bin/python 42-round5-boundary-sweep.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, ATTACK / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f3 = _load("f3lemma", "29-round4-F3-lemmaB.py")

GHOST_RATIO = 1e-3
R_MIN = 1e-6


def spectral_radius(A):
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def evaluate(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0.0 < sol["chi"] < 1.0):
        return None, None
    if sol["r_H"] < R_MIN or sol["r_V"] < R_MIN:
        return None, None
    ratio = sol["Sigma_V"] / sol["Sigma_H"]
    if not (GHOST_RATIO < ratio < 1.0 / GHOST_RATIO):
        return None, None
    ob = f3.lemmaB_objects(sol, econ, eps)
    return sol, ob


def row(lam_AHH, lam_coup, sol, ob, eps):
    base = ob["Ttil"] + ob["Om_eta"]
    rho_s = ob["v"] * ob["Delta"] / (ob["D2"] * base)
    B_HH = spectral_radius(econ["A_HH"])
    # spectral distance to the H resolvent boundary
    rH = sol["r_H"]
    Bhat = econ["A_HH"] + eps * econ["tilde_A_HV"] @ np.linalg.solve(
        np.eye(econ["A_VV"].shape[0])
        - (1 + sol["r_V"]) * econ["A_VV"],
        np.eye(econ["A_VV"].shape[0])) @ econ["A_VH"]
    delta = 1.0 - (1.0 + rH) * spectral_radius(Bhat)
    return dict(lam_AHH=lam_AHH, lam_coup=lam_coup, chi0=sol["chi"],
                rH=rH, rho_AHH=B_HH, delta=delta, D2=ob["D2"],
                Delta=ob["Delta"], base=base, v=ob["v"],
                rho_s=rho_s, margin=ob["margin"])


if __name__ == "__main__":
    rec = json.load(open(HERE / "33-round5-Delta-results.json"))
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in rec["refined_record"]["econ"].items()}
    eps = rec["refined_record"]["eps"]

    print("== A_HH sweep toward the boundary ==")
    print(f"{'lam':>6} {'delta':>10} {'D2':>10} {'Delta':>10} "
          f"{'base':>8} {'rho_s':>8} {'margin':>10}")
    for lam in (0.5, 0.8, 0.95, 1.0, 1.02, 1.04, 1.06, 1.08, 1.10, 1.12,
                1.14, 1.16, 1.18, 1.20):
        ec = dict(econ)
        ec["A_HH"] = econ["A_HH"] * lam
        sol, ob = evaluate(ec, eps)
        if ob is None:
            print(f"{lam:6.2f}  infeasible")
            continue
        r = row(lam, 1.0, sol, ob, eps)
        print(f"{r['lam_AHH']:6.2f} {r['delta']:10.3e} {r['D2']:10.3f} "
              f"{r['Delta']:10.3f} {r['base']:8.4f} {r['rho_s']:8.4f} "
              f"{r['margin']:10.6f}")

    print("\n== coupling sweep (A_VH, tilde_A_HV scaled together) ==")
    for lam in (0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0):
        ec = dict(econ)
        ec["A_VH"] = econ["A_VH"] * lam
        ec["tilde_A_HV"] = econ["tilde_A_HV"] * lam
        sol, ob = evaluate(ec, eps)
        if ob is None:
            print(f"{lam:6.2f}  infeasible")
            continue
        r = row(1.0, lam, sol, ob, eps)
        print(f"{r['lam_coup']:6.2f} {r['delta']:10.3e} {r['D2']:10.3f} "
              f"{r['Delta']:10.3f} {r['base']:8.4f} {r['rho_s']:8.4f} "
              f"{r['margin']:10.6f}")
