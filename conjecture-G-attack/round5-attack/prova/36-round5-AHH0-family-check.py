r"""Verify the analytic claim: with A_HH = 0 (n_V=1, n_H=2), D2/g = 1/(1-T)
exactly, T = eps R_V (1+r_H)(alpha*gamma + beta*delta). Numeric check with
tiny-but-positive A_HH (solver requires rho_HH > 0)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

ATTACK = Path(__file__).resolve().parent.parent.parent

spec = importlib.util.spec_from_file_location(
    "f0dict", ATTACK / "25-round4-F0-dictionary.py")
f0 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f0)


def main():
    for eps0 in (1e-3, 1e-4):
        for seed in (1, 2, 3):
            rng = np.random.default_rng(seed)
            gamma, delta = rng.uniform(0.3, 2.5), rng.uniform(0.0, 0.15)
            alpha, beta = rng.uniform(0.0, 0.15), rng.uniform(0.3, 2.5)
            econ = dict(
                A_VV=np.array([[rng.uniform(0.05, 0.5)]]),
                A_HH=eps0 * np.eye(2),
                A_VH=np.array([[alpha, beta]]),
                tilde_A_HV=np.array([[gamma], [delta]]),
                l_H=np.array([rng.uniform(0.4, 2.0), rng.uniform(0.01, 0.25)]),
                b_min=np.array([10 ** rng.uniform(-4, -1.5),
                                rng.uniform(0.3, 1.5)]),
                eta_compose=np.array([0.0, 1.0]),
                alpha_H=float(rng.uniform(0.2, 1.5)),
                pi_H=float(rng.uniform(0.05, 0.9)), L_H=1.0)
            sol = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econ)
            if sol is None:
                print(f"eps0={eps0} seed={seed}: infeasible")
                continue
            pV, pH, rH, bH = sol["p_V"], sol["p_H"], sol["r_H"], sol["b_H"]
            aVV = econ["A_VV"][0, 0]
            RV = 1.0 / (1.0 - (1.0 + sol["r_V"]) * aVV)
            m = np.array([gamma, delta]) * RV
            AVH = np.array([[alpha, beta]])
            tHV = np.array([[gamma], [delta]])
            SB = np.linalg.inv(np.eye(2) - (1 + rH) *
                               (econ["A_HH"] + 0.15 * (tHV * RV) @ AVH))
            g = float((pV * aVV * RV).item())
            gmat = np.array([[g]])
            u1 = float((pH @ SB @ bH).item())
            phm = float((pH @ SB @ m).item())
            u2 = float((gmat @ AVH @ SB @ bH).item())
            kappa = 0.15 * (1 + rH) * float((gmat @ AVH @ SB @ m).item()) + g
            D2 = float(u1 * kappa - (1 + rH) * u2 * 0.15 * phm)
            T = float(0.15 * RV * (1 + rH) * (alpha * gamma + beta * delta))
            print(f"eps0={eps0} seed={seed}: D2/g = {D2/g:.6f}  1/(1-T) = "
                  f"{1/(1-T):.6f}  diff = {D2/g - 1/(1-T):.2e}")


if __name__ == "__main__":
    main()
