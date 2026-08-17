"""Sanity check: load primitives from JSON, build Economy, compute dchi/dpi_H.

Esperado sob solver corrigido (F1/F4/bracket conforme apêndice):
dchi/dpi_H ~ +2.6e-4, chi_0 ~ 9.3e-4 em pi_H = 0.9799.
O valor histórico -2.31 era artefato da convenção F1 inconsistente
(fator (1+r_V) extra no RHS); ver paper-en-part2.tex sec:solver-correction.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from adversarial_search import (  # noqa: E402
    Economy, solve_full, compute_dchi_dpi, viability_check,
)


def load_primitives(path: Path) -> dict:
    with path.open() as f:
        return json.load(f)


def primitives_to_economy(p: dict) -> Economy:
    return Economy(
        A_VV=np.array(p["A_VV"]),
        A_HH=np.array(p["A_HH"]),
        A_VH=np.array(p["A_VH"]),
        tilde_A_HV=np.array(p["tilde_A_HV"]),
        tilde_l_V=np.array(p["tilde_l_V"]),
        l_H=np.array(p["l_H"]),
        b_min=np.array(p["b_min"]),
        eta_compose=np.array(p["eta_compose"]),
        alpha_H=float(p["alpha_H"]),
        q_H=np.array(p["q_H"]),
        q_V=np.array(p["q_V"]),
        lambda_V=float(p["lambda_V"]),
    )


def main():
    json_path = HERE / "near_miss_C_2x2.json"
    p = load_primitives(json_path)
    econ = primitives_to_economy(p)
    eta = float(p["eta"])
    eps = float(p["eps"])
    pi_H = float(p["pi_H_decoded"])

    print(f"=== Sanity check ===")
    print(f"pi_H_decoded = {pi_H:.6f}")
    print(f"eta = {eta}, eps = {eps:.6f}")
    print(f"rho_VV = {p['rho_VV']:.6f}, rho_HH = {p['rho_HH']:.6f}")
    print(f"q_V ratio = {econ.q_V.min()/econ.q_V.max():.6e}")
    print(f"q_H ratio = {econ.q_H.min()/econ.q_H.max():.6e}")
    print(f"b_min = {econ.b_min}")
    print(f"b_min ratio = {econ.b_min.min()/econ.b_min.max():.6e}")

    # Recompute q_V via material balance
    A_VV = econ.A_VV; A_VH = econ.A_VH
    q_V_recomp = np.linalg.solve(np.eye(2) - A_VV, A_VH @ econ.q_H)
    print(f"q_V from JSON: {econ.q_V}")
    print(f"q_V recomputed (I-AVV)^-1 AVH q_H: {q_V_recomp}")
    print(f"||q_V_diff|| = {np.linalg.norm(econ.q_V - q_V_recomp):.6e}")

    # baseline solve at pi_H_decoded
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        print("BASELINE SOLVE FAILED")
        return
    print(f"\n=== Baseline at pi_H={pi_H:.4f} ===")
    print(f"chi = {sol0['chi']:.6f}")
    print(f"r_V = {sol0['r_V']:.6f}, r_H = {sol0['r_H']:.6f}")
    print(f"Sigma_V = {sol0['Sigma_V']:.6f}, Sigma_H = {sol0['Sigma_H']:.6f}")

    # dchi/dpi_H at pi_H_decoded
    for h in [1e-3, 1e-4, 1e-5, 1e-6]:
        dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H, h=h)
        print(f"dchi/dpi_H @ h={h:.0e}: {dchi}")

    # Also at exactly 0.98
    pi_H_target = 0.98
    sol_alt = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H_target)
    if sol_alt is not None:
        dchi_alt, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H_target, h=1e-4)
        print(f"\n=== Baseline at pi_H={pi_H_target} ===")
        print(f"chi = {sol_alt['chi']:.6f}")
        print(f"dchi/dpi_H @ h=1e-4: {dchi_alt}")

    # Viability check
    ok, info = viability_check(econ, eta, eps)
    print(f"\n=== Viability check ===")
    print(f"OK: {ok}")
    print(f"Info: {info}")


if __name__ == "__main__":
    main()
