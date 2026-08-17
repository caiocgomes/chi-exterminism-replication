r"""
coord — verificação independente dos recordes profundos F14 (atk-amostral,
07-tripla-deep-records.json, seed 5050) pela régua do veredito:

  * solver canônico f0.solve_wa_convB (estrito e com max_outer=2000)
  * forma fechada (L4) vs FD multi-h {1e-3, 1e-4, 1e-5} + 1e-2/1e-6
  * gates de não-degeneração (r > 1e-6, min_q > 1e-3, chi em (0,1))
  * K_composite
  * cesta operacional (formulação do paper) — sinal por FD onde computar
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent

spec = importlib.util.spec_from_file_location(
    "f0", ATTACK / "25-round4-F0-dictionary.py")
f0 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f0)
spec = importlib.util.spec_from_file_location(
    "f1", ATTACK / "26-round4-F1-identities.py")
f1 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f1)
spec = importlib.util.spec_from_file_location(
    "f2", ATTACK / "27-round4-F2-census.py")
f2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f2)

GHOST = 1e-3
R_MIN = 1e-6
HS = (1e-2, 1e-3, 1e-4, 1e-5, 1e-6)


def solve(econ, eps, basket, max_outer):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, max_outer=max_outer,
                             **econ)


def fd_dots_manual(econ, eps, h, basket="linear", max_outer=400):
    """FD central com controle explícito do max_outer."""
    pi = econ["pi_H"]
    sp = solve({**econ, "pi_H": pi + h}, eps, basket, max_outer)
    sm = solve({**econ, "pi_H": pi - h}, eps, basket, max_outer)
    if sp is None or sm is None:
        return None
    return dict(Sdot_V=(sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h),
                Sdot_H=(sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h),
                chidot=(sp["chi"] - sm["chi"]) / (2 * h),
                rV_plus=sp["r_V"], rV_minus=sm["r_V"])


def check(name, rec, basket="linear", max_outer=400):
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in rec["econ"].items()}
    eps = rec["eps"]
    print(f"\n{'=' * 78}\n== {name}  (eps={eps}, basket={basket}, "
          f"max_outer={max_outer})")
    sol = solve(econ, eps, basket, max_outer)
    if sol is None:
        print("solver retornou None")
        return None
    print(f"residual: {sol['system_residual']:.3e}  "
          f"r_V = {sol['r_V']:.5f}  r_H = {sol['r_H']:.5f}  "
          f"chi = {sol['chi']:.6f}")
    q_shares = np.concatenate([sol["q_H"] / max(sol["q_H"].sum(), 1e-300),
                               sol["q_V"] / max(sol["q_V"].sum(), 1e-300)])
    b_H = sol["b_H"]
    print(f"min share q: {q_shares.min():.3e} (>1e-3: {q_shares.min() > GHOST})  "
          f"max_share(b_H): {b_H.max() / b_H.sum():.6f}  "
          f"composite: {(1.0 + sol['r_V']) * f0.spectral_radius(econ['A_VV']):.6f}")
    isK, kinfo = f2.in_K(sol, econ)
    print(f"in_K: {isK}  {kinfo}")

    if basket == "linear":
        cd = f2.closed_dots(sol, econ, eps)
        print(f"fechada: Sdot_V = {cd['Sdot_V']:.9e}  "
              f"Sdot_H = {cd['Sdot_H']:.9e}  chidot = {cd['chidot']:.9e}")
        print(f"  registro da frente: Sdot_V = {rec['Sdot_V']:.9e}  "
              f"Sdot_H = {rec['Sdot_H']:.9e}  chidot = {rec['chidot']:.9e}")
    else:
        cd = None
        print("fechada: n/d (L4 é da cesta linear)")

    for h in HS:
        fd = fd_dots_manual(econ, eps, h, basket=basket, max_outer=max_outer)
        if fd is None:
            print(f"h={h:.0e}: FD não resolveu (D_OUTER ou inviável)")
            continue
        line = (f"h={h:.0e}: Sdot_V = {fd['Sdot_V']:.9e}  "
                f"Sdot_H = {fd['Sdot_H']:.9e}  chidot = {fd['chidot']:.9e}")
        if cd is not None:
            line += (f"  |rel chidot| = "
                     f"{abs(f1.relerr(cd['chidot'], fd['chidot'])):.2e}")
        print(line)
    return cd


def main():
    recs = json.load(open(HERE.parent / "amostral" / "07-tripla-deep-records.json"))
    print("== (1) solver estrito (max_outer=400) — cesta linear ==")
    cds = {}
    for k, rec in recs.items():
        cds[k] = check(f"F14 recorde {k}", rec)

    print("\n== (2) mesmo, com max_outer=2000 (solver relaxado da frente) ==")
    for k, rec in recs.items():
        check(f"F14 recorde {k} — relaxado", rec, max_outer=2000)

    print("\n== (3) cesta operacional (formulação do paper), max_outer=2000 ==")
    for k, rec in recs.items():
        check(f"F14 recorde {k} — operacional", rec, basket="operational",
              max_outer=2000)

    print("\n== (4) gates: registros da frente ==")
    for k, rec in recs.items():
        print(f"  {k}: chi0={rec['chi0']:.4f} eps={rec['eps']} "
              f"rho_A_HH={rec['geom']['rho_A_HH']:.3f} "
              f"rho_A_VV={rec['geom']['rho_A_VV']:.3f} "
              f"max_share={rec['geom']['max_share']:.3f} "
              f"A_VH_row_ratio={rec['geom']['A_VH_row_ratio']:.0f}x")


if __name__ == "__main__":
    main()
