r"""
coord — verificação independente do F07 (violação de Lemma A + Q8 fora de K)
pela régua do veredito: solver canônico + FD multi-h (1e-3, 1e-4, 1e-5) +
gates de não-degeneração (r > 1e-6, razões de quantidade > 1e-3, chi em (0,1)).

A economia vem de amostral/06-negative-verification.json (serializada pelo
protocolo 06 do atk-amostral). Solver: 25-round4-F0-dictionary.py (cópia
amostral conferida idêntica ao original do round 4).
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


def main():
    rec = json.load(open(HERE.parent / "amostral" / "06-negative-verification.json"))
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in rec["econ"].items()}
    eps = rec["found"]["eps"]

    print("== (0) solver canônico (f0.solve_wa_convB, cesta linear) ==")
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    assert sol is not None, "solver retornou None"
    print(f"residual do sistema: {sol['system_residual']:.3e}")
    print(f"r_V = {sol['r_V']:.6f}  r_H = {sol['r_H']:.6f}  "
          f"(> 1e-6: {sol['r_V'] > R_MIN and sol['r_H'] > R_MIN})")
    print(f"chi = {sol['chi']:.8f}  (em (0,1): {0 < sol['chi'] < 1})")
    print(f"Sigma_V = {sol['Sigma_V']:.6e}  Sigma_H = {sol['Sigma_H']:.6e}")

    print("\n== (1) gates de não-degeneração ==")
    q_shares = np.concatenate([sol["q_H"] / max(sol["q_H"].sum(), 1e-300),
                               sol["q_V"] / max(sol["q_V"].sum(), 1e-300)])
    print(f"min share q_H/q_V: {q_shares.min():.6e}  (> 1e-3: {q_shares.min() > GHOST})")
    b_H = sol["b_H"]
    print(f"max_share(b_H): {b_H.max() / b_H.sum():.6f}")
    print(f"rho(A_VV): {f0.spectral_radius(econ['A_VV']):.6f}")
    print(f"b_min min: {econ['b_min'].min():.6f} (zero? {(econ['b_min'] == 0).any()})")
    print(f"pi_H = {econ['pi_H']:.6f}  alpha_H = {econ['alpha_H']:.6f} "
          f"(clips: {econ['pi_H'] <= 0.0101 or econ['pi_H'] >= 0.99 or econ['alpha_H'] <= 0.0101})")

    print("\n== (2) forma fechada vs FD multi-h (régua: 1e-3, 1e-4, 1e-5) ==")
    cd = f2.closed_dots(sol, econ, eps)
    print(f"fechada:  Sdot_V = {cd['Sdot_V']:.9e}  Sdot_H = {cd['Sdot_H']:.9e}  "
          f"chidot = {cd['chidot']:.9e}")
    for h in (1e-3, 1e-4, 1e-5, 1e-6):
        fd = f2.fd_dots(econ, eps, h=h, basket="linear")
        if fd is None:
            print(f"h={h:.0e}: FD não resolveu")
            continue
        print(f"h={h:.0e}: Sdot_V = {fd['Sdot_V']:.9e}  chidot = {fd['chidot']:.9e}  "
              f"|rel Sdot_V| = {abs(f1.relerr(cd['Sdot_V'], fd['Sdot_V'])):.2e}  "
              f"|rel chidot| = {abs(f1.relerr(cd['chidot'], fd['chidot'])):.2e}  "
              f"sinal Sdot_V: {fd['Sdot_V'] < 0}, sinal chidot: {fd['chidot'] < 0}")

    print("\n== (3) K_composite ==")
    isK, kinfo = f2.in_K(sol, econ)
    print(f"in_K: {isK}   {kinfo}")

    print("\n== (4) vereditos ==")
    print(f"Lemma A (Sdot_V > 0): {'VIOLADO' if cd['Sdot_V'] <= 0 else 'OK'} "
          f"({cd['Sdot_V']:.3e})")
    print(f"Lemma B (Sdot_H < 0): {'VIOLADO' if cd['Sdot_H'] >= 0 else 'OK'} "
          f"({cd['Sdot_H']:.3e})")
    print(f"Q8 (chidot > 0): {'VIOLADO' if cd['chidot'] <= 0 else 'OK'} "
          f"({cd['chidot']:.3e})")


if __name__ == "__main__":
    main()
