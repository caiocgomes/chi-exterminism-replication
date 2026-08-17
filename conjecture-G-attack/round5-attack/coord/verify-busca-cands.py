r"""
coord — verificação independente dos contraexemplos in-band do atk-busca
(round 5) pela régua do veredito: solver canônico WA Convention-B (F0 do
round 4) + FD multi-h (1e-3, 1e-4, 1e-5, 1e-6) + gates de não-degeneração
(r > 1e-6, razões de quantidade > 1e-3, chi em (0,1)) + K_composite.

Economias: rows 7, 13 e 20 de busca/violations-battery.jsonl (n=2, eps in
band, robustas na bateria do atk-busca). Cesta linear no base (igual à
busca); cands 7/13 também checados na cesta operacional (eq:bH-endogenous),
que é a formulação do thm:q8-restated do paper.

Solver: 25-round4-F0-dictionary.py (referência canônica do round 4).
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

# (seed, eps-alvo) das rows 7, 13, 20 e 21 da bateria
TARGETS = [
    (101, 0.1968, "CAND 7 (canal_a s101, in-band)"),
    (101, 0.1816, "CAND 13 (canal_a s101, in-band)"),
    (303, 0.1550, "POOLC S303 (canal_a s303, in-band)"),
    (202, 0.1200, "POOLC S202 (canal_a s202, in-band)"),
]


def load_targets():
    found = {}
    for line in open(HERE.parent / "busca" / "violations-battery.jsonl"):
        rec = json.loads(line)
        b = rec.get("battery")
        if not (isinstance(b, dict) and b):
            continue
        for seed, eps_t, label in TARGETS:
            if b["seed"] == seed and abs(b["eps"] - eps_t) < 1e-3:
                econ = {k: (np.array(v) if isinstance(v, list) else v)
                        for k, v in b["econ"].items()}
                found[(seed, eps_t)] = (econ, b["eps"], b, label)
    return found


def check(econ, eps, label, basket="linear", do_fd=True):
    print(f"\n{'=' * 78}\n== {label}  (eps={eps:.4f}, basket={basket})")
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, **econ)
    if sol is None:
        print("solver retornou None")
        return None
    print(f"sistema residual: {sol['system_residual']:.3e}")
    print(f"r_V = {sol['r_V']:.6f}  r_H = {sol['r_H']:.6f}  "
          f"(> 1e-6: {sol['r_V'] > R_MIN and sol['r_H'] > R_MIN})")
    print(f"chi = {sol['chi']:.8f}  (em (0,1): {0 < sol['chi'] < 1})")
    q_shares = np.concatenate([sol["q_H"] / max(sol["q_H"].sum(), 1e-300),
                               sol["q_V"] / max(sol["q_V"].sum(), 1e-300)])
    print(f"min share q_H/q_V: {q_shares.min():.6e}  (> 1e-3: {q_shares.min() > GHOST})")
    b_H = sol["b_H"]
    print(f"max_share(b_H): {b_H.max() / b_H.sum():.6f}  "
          f"composite (1+r_V)*rho(A_VV): "
          f"{(1.0 + sol['r_V']) * f0.spectral_radius(econ['A_VV']):.6f}")
    print(f"Sigma_V = {sol['Sigma_V']:.6e}  Sigma_H = {sol['Sigma_H']:.6e}")
    isK, kinfo = f2.in_K(sol, econ)
    print(f"in_K_composite: {isK}  {kinfo}")

    if basket == "linear":
        cd = f2.closed_dots(sol, econ, eps)
        print(f"fechada: Sdot_V = {cd['Sdot_V']:.9e}  Sdot_H = {cd['Sdot_H']:.9e}  "
              f"chidot = {cd['chidot']:.9e}")
    else:
        cd = None
        print("fechada: n/d (L4 é da cesta linear) — FD apenas")

    if do_fd:
        for h in (1e-3, 1e-4, 1e-5, 1e-6):
            fd = f2.fd_dots(econ, eps, h=h, basket=basket)
            if fd is None:
                print(f"h={h:.0e}: FD não resolveu")
                continue
            line = (f"h={h:.0e}: Sdot_V = {fd['Sdot_V']:.9e}  "
                    f"Sdot_H = {fd['Sdot_H']:.9e}  chidot = {fd['chidot']:.9e}")
            if cd is not None:
                line += (f"  |rel Sdot_V| = {abs(f1.relerr(cd['Sdot_V'], fd['Sdot_V'])):.2e}  "
                         f"|rel chidot| = {abs(f1.relerr(cd['chidot'], fd['chidot'])):.2e}")
            print(line)

    print("\n-- vereditos (fechada se linear, FD 1e-4 caso contrário) --")
    if cd is not None:
        sv, sh, ch = cd["Sdot_V"], cd["Sdot_H"], cd["chidot"]
    else:
        fd = f2.fd_dots(econ, eps, h=1e-4, basket=basket)
        sv, sh, ch = fd["Sdot_V"], fd["Sdot_H"], fd["chidot"]
    print(f"Lemma A (Sdot_V > 0): {'VIOLADO' if sv <= 0 else 'OK'} ({sv:.3e})")
    print(f"Lemma B (Sdot_H < 0): {'VIOLADO' if sh >= 0 else 'OK'} ({sh:.3e})")
    print(f"Q8 (chidot > 0): {'VIOLADO' if ch <= 0 else 'OK'} ({ch:.3e})")
    return dict(sv=sv, sh=sh, ch=ch, in_K=isK)


def main():
    found = load_targets()
    print("targets encontrados na bateria:", sorted(found.keys()))
    results = []
    for (seed, eps_t), (econ, eps, b, label) in found.items():
        print(f"\n>>> registro da bateria p/ {label}: eps={eps:.6f} "
              f"chidot={b['closed_form']['chidot']:.6e} verdict={b['verdict']}")
        results.append(check(econ, eps, label))
    print("\n== extras: cesta operacional (formulação do paper) ==")
    for (seed, eps_t), (econ, eps, b, label) in found.items():
        if seed == 303:
            continue
        check(econ, eps, f"{label} — operacional", basket="operational")

    n_viol = sum(1 for r in results if r and r["ch"] <= 0)
    print(f"\n== RESUMO: {n_viol}/3 candidatos in-band independentes violam Q8 "
          f"(chidot < 0) no solver canônico ==")


if __name__ == "__main__":
    main()
