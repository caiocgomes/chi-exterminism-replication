r"""
coord — certificação final do pacote poolD/T9 (atk-busca, 2026-08-16):

  1. Roundtrips c2deep/c2deep2 (encode->decode dos recordes F14):
     chidot/Sdot_H/D2/margin/danger reproduzidos com o solver canônico
     relaxado (tol=1e-10, max_outer=2000) e a redução F3 (29-round4).
  2. Teste de exatidão da redução: dSHLH_dc * alpha_H == Sdot_H (c = pi_H*alpha_H).
  3. FD multi-h {1e-3,1e-4,1e-5} nos roundtrips (chi e Sigma_H).
  4. Recordes F14 crus: FD nos 3 h canônicos com tol=1e-10 (a cláusula
     literal do T3 que faltava — o D_OUTER era artefato do gate tol=1e-13).
  5. Margem da redução também nos recordes crus (a hit estende ao
     ponto da convenção do paper?).
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"
AMOSTRAL = ATTACK / "round5-attack" / "amostral"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


f0 = load("f0", ATTACK / "25-round4-F0-dictionary.py")
f1 = load("f1", ATTACK / "26-round4-F1-identities.py")
f2 = load("f2", ATTACK / "27-round4-F2-census.py")
f3 = load("f3", ATTACK / "29-round4-F3-lemmaB.py")
s30 = load("s30", BUSCA / "30-r5-busca-solver.py")

HS = (1e-3, 1e-4, 1e-5)
FRONT = {
    "c2deep": dict(chidot=-1.4734e-2, Sdot_H=1.298e-2,
                   margin=-0.575, danger=3.78, D2=3.65e2),
    "c2deep2": dict(chidot=-2.4841e-2, Sdot_H=2.094e-2,
                    margin=-0.984, danger=6.47),
}


def solve(econ, eps, basket="linear", tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, tol=tol,
                             max_outer=max_outer, **econ)


def report(name, econ, eps, expect=None):
    sol = solve(econ, eps)
    if sol is None:
        print(f"\n== {name}: solver None")
        return
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    m, danger = ob["margin"], abs(ob["v"] * ob["Delta"]) / max(
        ob["D2"] * (ob["Ttil"] + ob["Om_eta"]), 1e-300)
    print(f"\n== {name}: r_V={sol['r_V']:.5f} res={sol['system_residual']:.1e}")
    print(f"  fechada: chidot={cd['chidot']:.6e} Sdot_V={cd['Sdot_V']:.6e} "
          f"Sdot_H={cd['Sdot_H']:.6e}")
    print(f"  redução F3: margin={m:+.4f} danger={danger:.2f} D2={ob['D2']:.3e} "
          f"dSHLH_dc={ob['dSHLH_dc']:+.4f}")
    exact = ob["dSHLH_dc"] * econ["alpha_H"]
    print(f"  exatidão: dSHLH_dc*alpha_H = {exact:+.6e} vs Sdot_H = "
          f"{cd['Sdot_H']:+.6e}  (relerr "
          f"{abs(f1.relerr(exact, cd['Sdot_H'])):.1e})")
    if expect:
        for k, v in expect.items():
            got = {"chidot": cd["chidot"], "Sdot_H": cd["Sdot_H"],
                   "margin": m, "danger": danger}.get(k)
            if got is not None:
                print(f"  frente {k}={v} vs coord {got:.6e} (relerr "
                      f"{abs(f1.relerr(v, got)):.1e})")
            elif k == "D2":
                print(f"  frente D2={v:.3e} vs coord {ob['D2']:.3e}")
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            print(f"  h={h:.0e}: FD n/d")
            continue
        fdc = (sp["chi"] - sm["chi"]) / (2 * h)
        fds = (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)
        print(f"  h={h:.0e}: FD chidot={fdc:.6e} (relerr "
              f"{abs(f1.relerr(cd['chidot'], fdc)):.1e}) | "
              f"FD Sdot_H={fds:.6e} (relerr "
              f"{abs(f1.relerr(cd['Sdot_H'], fds)):.1e})")


def main():
    recs = json.load(open(AMOSTRAL / "07-tripla-deep-records.json"))
    names = {"chidot": "c2deep", "Sdot_V": "c2deep2"}
    print("=" * 78)
    print("(1) ROUNDTRIPS (convenção do espaço de busca) — vs relatório da frente")
    for k, rec in recs.items():
        econ = {kk: (np.array(v) if isinstance(v, list) else v)
                for kk, v in rec["econ"].items()}
        z = s30.encode_econ(econ, rec["eps"], 2)
        econ2, eps2 = s30.decode_econ(z, 2)
        report(f"{names[k]} roundtrip", econ2, eps2, FRONT[names[k]])

    print("\n" + "=" * 78)
    print("(2) RECORDES CRUS F14 — FD nos 3 h canônicos com tol=1e-10 "
          "(cláusula literal do T3)")
    for k, rec in recs.items():
        econ = {kk: (np.array(v) if isinstance(v, list) else v)
                for kk, v in rec["econ"].items()}
        report(f"{names[k]} cru (tol=1e-10)", econ, rec["eps"])


if __name__ == "__main__":
    main()
