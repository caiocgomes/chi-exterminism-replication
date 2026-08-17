r"""
coord — verificação independente do anúncio poolD/T9 (atk-busca, 2026-08-16):

  * T9 (margin < 0) HIT nos roundtrips dos recordes profundos F14
    (c2deep: chidot -1.4734e-2, Sdot_H +1.298e-2, margin -0.575;
     c2deep2: chidot -2.4841e-2, Sdot_H +2.094e-2, margin -0.984)
  * Convenção: encode->decode normaliza eta_compose para soma 1 e pisa
    entradas A_VH < exp(-6) — o roundtrip é OUTRO ponto do mesmo lobo,
    não o recorde F14. Este script quantifica o drift e confere os
    valores reportados com o solver canônico.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"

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
spec = importlib.util.spec_from_file_location(
    "s30", BUSCA / "30-r5-busca-solver.py")
s30 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s30)


def solve(econ, eps, basket="linear", max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket,
                             max_outer=max_outer, **econ)


def drift_report(name, econ_raw, econ_rt, eps_raw, eps_rt):
    print(f"\n-- {name}: drift encode->decode")
    eta_r, eta_t = econ_raw["eta_compose"], econ_rt["eta_compose"]
    print(f"  eta_compose: {np.round(eta_r, 6)} (sum {eta_r.sum():.5f}) "
          f"-> {np.round(eta_t, 6)} (sum {eta_t.sum():.5f})  "
          f"ratio 1/sum = {1.0 / eta_r.sum():.4f}")
    for key in ("A_VV", "A_HH", "A_VH", "tilde_A_HV", "l_H", "b_min"):
        d = np.abs(np.asarray(econ_rt[key]) - np.asarray(econ_raw[key])).max()
        print(f"  {key}: max |drift| = {d:.3e}")
    print(f"  alpha_H {econ_raw['alpha_H']:.6f} -> {econ_rt['alpha_H']:.6f} | "
          f"pi_H {econ_raw['pi_H']:.6f} -> {econ_rt['pi_H']:.6f} | "
          f"eps {eps_raw} -> {eps_rt}")


def main():
    recs = json.load(open(ATTACK / "round5-attack" / "amostral"
                          / "07-tripla-deep-records.json"))
    names = {"chidot": "c2deep", "Sdot_V": "c2deep2"}
    front = {"c2deep": dict(chidot=-1.4734e-2, Sdot_H=1.298e-2,
                            margin=-0.575, danger=3.78),
             "c2deep2": dict(chidot=-2.4841e-2, Sdot_H=2.094e-2,
                             margin=-0.984, danger=6.47)}
    for k, rec in recs.items():
        nm = names[k]
        econ = {kk: (np.array(v) if isinstance(v, list) else v)
                for kk, v in rec["econ"].items()}
        eps = rec["eps"]
        z = s30.encode_econ(econ, eps, 2)
        econ2, eps2 = s30.decode_econ(z, 2)
        drift_report(nm, econ, econ2, eps, eps2)

        for basket in ("linear", "operational"):
            sol = solve(econ2, eps2, basket=basket)
            if sol is None:
                print(f"  [{nm}, {basket}] solver None")
                continue
            cd = f2.closed_dots(sol, econ2, eps2)
            print(f"  [{nm}, {basket}] residual {sol['system_residual']:.2e} | "
                  f"Sdot_V {cd['Sdot_V']:.6e} | Sdot_H {cd['Sdot_H']:.6e} | "
                  f"chidot {cd['chidot']:.6e}")
            if basket == "linear":
                f = front[nm]
                print(f"  frente: chidot {f['chidot']:.6e} (relerr "
                      f"{abs(f1.relerr(f['chidot'], cd['chidot'])):.1e}), "
                      f"Sdot_H {f['Sdot_H']:.6e} (relerr "
                      f"{abs(f1.relerr(f['Sdot_H'], cd['Sdot_H'])):.1e})")
                # FD multi-h para o roundtrip
                for h in (1e-3, 1e-4, 1e-5):
                    sp = solve({**econ2, "pi_H": econ2["pi_H"] + h}, eps2,
                               basket=basket)
                    sm = solve({**econ2, "pi_H": econ2["pi_H"] - h}, eps2,
                               basket=basket)
                    if sp is None or sm is None:
                        print(f"    h={h:.0e}: FD n/d")
                        continue
                    fdc = (sp["chi"] - sm["chi"]) / (2 * h)
                    fds = (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)
                    print(f"    h={h:.0e}: FD chidot {fdc:.6e} (relerr "
                          f"{abs(f1.relerr(cd['chidot'], fdc)):.1e}) | "
                          f"FD Sdot_H {fds:.6e} (relerr "
                          f"{abs(f1.relerr(cd['Sdot_H'], fds)):.1e})")


if __name__ == "__main__":
    main()
