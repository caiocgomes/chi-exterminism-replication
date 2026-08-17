r"""
coord — arbitragem do anuncio poolD K-PROBE (atk-busca, 16/08/2026):
"Q8 condicional em K VIOLADO — 9 violacoes in-K, 8 verificadas (FD 3 h)".

Regua do coord (inviolavel):
  * reproducao no solver canonico WA (bloco F0 solve_wa_convB),
  * multi-h {1e-3, 1e-4, 1e-5},
  * nao-degenerado (r > 1e-6, razoes de quantidade > 1e-3, 0 < chi < 1),
  * K_composite oficial (27-round4-F2-census.py:200-201) com TRES clausulas:
      chi >= 0.40  AND  max_share(b_H) <= 0.85  AND  (1+r_V)*rho(A_VV) <= 0.85.

O probe 40-r5-busca-kprobe.py gateia apenas max_share (e eps na banda); a
clausula chi e checada post-hoc e a terceira clausula (composite) NAO entra
no gate. Com r_V ~ 6-10 reportados, a terceira clausula exige
rho(A_VV) <= 0.85/(1+r_V) ~ 0.07-0.12 — o ponto decisivo da arbitragem.

Run: .venv/bin/python verify-kprobe-K.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


f0 = load("f0", ATTACK / "25-round4-F0-dictionary.py")
f1 = load("f1", ATTACK / "26-round4-F1-identities.py")
f2 = load("f2", ATTACK / "27-round4-F2-census.py")
f3 = load("f3", ATTACK / "29-round4-F3-lemmaB.py")

HS = (1e-3, 1e-4, 1e-5)


def solve(econ, eps, basket="linear", tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, tol=tol,
                             max_outer=max_outer, **econ)


def audit(sol, econ, eps):
    b_H = sol["b_H"]
    max_share = float(b_H.max() / b_H.sum())
    composite = (1.0 + sol["r_V"]) * float(f0.spectral_radius(econ["A_VV"]))
    in_K = (sol["chi"] >= 0.40 and max_share <= 0.85 and composite <= 0.85)
    return dict(chi=float(sol["chi"]), max_share=max_share,
                composite=composite, in_K=in_K,
                r_V=float(sol["r_V"]), r_H=float(sol["r_H"]),
                min_q=float(sol["q_H"].min() / sol["q_H"].sum()),
                res=float(sol["system_residual"]))


def main():
    print("=" * 92)
    print("K-PROBE — verificacao independente do coord (canonico F0, "
          "tol=1e-10, max_outer=2000)")
    print("=" * 92)
    n_inK = 0
    for i in range(1, 9):
        d = json.load(open(BUSCA / f"kprobe-kviol-econ-{i}.json"))
        econ = {k: (np.array(v) if isinstance(v, list) else v)
                for k, v in d["econ"].items()}
        eps = d["eps"]
        sol = solve(econ, eps)
        if sol is None:
            print(f"\n[{i}] solver None — NAO REPRODUZIDO")
            continue
        au = audit(sol, econ, eps)
        cd = f2.closed_dots(sol, econ, eps)
        ob = f3.lemmaB_objects(sol, econ, eps)
        ms_ok = au["max_share"] <= 0.85
        chi_ok = au["chi"] >= 0.40
        comp_ok = au["composite"] <= 0.85
        eps_ok = 0.10 <= eps <= 0.20
        deg_ok = (au["r_V"] > 1e-6 and au["min_q"] > 1e-3
                  and 0.0 < au["chi"] < 1.0)
        fd = {}
        fd_all_neg = True
        for h in HS:
            sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
            sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
            if sp is None or sm is None:
                fd[h] = None
                fd_all_neg = False
                continue
            fd[h] = (sp["chi"] - sm["chi"]) / (2 * h)
            fd_all_neg = fd_all_neg and fd[h] < 0
        rel = min((abs(f1.relerr(cd["chidot"], v)) for v in fd.values()
                   if v is not None), default=float("nan"))
        verdict = "EM-K" if (au["in_K"] and eps_ok and deg_ok
                             and fd_all_neg) else "FORA-DE-K/NAO-COMPUTA"
        if au["in_K"] and eps_ok and deg_ok and fd_all_neg:
            n_inK += 1
        print(f"\n[{i}] eps={eps:.4f} r_V={au['r_V']:.4f} "
              f"r_H={au['r_H']:.4f} res={au['res']:.1e}")
        print(f"  K: chi={au['chi']:.4f} ({'OK' if chi_ok else 'FALHA'}) | "
              f"ms={au['max_share']:.4f} ({'OK' if ms_ok else 'FALHA'}) | "
              f"composite=(1+r_V)*rho(A_VV)={au['composite']:.4f} "
              f"({'OK' if comp_ok else 'FALHA'}) | eps "
              f"({'OK' if eps_ok else 'FALHA'}) -> {verdict}")
        print(f"  degeneracao: min_q={au['min_q']:.3e} "
              f"({'OK' if au['min_q'] > 1e-3 else 'DEGENERADO'})")
        print(f"  mecanismo: Sdot_V={cd['Sdot_V']:+.4e} "
              f"Sdot_H={cd['Sdot_H']:+.4e} margin={ob['margin']:+.4e} "
              f"D2={ob['D2']:.3e}")
        print(f"  frente: chidot={d['chidot']:+.6e} "
              f"vs coord closed {cd['chidot']:+.6e} (relerr "
              f"{abs(f1.relerr(d['chidot'], cd['chidot'])):.1e})")
        print(f"  FD: " + " | ".join(
            f"h={h:.0e}: {v:+.6e}" + (" <0 OK" if (v is not None and v < 0)
                                      else " n/d" if v is None else " POS")
            for h, v in fd.items()) + f"  (relerr vs closed: {rel:.1e})")
    print(f"\n== TOTAL: {n_inK}/8 violacoes EM-K (K_composite oficial, "
          f"3 clausulas) reprodutidas no canonico")


if __name__ == "__main__":
    main()
