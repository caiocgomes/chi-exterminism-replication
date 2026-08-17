r"""
coord — adjudicacao do recorde -43.5 (entry 144, c2deep2 s101, poolD):

O atk-busca reportou o recorde de profundidade do round: chidot_closed =
-43.48258548 (4 ordens acima dos F14), tripla (Sdot_V < 0, Sdot_H > 0,
chidot < 0), D2 = 9305 > 0, chi = 0.3398 (fora de K por (c)), FD
1e-4/1e-5 convergindo monotonico; h=1e-3 indisponivel porque pi_H = 3.76e-4
< 1e-3 (passo negativo cruza a fronteira de dominio do decoder, nao a
fronteira economica). Suspeita de artefato de normalizacao de eta foi
descartada pela frente (decode(z) == econ campo a campo, max|diff| = 0.0;
eta soma 1 por construcao).

Regua do coord (inviolavel): reproducao no solver canonico WA (bloco F0),
multi-h {1e-3, 1e-4, 1e-5}, nao-degenerado (r > 1e-6, razoes > 1e-3,
0 < chi < 1). Aqui: decodifico eu mesmo do z, resolvo no F0 com o gate do
round-5, recalculo closed + FD nos 3 h (com a ressalva de dominio), FD na
cesta operacional, e avalio as 3 clausulas de K (paper def:K-composite)
+ composite do censo.

Run: .venv/bin/python verify-entry144-K.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"

HS = (1e-3, 1e-4, 1e-5)
GRID = (0.10, 0.25, 0.50, 0.75, 0.90)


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


def find_entry144():
    with open(BUSCA / "violations-battery.jsonl") as f:
        for line in f:
            r = json.loads(line)
            b = r.get("battery", {})
            cd = b.get("closed_form", {}).get("chidot")
            if (b.get("seed") == 101 and r.get("strategy") == "c2deep2"
                    and cd is not None and abs(cd - (-43.48)) < 0.02):
                return r
    raise SystemExit("entry 144 nao encontrado no violations-battery.jsonl")


def solve(econ, eps, basket="linear", tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, tol=tol,
                             max_outer=max_outer, **econ)


def audit(sol, econ, eps):
    b_H = sol["b_H"]
    max_share = float(b_H.max() / b_H.sum())
    composite = (1.0 + sol["r_V"]) * float(f0.spectral_radius(econ["A_VV"]))
    return dict(chi=float(sol["chi"]), max_share=max_share,
                composite=composite, r_V=float(sol["r_V"]),
                r_H=float(sol["r_H"]), min_q=float(sol["q_H"].min()
                                                   / sol["q_H"].sum()),
                res=float(sol["system_residual"]))


def grid_clause(econ, eps):
    """Clausula (a) de def:K-composite: viabilidade estendida — converge
    em >= 4/5 pontos do grid pi_H com r > 1e-6, chi in (0.001, 0.999),
    razoes de quantidade > 1e-3."""
    n_ok = 0
    status = []
    for g in GRID:
        s = solve({**econ, "pi_H": g}, eps)
        if s is None:
            status.append("None")
            continue
        b_H = s["b_H"]
        ok = (s["r_H"] > 1e-6 and s["r_V"] > 1e-6
              and 0.001 < s["chi"] < 0.999
              and float(b_H.min() / b_H.sum()) > 1e-3)
        status.append("OK" if ok else "fora")
        n_ok += int(ok)
    return n_ok, status


def main():
    r = find_entry144()
    b = r["battery"]
    print("=" * 92)
    print("ENTRY 144 (c2deep2 s101) — verificacao independente do coord")
    print("=" * 92)
    print(f"frente: chidot_closed = {b['closed_form']['chidot']:.10f} "
          f"(Sdot_V {b['closed_form']['Sdot_V']:.4f}, "
          f"Sdot_H {b['closed_form']['Sdot_H']:.4f}, "
          f"D2 {b['closed_form']['D2']:.2f})")
    print(f"frente: chi={b['chi']:.6f} eps={b['eps']:.6f} "
          f"r_V={b['r_V']:.4f} r_H={b['r_H']:.4f} "
          f"verdict={b['verdict']} fd={b['fd_chidot']}")

    # 1) decode independente do z
    z = np.array(r["z"])
    econ, eps = s30.decode_econ(z, 2)
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    print(f"\n[1] decode(z) vs battery.econ: max|diff| = {max(diffs):.2e} "
          f"({len(diffs)} campos; eta soma {econ['eta_compose'].sum():.6f}; "
          f"pi_H = {econ['pi_H']:.4e})")

    # 2) solucao canonica independente
    sol = solve(econ, eps)
    if sol is None:
        print("[2] F0 NAO CONVERGE — recorde NAO REPRODUZIDO"); return
    au = audit(sol, econ, eps)
    deg = (au["r_V"] > 1e-6 and au["r_H"] > 1e-6 and au["min_q"] > 1e-3
           and 0.0 < au["chi"] < 1.0)
    print(f"[2] F0 converge: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} "
          f"res={au['res']:.1e} min_q={au['min_q']:.3e} "
          f"chi={au['chi']:.6f} -> {'NAO-DEGENERADO' if deg else 'DEGENERADO'}")

    # 3) closed forms
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rel_closed = abs(f1.relerr(b["closed_form"]["chidot"], cd["chidot"]))
    print(f"[3] closed coord: chidot={cd['chidot']:+.10f} "
          f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f} "
          f"D2={cd['D2']:.2f}")
    print(f"    vs frente: relerr {rel_closed:.1e}")
    print(f"    Lemma B: margin={ob['margin']:+.4f} D2={ob['D2']:.2f} "
          f"rho_s={ob['v'] * ob['Delta'] / (ob['D2'] * (ob['Ttil'] + ob['Om_eta'])):.4f}")

    # 4) FD canonico nos 3 h (chi + Sigma_H)
    print("[4] FD central (canonico F0):")
    for h in HS:
        for which, name in (("chi", "chi"), ("Sigma_H", "Sdot_H")):
            sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
            sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
            if sp is None or sm is None:
                side = "sp None" if sp is None else "sm None"
                if h == 1e-3 and sm is None:
                    print(f"  h={h:.0e} {name}: n/d (sm None — passo -h "
                          f"cruza pi_H=0; dominio, nao economia)  [+{h}: "
                          f"chi={sp['chi']:.4f} se sp OK]")
                else:
                    print(f"  h={h:.0e} {name}: n/d ({side})")
                continue
            fdv = (sp[which] - sm[which]) / (2 * h)
            print(f"  h={h:.0e} {name}: {fdv:+.6f}")

    # 5) cesta operacional: FD
    print("[5] cesta operacional do paper (FD chi):")
    for h in (1e-4, 1e-5):
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps, basket="operational")
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps, basket="operational")
        if sp is None or sm is None:
            print(f"  h={h:.0e}: n/d")
            continue
        fdop = (sp["chi"] - sm["chi"]) / (2 * h)
        print(f"  h={h:.0e}: {fdop:+.6f}")

    # 6) clausulas de K
    n_ok, status = grid_clause(econ, eps)
    ms_ok = au["max_share"] <= 0.85
    chi_ok = au["chi"] >= 0.40
    comp_ok = au["composite"] <= 0.85
    print(f"[6] K_composite:")
    print(f"    (a) grid pi_H {GRID}: viabilidade {n_ok}/5 {status} "
          f"(exige >= 4/5) -> {'OK' if n_ok >= 4 else 'FALHA'}")
    print(f"    (b) max_share(b_H) = {au['max_share']:.4f} -> "
          f"{'OK' if ms_ok else 'FALHA'} (<= 0.85)")
    print(f"    (c) chi_0 = {au['chi']:.4f} -> {'OK' if chi_ok else 'FALHA'} "
          f"(>= 0.40)")
    print(f"    census composite (1+r_V)*rho(A_VV) = {au['composite']:.4f} "
          f"-> {'OK' if comp_ok else 'FALHA'} (<= 0.85)")
    n_clauses = sum([n_ok >= 4, ms_ok, chi_ok, comp_ok])
    print(f"    -> {n_clauses}/4 clausulas satisfeitas; "
          f"{'EM-K' if n_clauses == 4 else 'FORA-DE-K'}")
    print(f"    eps={eps:.4f} in-band [0.10, 0.20]: "
          f"{'OK' if 0.10 <= eps <= 0.20 else 'FALHA'}")


if __name__ == "__main__":
    main()
