r"""
coord — verificacao independente (1) do grid (a) 5/5 das F14 via econ JSON
(54-r5-f14-econs.json — a ancora correta, z nao alcanca a familia) e (2) dos
recordes novos 0b 368 (margin -84.61) e 0b 369 (margin -87.00, (a) 3/5).

Regua do coord: reproducao no solver canonico WA (F0, tol 1e-10,
max_outer 2000), closed relerr 0.0 (chidot E margem), FD 3 h, nao-degenerado,
clausulas de K, persistencia in-domain (pi_H >= 0.10).

Run: .venv/bin/python verify-f14-and-new-records.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"

GRID = (0.10, 0.25, 0.50, 0.75, 0.90)
IN_DOMAIN_PTS = (0.10, 0.12, 0.15, 0.20)
HS = (1e-3, 1e-4, 1e-5)

prev = importlib.util.spec_from_file_location(
    "verify_prev", HERE / "verify-batch2-preview.py")
pv = importlib.util.module_from_spec(prev)
prev.loader.exec_module(pv)

f0 = pv.f0
f1 = pv.f1
f2 = pv.f2
f3 = pv.f3
s30 = pv.s30
find = pv.find
solve = pv.solve
audit = pv.audit
grid_clause = pv.grid_clause
margin_at = pv.margin_at


def solve_econ(econ, eps, pi_h=None):
    """solve_wa_convB direto do dict econ (sem z) — converte listas em arrays."""
    e = {**econ, "pi_H": pi_h} if pi_h is not None else econ
    e = {k: (np.asarray(v, dtype=float) if isinstance(v, list) else v)
         for k, v in e.items()}
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                             tol=1e-10, max_outer=2000, **e)


def verify_f14(name):
    d = json.loads((BUSCA / "54-r5-f14-econs.json").read_text())[name]
    econ = {k: (np.asarray(v, dtype=float) if isinstance(v, list) else v)
            for k, v in d["econ"].items()}
    eps = d["eps"]
    print("=" * 92)
    print(f"{name} — grid (a) via econ JSON (z roundtrip maxdiff "
          f"{d['roundtrip_maxdiff']})")
    print("=" * 92)
    sol = solve_econ(econ, eps)
    if sol is None:
        print("base: F0 NAO CONVERGE"); return
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    b_H = sol["b_H"]
    au = audit(sol, econ, eps)
    print(f"base pi_H={econ['pi_H']:.4f}: r_V={au['r_V']:.4f} "
          f"r_H={au['r_H']:.4f} res={au['res']:.1e} chi={au['chi']:.4f} "
          f"ms={au['max_share']:.4f} census={au['composite']:.4f}")
    print(f"    chidot={cd['chidot']:+.8f} margin={ob['margin']:+.6f} "
          f"D2={cd['D2']:.1f}")
    n_ok, status = [], []
    for g in GRID:
        s = solve_econ(econ, eps, g)
        if s is None:
            status.append("None"); n_ok.append(0); continue
        bh = s["b_H"]
        ok = (s["r_H"] > 1e-6 and s["r_V"] > 1e-6
              and 0.001 < s["chi"] < 0.999
              and float(bh.min() / bh.sum()) > 1e-3)
        status.append("OK" if ok else "fora")
        n_ok.append(int(ok))
    print(f"grid (a) {GRID}: {sum(n_ok)}/5 {status} "
          f"(exige >= 4/5) -> {'OK' if sum(n_ok) >= 4 else 'FALHA'}")
    print()


def verify_record(name, key, val):
    """Recorde da bateria por chidot (key='chidot') ou margin (key='margin')."""
    rec = None
    for line in (BUSCA / "violations-battery.jsonl").open():
        r = json.loads(line)
        b = r.get("battery", {})
        target = b.get("closed_form", {}).get("chidot") if key == "chidot" \
            else b.get("margin")
        if target is not None and abs(target - val) < 1e-6:
            rec = r
            break
    if rec is None:
        print(f"{name}: recorde nao encontrado (key={key} val={val})")
        return
    b = rec["battery"]
    print("=" * 92)
    print(f"{name} — verificacao independente (protocolo do coord)")
    print("=" * 92)
    print(f"frente: chidot_closed={b['closed_form']['chidot']:.10f} "
          f"(Sdot_V {b['closed_form']['Sdot_V']:.4f}, "
          f"Sdot_H {b['closed_form']['Sdot_H']:.4f}, "
          f"D2 {b['closed_form']['D2']:.1f})")
    print(f"frente: margin={b['margin']:.4f} chi={b['chi']:.6f} "
          f"eps={b['eps']:.6f} r_V={b['r_V']:.4f} r_H={b['r_H']:.4f} "
          f"verdict={b['verdict']}")

    z = np.array(rec["z"])
    econ, eps = s30.decode_econ(z, 2)
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    print(f"\n[1] decode(z) vs battery.econ: max|diff| = {max(diffs):.2e} "
          f"({len(diffs)} campos; pi_H = {econ['pi_H']:.5f} — "
          f"{'INTERIOR' if econ['pi_H'] >= 1e-3 else 'CAMADA-LIMITE!'})")

    sol = solve(econ, eps)
    if sol is None:
        print("[2] F0 NAO CONVERGE — recorde NAO REPRODUZIDO"); return
    au = audit(sol, econ, eps)
    deg = (au["r_V"] > 1e-6 and au["r_H"] > 1e-6 and au["min_q"] > 1e-3
           and 0.0 < au["chi"] < 1.0)
    print(f"[2] F0 converge: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} "
          f"res={au['res']:.1e} min_q={au['min_q']:.3e} "
          f"chi={au['chi']:.6f} -> {'NAO-DEGENERADO' if deg else 'DEGENERADO'}")

    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rel_closed = abs(f1.relerr(b["closed_form"]["chidot"], cd["chidot"]))
    rel_margin = abs((b["margin"] - ob["margin"]) / b["margin"])
    print(f"[3] closed coord: chidot={cd['chidot']:+.10f} "
          f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f} "
          f"D2={cd['D2']:.1f}")
    print(f"    vs frente: relerr chidot {rel_closed:.1e}, "
          f"relerr margin {rel_margin:.1e}")
    print(f"    Lemma B: margin={ob['margin']:+.4f}")

    print("[4] FD central (canonico F0, chi) — 3 h:")
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            print(f"  h={h:.0e}: n/d (sp None={sp is None}, sm None={sm is None})")
            continue
        fdv = (sp["chi"] - sm["chi"]) / (2 * h)
        print(f"  h={h:.0e}: {fdv:+.10f}")

    n_ok, status = grid_clause(econ, eps)
    ms_ok = au["max_share"] <= 0.85
    chi_ok = au["chi"] >= 0.40
    comp_ok = au["composite"] <= 0.85
    print(f"[5] K_composite:")
    print(f"    (a) grid pi_H {GRID}: viabilidade {n_ok}/5 {status} "
          f"(exige >= 4/5) -> {'OK' if n_ok >= 4 else 'FALHA'}")
    print(f"    (b) max_share(b_H) = {au['max_share']:.4f} -> "
          f"{'OK' if ms_ok else 'FALHA'} (<= 0.85)")
    print(f"    (c) chi_0 = {au['chi']:.4f} -> {'OK' if chi_ok else 'FALHA'} "
          f"(>= 0.40)")
    print(f"    census composite (1+r_V)*rho(A_VV) = {au['composite']:.4f} "
          f"-> {'OK' if comp_ok else 'FALHA'} (<= 0.85)")
    n_clauses = sum([n_ok >= 4, ms_ok, chi_ok, comp_ok])
    print(f"    -> {n_clauses}/4 clausulas; "
          f"{'EM-K' if n_clauses == 4 else 'FORA-DE-K'} "
          f"(eps={eps:.4f} in-band: {0.10 <= eps <= 0.20})")

    print(f"[6] margem de Lemma B e chidot in-domain (pi_H em "
          f"{IN_DOMAIN_PTS}):")
    for g in IN_DOMAIN_PTS:
        m, cdg, d2g = margin_at(econ, eps, g)
        if m is None:
            print(f"  pi_H={g:.2f}: NONE (nao viabiliza)")
        else:
            print(f"  pi_H={g:.2f}: margin={m:+.5f} chidot={cdg:+.6e} "
                  f"D2={d2g:.1f}")
    print()


def main():
    verify_f14("F14-r1")
    verify_f14("F14-r2")
    verify_record("0b 368 (margin -84.61)", "margin", -84.61)
    verify_record("0b 369 (margin -87.00)", "margin", -87.00)


if __name__ == "__main__":
    main()
