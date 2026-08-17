r"""
coord — verificacao independente dos recordes PREVIEW do batch-2 (margin-mode,
c2deep2 s13): os 2 pontos citados pelo atk-busca no suplemento (chidot_closed
-0.09999 / -0.09497, margem Lemma B -4.29 / -4.81, K(a) 5/5, pi_H interior).

Regua do coord (inviolavel): reproducao no solver canonico WA (bloco F0),
multi-h {1e-3, 1e-4, 1e-5}, nao-degenerado (r > 1e-6, razoes > 1e-3,
0 < chi < 1). O teste DECISIVO alem disso: a margem de Lemma B persistindo
no limiar in-domain pi_H = 0.10 (mesmo padrao do entry 22) — o que decide se
a familia "Lemma B viola com (a) 5/5" e in-domain (declaracao pi_H >= 0.10
do item 12) ou vive so no ponto base fora do dominio.

Run: .venv/bin/python verify-batch2-preview.py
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
IN_DOMAIN_PTS = (0.10, 0.12, 0.15, 0.20)

SIGS = {
    "r1": -0.09998551164213372,   # margem -4.288, pi_H 0.03396
    "r2": -0.09497062327649054,   # margem -4.813, pi_H 0.06674
}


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


def find(sig):
    with open(BUSCA / "violations-battery.jsonl") as f:
        for line in f:
            r = json.loads(line)
            b = r.get("battery", {})
            cd = b.get("closed_form", {}).get("chidot")
            if cd is not None and abs(cd - sig) < 1e-10:
                return r
    raise SystemExit(f"recorde {sig} nao encontrado no violations-battery.jsonl")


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
    n_ok, status = 0, []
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


def margin_at(econ, eps, pi_h):
    """Margem de Lemma B + chidot fechado na economia avaliada em pi_H."""
    sol = solve({**econ, "pi_H": pi_h}, eps)
    if sol is None:
        return None, None, None
    cd = f2.closed_dots(sol, {**econ, "pi_H": pi_h}, eps)
    ob = f3.lemmaB_objects(sol, {**econ, "pi_H": pi_h}, eps)
    return ob["margin"], cd["chidot"], cd["D2"]


def verify(name, sig):
    r = find(sig)
    b = r["battery"]
    print("=" * 92)
    print(f"{name} (margin-mode c2deep2 s13) — verificacao independente")
    print("=" * 92)
    print(f"frente: chidot_closed={b['closed_form']['chidot']:.10f} "
          f"(Sdot_V {b['closed_form']['Sdot_V']:.4f}, "
          f"Sdot_H {b['closed_form']['Sdot_H']:.4f}, "
          f"D2 {b['closed_form']['D2']:.1f})")
    print(f"frente: margin={b['margin']:.4f} chi={b['chi']:.6f} "
          f"eps={b['eps']:.6f} r_V={b['r_V']:.4f} r_H={b['r_H']:.4f} "
          f"verdict={b['verdict']}")
    print(f"frente: fd_chidot={b['fd_chidot']} fd_margin={b.get('fd_margin')} "
          f"danger={b.get('danger')}")

    # 1) decode independente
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
          f"({len(diffs)} campos; pi_H = {econ['pi_H']:.5f} — INTERIOR"
          f"{'' if econ['pi_H'] >= 1e-3 else ' — CAMADA-LIMITE!'})")

    # 2) solucao canonica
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
    rel_margin = abs((b["margin"] - ob["margin"]) / b["margin"])
    print(f"[3] closed coord: chidot={cd['chidot']:+.10f} "
          f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f} "
          f"D2={cd['D2']:.1f}")
    print(f"    vs frente: relerr chidot {rel_closed:.1e}, "
          f"relerr margin {rel_margin:.1e}")
    print(f"    Lemma B: margin={ob['margin']:+.4f}")

    # 4) FD canonico nos 3 h (chi) — recomputo central
    print("[4] FD central (canonico F0, chi):")
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            print(f"  h={h:.0e}: n/d (sp None={sp is None}, sm None={sm is None})")
            continue
        fdv = (sp["chi"] - sm["chi"]) / (2 * h)
        print(f"  h={h:.0e}: {fdv:+.10f}")

    # 5) clausulas de K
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

    # 6) DECISIVO: persistencia in-domain da margem (pi_H >= 0.10)
    print(f"[6] margem de Lemma B e chidot no limiar/in-domain "
          f"(pi_H em {IN_DOMAIN_PTS}):")
    for g in IN_DOMAIN_PTS:
        m, cdg, d2g = margin_at(econ, eps, g)
        if m is None:
            print(f"  pi_H={g:.2f}: NONE (nao viabiliza)")
        else:
            print(f"  pi_H={g:.2f}: margin={m:+.5f} chidot={cdg:+.6e} "
                  f"D2={d2g:.1f}")

    print()


def main():
    for name, sig in SIGS.items():
        verify(name, sig)


if __name__ == "__main__":
    main()
