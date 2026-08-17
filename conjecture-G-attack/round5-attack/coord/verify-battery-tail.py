r"""
coord — verificacao independente da CAUDA NOVA do violations-battery.jsonl
(rebuild, convencao 0-based): recs A/B/C/D (0b 351/354/357/358), o recorde
atual 0b 365 (margin -75.87, ainda em run), e o grid (a) 5/5 de F14-r1/r2
(claim do atk-busca: "familia viola com (a) 5/5" = 10 economias).

Regua do coord (inviolavel): reproducao no solver canonico WA (bloco F0,
tol 1e-10, max_outer 2000), decode(z) == battery.econ (ancora z do rebuild),
closed relerr 0.0 (chidot E margem), FD 3 h convergente, nao-degenerado
(r > 1e-6, razoes > 1e-3, 0 < chi < 1), clausulas de K, persistencia
in-domain (pi_H >= 0.10). Extra: aritmetica do eixo de profundidade
(margin/(1+rho_s) crescente na cauda — claim do mapa observavel).

Run: .venv/bin/python verify-battery-tail.py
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

# assinaturas (chidot_closed, livres de convencao) — convencao 0-based
SIGS = {
    "rec A (0b 351, ex-352)": -0.2623435930038864,   # margin -58.12 (certificado no Adendo 14)
    "rec B (0b 354)":        -0.1549527202220279,    # margin -61.15
    "rec C (0b 357)":        -0.24499432211075375,   # margin -70.65
    "rec D (0b 358)":        -0.31247923650091125,   # margin -72.83
    "deepest (0b 365)":      -0.19278358877206922,   # margin -75.87 (run em curso)
    "F14-r1":                -0.0037084641051859783, # margin -0.145
    "F14-r2":                -0.00415242382556036,   # margin -0.165
}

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


def verify(name, sig):
    r = find(sig)
    b = r["battery"]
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

    z = np.array(r["z"])
    econ, eps = s30.decode_econ(z, 2)
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    interior = econ["pi_H"] >= 1e-3
    print(f"\n[1] decode(z) vs battery.econ: max|diff| = {max(diffs):.2e} "
          f"({len(diffs)} campos; pi_H = {econ['pi_H']:.5f} — "
          f"{'INTERIOR' if interior else 'CAMADA-LIMITE!'})")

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


def depth_axis():
    """Eixo de profundidade: claim do mapa — margin = (T~+Omega_eta)(1+rho_s);
    na cauda o aprofundamento vem do termo base, nao de rho_s. Verificacao
    aritmetica: margin/(1+rho_s) crescente nos recs A/B/C/D."""
    p = BUSCA / "53-r5-observable-map.json"
    d = json.loads(p.read_text())
    print("=" * 92)
    print("Eixo de profundidade — margin/(1+rho_s) nos recs (mapa observavel)")
    print("=" * 92)
    for k in ["rec A (0b 351)", "rec B (0b 354)", "rec C (0b 357)",
              "rec D (0b 358)"]:
        v = d[k]
        base = v["margin"] / (1.0 + v["rho_s"])
        print(f"{k}: margin {v['margin']:+8.3f}  rho_s {v['rho_s']:+8.2f}  "
              f"termo base ~ {base:+8.4f}  (1+rho_s) {1+v['rho_s']:+9.2f}")
    print("padrao esperado: termo base crescente (0.81 -> ~4.6), rho_s menos "
          "extremo na cauda (B/C/D) — profundidade via amplificacao de "
          "Omega_eta, nao de rho_s\n")


def main():
    depth_axis()
    for name, sig in SIGS.items():
        verify(name, sig)


if __name__ == "__main__":
    main()
