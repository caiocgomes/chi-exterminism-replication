"""
atk-busca — verificacao FINAL para a secao 20.4 (tabela final por criterio,
alinhada ao Adendo 14F do coord).

Rodado APOS o fechamento do run margin-mode (battery final: 374 linhas).

Candidatos:
  - cauda margin-mode: linhas 368-374 (0b 367-373) — os 7 mais fundos;
  - A1: chidot in-domain mais fundo (pi_H >= 0.10) entre entries chidot;
  - B7: chidot bruto mais fundo (min chidot sobre todos os entries).

Protocolo por candidato (mesma regua do coord):
  decode(z) vs battery.econ, F0 canonico WA (tol 1e-10, mo 2000), closed
  forms + margin, FD central 3 h, K (a) grid / (b) / (c) / census, e
  persistencia in-domain (margem e chidot em pi_H = 0.10).

Run: ../../../../../.venv/bin/python 55-r5-busca-final-table.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent

HS = (1e-3, 1e-4, 1e-5)
GRID = (0.10, 0.25, 0.50, 0.75, 0.90)
IN_DOMAIN_PTS = (0.10, 0.12, 0.15, 0.20)

TAIL_LINES = tuple(range(368, 375))          # linhas 1-based 368..374
MIN_IN_DOMAIN_CHIDOT = 0.10                  # pi_H minimo da familia in-domain


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


f0 = load("f0", ATTACK / "25-round4-F0-dictionary.py")
f1 = load("f1", ATTACK / "26-round4-F1-identities.py")
f2 = load("f2", ATTACK / "27-round4-F2-census.py")
f3 = load("f3", ATTACK / "29-round4-F3-lemmaB.py")
s30 = load("s30", HERE / "30-r5-busca-solver.py")


def load_battery():
    out = []
    with open(HERE / "violations-battery.jsonl") as f:
        for i, line in enumerate(f, 1):
            out.append((i, json.loads(line)))
    return out


def solve(econ, eps, basket="linear", tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, tol=tol,
                             max_outer=max_outer, **econ)


def audit(sol, econ, eps):
    b_H = sol["b_H"]
    max_share = float(b_H.max() / b_H.sum())
    composite = (1.0 + sol["r_V"]) * float(f0.spectral_radius(econ["A_VV"]))
    return dict(chi=float(sol["chi"]), max_share=max_share,
                composite=composite, r_V=float(sol["r_V"]),
                r_H=float(sol["r_H"]),
                min_q=float(sol["q_H"].min() / sol["q_H"].sum()),
                res=float(sol["system_residual"]))


def grid_clause(econ, eps):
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


def k_summary(econ, eps, sol):
    n_ok, status = grid_clause(econ, eps)
    au = audit(sol, econ, eps)
    ms_ok = au["max_share"] <= 0.85
    chi_ok = au["chi"] >= 0.40
    comp_ok = au["composite"] <= 0.85
    n_clauses = sum([n_ok >= 4, ms_ok, chi_ok, comp_ok])
    return dict(a_ok=n_ok, a_status=status, ms=au["max_share"], ms_ok=ms_ok,
                chi0=au["chi"], chi_ok=chi_ok, comp=au["composite"],
                comp_ok=comp_ok, n_clauses=n_clauses)


def verify_entry(ln, r, label):
    """Protocolo completo num entry; retorna dict-resumo (nao apenas print)."""
    b = r["battery"]
    z = np.asarray(r["z"], dtype=float)
    n_dim = 2 if z.size == 28 else (3 if z.size == 51 else None)
    if n_dim is None:
        print(f"[entry {ln}] {label}: z de tamanho {z.size} — SEM decode")
        return None
    econ, eps = s30.decode_econ(z, n_dim)

    # 1) decode vs battery.econ
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    max_diff = max(diffs) if diffs else float("nan")

    # 2) F0 canonico
    sol = solve(econ, eps)
    if sol is None:
        print(f"[entry {ln}] {label}: F0 NAO CONVERGE (mo=2000)")
        return None
    au = audit(sol, econ, eps)
    deg = (au["r_V"] > 1e-6 and au["r_H"] > 1e-6 and au["min_q"] > 1e-3
           and 0.0 < au["chi"] < 1.0)

    # 3) closed forms + margin
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rel_chidot = abs(f1.relerr(b["closed_form"]["chidot"], cd["chidot"]))
    rel_margin = abs((b["margin"] - ob["margin"]) / b["margin"]) \
        if b["margin"] not in (None, 0) else float("nan")

    # 4) FD central 3 h
    fds = []
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            fds.append(None)
            continue
        fds.append((sp["chi"] - sm["chi"]) / (2 * h))
    fd_conv = all(v is not None for v in fds)
    fd_val = fds[1] if fds[1] is not None else (fds[0] or fds[2])

    # 5) K
    kk = k_summary(econ, eps, sol)
    em_k = kk["n_clauses"] == 4

    # 6) persistencia in-domain
    margin_id, chidot_id = None, None
    sg10 = solve({**econ, "pi_H": 0.10}, eps)
    if sg10 is not None:
        obg = f3.lemmaB_objects(sg10, {**econ, "pi_H": 0.10}, eps)
        margin_id = float(obg["margin"])
        cdg = f2.closed_dots(sg10, {**econ, "pi_H": 0.10}, eps)
        chidot_id = float(cdg["chidot"])

    print("=" * 100)
    print(f"[entry {ln}] {label} | strategy={r.get('strategy')} "
          f"seed={r.get('seed')} obj={r.get('obj')} n={n_dim}")
    print(f"  decode max|diff| = {max_diff:.2e} | pi_H = {econ['pi_H']:.4e} "
          f"| eps = {eps:.4f} {'in-band' if 0.10 <= eps <= 0.20 else 'FORA-DA-BANDA'}")
    print(f"  F0: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} res={au['res']:.1e} "
          f"chi={au['chi']:.6f} ms={au['max_share']:.4f} "
          f"census={au['composite']:.4f} "
          f"{'NAO-DEGENERADO' if deg else 'DEGENERADO'}")
    print(f"  closed: chidot={cd['chidot']:+.10f} Sdot_V={cd['Sdot_V']:+.6f} "
          f"Sdot_H={cd['Sdot_H']:+.6f} D2={cd['D2']:.1f} "
          f"margin={ob['margin']:+.4f}")
    print(f"  relerr chidot {rel_chidot:.1e} | relerr margin {rel_margin:.1e}")
    print(f"  FD chi: " + "  ".join(
        f"h={h:.0e}: {v:+.8f}" if v is not None else f"h={h:.0e}: n/d"
        for h, v in zip(HS, fds)))
    print(f"  K: (a) {kk['a_ok']}/5 {kk['a_status']} "
          f"{'OK' if kk['a_ok'] >= 4 else 'FALHA'} | "
          f"(b) ms={kk['ms']:.4f} {'OK' if kk['ms_ok'] else 'FALHA'} | "
          f"(c) chi0={kk['chi0']:.4f} {'OK' if kk['chi_ok'] else 'FALHA'} | "
          f"census={kk['comp']:.4f} {'OK' if kk['comp_ok'] else 'FALHA'} "
          f"-> {kk['n_clauses']}/4 {'EM-K' if em_k else 'FORA-DE-K'}")
    print(f"  in-domain pi_H=0.10: margin={margin_id:+.4f} "
          f"chidot={chidot_id:+.6f}" if margin_id is not None
          else "  in-domain pi_H=0.10: NONE")
    print()

    return dict(ln=ln, label=label, verdict=b.get("verdict"),
                margin=float(b["margin"]), margin_id=margin_id,
                chidot=float(cd["chidot"]), chidot_id=chidot_id,
                pi_H=float(econ["pi_H"]), eps=float(eps),
                chi0=float(au["chi"]), n_clauses=kk["n_clauses"],
                a_ok=kk["a_ok"], a_status=kk["a_status"],
                fd_conv=fd_conv, fd_val=fd_val, em_k=em_k,
                Sdot_H=float(cd["Sdot_H"]), Sdot_V=float(cd["Sdot_V"]),
                D2=float(cd["D2"]), max_diff=max_diff)


def main():
    battery = load_battery()
    by_ln = {ln: r for ln, r in battery}
    print(f"battery FINAL: {len(battery)} linhas "
          f"(0-based: 0..{len(battery) - 1})\n")

    # ---- 1) cauda margin-mode -------------------------------------------------
    print("#" * 100)
    print("# CAUDA MARGIN-MODE — linhas 368-374 (0b 367-373)")
    print("#" * 100)
    tail_res = []
    for ln in TAIL_LINES:
        r = by_ln.get(ln)
        if r is None:
            print(f"  linha {ln}: AUSENTE")
            continue
        res = verify_entry(ln, r, f"cauda {ln} (0b {ln - 1})")
        if res:
            tail_res.append(res)

    # ---- 2) A1: chidot in-domain mais fundo ---------------------------------
    print("#" * 100)
    print("# A1 — chidot in-domain mais fundo (pi_H >= 0.10)")
    print("#" * 100)
    chidot_entries = []
    for ln, r in battery:
        if r.get("obj") != "chidot":
            continue
        b = r["battery"]
        cd = (b.get("closed_form") or {}).get("chidot")
        if cd is None or cd >= -1e-3:
            continue
        z = np.asarray(r["z"], dtype=float)
        n_dim = 2 if z.size == 28 else (3 if z.size == 51 else None)
        if n_dim is None:
            continue
        try:
            econ, _ = s30.decode_econ(z, n_dim)
        except Exception:
            continue
        if econ["pi_H"] < MIN_IN_DOMAIN_CHIDOT:
            continue
        chidot_entries.append((cd, ln, r))
    chidot_entries.sort()
    print(f"entries chidot com |chidot| >= 1e-3 e pi_H >= 0.10: "
          f"{len(chidot_entries)}")
    a1 = None
    if chidot_entries:
        cd0, ln0, r0 = chidot_entries[0]
        a1 = verify_entry(ln0, r0, "A1 candidato")
        for cd, ln, r in chidot_entries[:5]:
            b = r["battery"]
            print(f"  rank: linha {ln} chidot={cd:+.4f} "
                  f"margin={b.get('margin')}")

    # ---- 3) B7: chidot bruto mais fundo -------------------------------------
    print("#" * 100)
    print("# B7 — chidot bruto mais fundo (min chidot, todos os entries)")
    print("#" * 100)
    raw = []
    for ln, r in battery:
        b = r["battery"]
        cd = (b.get("closed_form") or {}).get("chidot")
        if cd is None:
            continue
        raw.append((cd, ln, r))
    raw.sort()
    print(f"min chidot bruto: {raw[0][0]:+.4f} na linha {raw[0][1]}")
    b7 = verify_entry(raw[0][1], raw[0][2], "B7 candidato")

    # ---- 4) tabela compacta ---------------------------------------------------
    print("#" * 100)
    print("# TABELA COMPACTA FINAL")
    print("#" * 100)
    print(f"{'linha':>5} {'0b':>4} {'margin':>10} {'margin@0.10':>11} "
          f"{'chidot':>10} {'pi_H':>8} {'eps':>6} {'K':>3} {'(a)':>4} "
          f"{'FD':>4} {'verdict':>20}")
    for res in tail_res + [r for r in (a1, b7) if r is not None]:
        if res is None:
            continue
        print(f"{res['ln']:>5} {res['ln'] - 1:>4} {res['margin']:>10.3f} "
              f"{res['margin_id'] if res['margin_id'] is not None else float('nan'):>11.3f} "
              f"{res['chidot']:>10.4f} {res['pi_H']:>8.1e} {res['eps']:>6.3f} "
              f"{res['n_clauses']:>3} {res['a_ok']:>4} "
              f"{'conv' if res['fd_conv'] else 'parc':>4} "
              f"{res['verdict']:>20}")


if __name__ == "__main__":
    main()
