r"""
atk-busca — verificacao FINAL do batch-2 (resposta aos 3 pedidos do coord).

1. Numeros de entry definitivos para r1/r2 (assinatura chidot_closed -> linha
   do violations-battery.jsonl; numeros estaveis, append-only).
2. pi_H dos recordes margin-mode mais fundos (fd_unavailable) -> classificacao
   camada-limite (pi_H < 1e-3) vs interior.
3. Familia n=3 c2flavored s202 (13 violacoes chidot-mode) com o mesmo
   protocolo: decode + F0 canonico + closed + K.

Regua do coord (inviolavel): reproducao no solver canonico WA (bloco F0),
multi-h {1e-3, 1e-4, 1e-5}, nao-degenerado (r > 1e-6, razoes > 1e-3,
0 < chi < 1).

Run: ../../../../../.venv/bin/python 51-r5-busca-final-verify.py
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
s30 = load("s30", HERE / "30-r5-busca-solver.py")


def load_battery():
    """Retorna lista (linha_1based, entry)."""
    out = []
    with open(HERE / "violations-battery.jsonl") as f:
        for i, line in enumerate(f, 1):
            out.append((i, json.loads(line)))
    return out


def find_sig(battery, sig):
    hits = []
    for ln, r in battery:
        cd = (r.get("battery") or {}).get("closed_form", {}).get("chidot")
        if cd is not None and abs(cd - sig) < 1e-10:
            hits.append((ln, r))
    return hits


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
    return (n_ok, status, au["max_share"], ms_ok, au["chi"], chi_ok,
            au["composite"], comp_ok, n_clauses)


def verify_entry(ln, r, n_dim, label):
    """Protocolo completo num entry do battery. n_dim: 2 ou 3 (dimensao do z)."""
    b = r["battery"]
    z = np.asarray(r["z"], dtype=float)
    econ, eps = s30.decode_econ(z, n_dim)
    print("=" * 100)
    print(f"[entry {ln}] {label} — strategy={r.get('strategy')} "
          f"seed={r.get('seed')} obj={r.get('obj')} n={n_dim}")
    print("=" * 100)
    # 1) decode
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    print(f"[1] decode(z) vs battery.econ: max|diff| = {max(diffs):.2e} "
          f"({len(diffs)} campos; pi_H = {econ['pi_H']:.3e} "
          f"{'— CAMADA-LIMITE' if econ['pi_H'] < 1e-3 else '— INTERIOR'})")
    # 2) F0
    sol = solve(econ, eps)
    if sol is None:
        print("[2] F0 NAO CONVERGE (max_outer=2000)")
        return
    au = audit(sol, econ, eps)
    deg = (au["r_V"] > 1e-6 and au["r_H"] > 1e-6 and au["min_q"] > 1e-3
           and 0.0 < au["chi"] < 1.0)
    print(f"[2] F0: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} res={au['res']:.1e} "
          f"min_q={au['min_q']:.3e} chi={au['chi']:.6f} "
          f"{'NAO-DEGENERADO' if deg else 'DEGENERADO'}")
    # 3) closed forms
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rel_closed = abs(f1.relerr(b["closed_form"]["chidot"], cd["chidot"]))
    rel_margin = abs((b["margin"] - ob["margin"]) / b["margin"]) \
        if b["margin"] not in (None, 0) else float("nan")
    print(f"[3] closed: chidot={cd['chidot']:+.10f} Sdot_V={cd['Sdot_V']:+.4f} "
          f"Sdot_H={cd['Sdot_H']:+.4f} D2={cd['D2']:.1f} "
          f"margin={ob['margin']:+.4f}")
    print(f"    relerr chidot {rel_closed:.1e}, relerr margin {rel_margin:.1e}")
    # 4) FD central 3 h
    fds = []
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            fds.append(None)
            continue
        fds.append((sp["chi"] - sm["chi"]) / (2 * h))
    print(f"[4] FD chi: " + "  ".join(
        f"h={h:.0e}: {v:+.8f}" if v is not None else f"h={h:.0e}: n/d"
        for h, v in zip(HS, fds)))
    print(f"    battery: verdict={b.get('verdict')} "
          f"fd_chidot={b.get('fd_chidot')}")
    # 5) K
    n_ok, status, ms, ms_ok, chi0, chi_ok, comp, comp_ok, n_cl = \
        k_summary(econ, eps, sol)
    print(f"[5] K: (a) {n_ok}/5 {status} {'OK' if n_ok >= 4 else 'FALHA'} | "
          f"(b) ms={ms:.4f} {'OK' if ms_ok else 'FALHA'} | "
          f"(c) chi0={chi0:.4f} {'OK' if chi_ok else 'FALHA'} | "
          f"census={comp:.4f} {'OK' if comp_ok else 'FALHA'} "
          f"-> {n_cl}/4 {'EM-K' if n_cl == 4 else 'FORA-DE-K'} "
          f"(eps={eps:.4f} in-band: {0.10 <= eps <= 0.20})")
    # 6) persistencia in-domain (se interior)
    if econ["pi_H"] >= 1e-3:
        line = []
        for g in IN_DOMAIN_PTS:
            sg = solve({**econ, "pi_H": g}, eps)
            if sg is None:
                line.append(f"{g:.2f}:NONE")
                continue
            obg = f3.lemmaB_objects(sg, {**econ, "pi_H": g}, eps)
            line.append(f"{g:.2f}:m={obg['margin']:+.4f}")
        print(f"[6] margem in-domain pi_H {IN_DOMAIN_PTS}: " + "  ".join(line))
    print()


def main():
    battery = load_battery()
    print(f"battery: {len(battery)} entries (linhas 1..{len(battery)})\n")

    # --- Pedido 1: numeros de entry definitivos r1/r2 ---------------------
    print("#" * 100)
    print("# PEDIDO 1 — entry numbers definitivos r1/r2 (por assinatura)")
    print("#" * 100)
    for name, sig in SIGS.items():
        hits = find_sig(battery, sig)
        for ln, r in hits:
            b = r["battery"]
            print(f"{name}: assinatura chidot_closed={sig:.16f} -> "
                  f"entry {ln} (strategy={r.get('strategy')} seed={r.get('seed')} "
                  f"obj={r.get('obj')}) margem={b['margin']:.6f} "
                  f"eps={b['eps']:.6f} chi={b.get('chi')}")
            verify_entry(ln, r, 2, f"r1/r2 definitivo ({name})")
        if not hits:
            print(f"{name}: NAO ENCONTRADO")

    # --- Pedido 2: pi_H dos recordes margin-mode mais fundos --------------
    print("#" * 100)
    print("# PEDIDO 2 — recordes margin-mode c2deep2 s13: pi_H + classificacao")
    print("#" * 100)
    mm = [(ln, r) for ln, r in battery
          if r.get("strategy") == "c2deep2" and r.get("seed") == 13
          and r.get("obj") == "margin"]
    mm.sort(key=lambda t: t[1]["battery"]["margin"])
    print(f"margin-mode c2deep2 s13: {len(mm)} entries na bateria")
    for ln, r in mm:
        b = r["battery"]
        z = np.asarray(r["z"], dtype=float)
        econ, eps = s30.decode_econ(z, 2)
        layer = "CAMADA-LIMITE" if econ["pi_H"] < 1e-3 else "INTERIOR"
        print(f"  entry {ln}: margin={b['margin']:+.4f} verdict={b.get('verdict')}"
              f" pi_H={econ['pi_H']:.3e} [{layer}] eps={b['eps']:.4f} "
              f"chi={b.get('chi'):.4f}")

    # --- Pedido 3: familia n=3 c2flavored s202 ----------------------------
    print()
    print("#" * 100)
    print("# PEDIDO 3 — familia n=3 c2flavored s202 (13 violacoes)")
    print("#" * 100)
    n3 = [(ln, r) for ln, r in battery
          if r.get("strategy") == "c2flavored" and r.get("seed") == 202
          and r.get("obj") == "chidot"]
    print(f"n=3 c2flavored s202: {len(n3)} entries")
    # classificacao rapida de todos
    for ln, r in sorted(n3):
        b = r["battery"]
        z = np.asarray(r["z"], dtype=float)
        try:
            econ, eps = s30.decode_econ(z, 3)
            pi = econ["pi_H"]
        except Exception as ex:
            pi = float("nan")
        layer = "CAMADA-LIMITE" if pi < 1e-3 else "INTERIOR"
        print(f"  entry {ln}: margin={b['margin']:+.4f} "
              f"chidot={b['closed_form']['chidot']:+.3e} "
              f"pi_H={pi:.3e} [{layer}] verdict={b.get('verdict')}")
    print()
    # protocolo completo no mais fundo e no mais interior
    deepest = sorted(n3, key=lambda t: t[1]["battery"]["margin"])[0]
    verify_entry(deepest[0], deepest[1], 3, "n=3 mais fundo")
    # o mais interior = maior pi_H
    scored = []
    for ln, r in n3:
        try:
            econ, _ = s30.decode_econ(np.asarray(r["z"], dtype=float), 3)
            scored.append((econ["pi_H"], ln, r))
        except Exception:
            pass
    scored.sort(reverse=True)
    if scored:
        verify_entry(scored[0][1], scored[0][2], 3, "n=3 mais interior")


if __name__ == "__main__":
    main()
