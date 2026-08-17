r"""
coord — verificacao independente de 3 familias novas na bateria (adendo 14F):

A) violadores IN-DOMAIN por chidot (|chidot| >= 1e-3, pi_H >= 0.10) — 9 regs,
   incluindo a familia f07 com margin > 0 (chi cai com Sigma_H caindo: canal
   de quebra por dominancia de Sigma_V, NAO Lemma B). Pergunta load-bearing:
   algum violador in-domain satisfaz K_composite (a)^(b)^(c)^census?
B) recordes profundos fd_unavailable da rodada margin-mode: -88.32, -89.06,
   -89.45 (pi_H ~ 0.01, camada-limite) — persistencias in-domain.
C) registro TRIPLE (canal_a s202, sem z) via econ dict completo.

Regua do coord: reproducao no solver canonico WA (F0, tol 1e-10,
max_outer 2000), chidot/margin fechados bit-proximos, FD 3 h, nao-degenerado,
clausulas de K, persistencia in-domain (pi_H >= 0.10).

Run: .venv/bin/python verify-f07-indomain-and-deepest.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUSCA = HERE.parent / "busca"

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
solve = pv.solve
audit = pv.audit
grid_clause = pv.grid_clause
margin_at = pv.margin_at


def load_battery():
    out = []
    for ln, line in enumerate(
            (BUSCA / "violations-battery.jsonl").open()):
        r = json.loads(line)
        out.append((ln, r))
    return out


def find_record(pred):
    for ln, r in load_battery():
        if pred(r):
            return ln, r
    return None, None


def verify_z_record(name, r, ln, audit_k=True):
    """Protocolo completo para registro com z. audit_k=False quando o ponto
    do registro e out-of-domain (K auditado nos pontos in-domain)."""
    b = r["battery"]
    cf = b.get("closed_form") or {}
    print("=" * 92)
    print(f"{name} (line {ln}) — strategy={b.get('strategy')} "
          f"seed={b.get('seed')} verdict={b.get('verdict')}")
    print(f"  bateria: margin={b.get('margin')} chidot={cf.get('chidot'):+.8f} "
          f"chi={b.get('chi'):.4f} eps={b.get('eps'):.4f} "
          f"pi_H={(b.get('econ') or {}).get('pi_H'):.5f}")

    z = np.array(r["z"])
    n = {28: 2, 51: 3}.get(len(z), 2)
    econ, eps = s30.decode_econ(z, n)
    be = b["econ"]
    diffs = []
    for k, v in be.items():
        if isinstance(v, list):
            diffs.append(float(np.abs(np.asarray(v) - econ[k]).max()))
        else:
            diffs.append(abs(v - econ[k]))
    print(f"[1] decode(z) vs battery.econ: max|diff| = {max(diffs):.2e} "
          f"({len(diffs)} campos)")

    sol = solve(econ, eps)
    if sol is None:
        print("[2] F0 NAO CONVERGE — registro NAO REPRODUZIDO")
        return dict(reproduced=False)
    au = audit(sol, econ, eps)
    deg = (au["r_V"] > 1e-6 and au["r_H"] > 1e-6 and au["min_q"] > 1e-3
           and 0.0 < au["chi"] < 1.0)
    print(f"[2] F0 converge: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} "
          f"res={au['res']:.1e} min_q={au['min_q']:.3e} "
          f"chi={au['chi']:.6f} -> {'NAO-DEGENERADO' if deg else 'DEGENERADO'}")

    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    if cf.get("chidot") is not None:
        rel = abs(f1.relerr(cf["chidot"], cd["chidot"]))
        print(f"[3] closed: chidot={cd['chidot']:+.10f} (relerr {rel:.1e}) "
              f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f} "
              f"D2={cd['D2']:.1f}")
    else:
        print(f"[3] closed: chidot={cd['chidot']:+.10f} "
              f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f}")
    if b.get("margin") is not None:
        relm = abs((b["margin"] - ob["margin"]) / b["margin"])
        print(f"    Lemma B: margin={ob['margin']:+.6f} (relerr {relm:.1e})")

    print("[4] FD central (canonico F0, chi) — 3 h:")
    n_fd = 0
    for h in HS:
        sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
        sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
        if sp is None or sm is None:
            print(f"  h={h:.0e}: n/d (sp None={sp is None}, sm None={sm is None})")
            continue
        fdv = (sp["chi"] - sm["chi"]) / (2 * h)
        n_fd += 1
        print(f"  h={h:.0e}: {fdv:+.10f} {'<0' if fdv < 0 else '>0'}")

    if audit_k and econ["pi_H"] >= 0.10:
        n_ok, status = grid_clause(econ, eps)
        ms_ok = au["max_share"] <= 0.85
        chi_ok = au["chi"] >= 0.40
        comp_ok = au["composite"] <= 0.85
        n_clauses = sum([n_ok >= 4, ms_ok, chi_ok, comp_ok])
        print(f"[5] K_composite (no ponto do registro, pi_H={econ['pi_H']:.4f}):")
        print(f"    (a) grid {n_ok}/5 {status} | (b) ms={au['max_share']:.4f} "
              f"{'OK' if ms_ok else 'FALHA'} | (c) chi={au['chi']:.4f} "
              f"{'OK' if chi_ok else 'FALHA'} | census={au['composite']:.4f} "
              f"{'OK' if comp_ok else 'FALHA'}")
        print(f"    -> {n_clauses}/4 clausulas, "
              f"{'EM-K' if n_clauses == 4 else 'FORA-DE-K'}")
        return dict(reproduced=True, n_clauses=n_clauses,
                    chi=au["chi"], ms=au["max_share"],
                    census=au["composite"], n_ok=n_ok, chidot=cd["chidot"],
                    margin=ob["margin"], n_fd=n_fd)

    print(f"[5] ponto out-of-domain (pi_H={econ['pi_H']:.4f} < 0.10) — "
          f"K e persistencia in-domain:")
    best = (None, None)
    for g in IN_DOMAIN_PTS:
        m, cdg, d2g = margin_at(econ, eps, g)
        if m is None:
            print(f"  pi_H={g:.2f}: NONE (nao viabiliza)")
            continue
        print(f"  pi_H={g:.2f}: margin={m:+.5f} chidot={cdg:+.6e} D2={d2g:.1f}")
        if best[0] is None or m < best[0]:
            best = (m, g)
    if best[0] is not None:
        sg = solve({**econ, "pi_H": best[1]}, eps)
        ag = audit(sg, econ, eps)
        n_ok, status = grid_clause(econ, eps)
        n_clauses = sum([n_ok >= 4, ag["max_share"] <= 0.85,
                         ag["chi"] >= 0.40, ag["composite"] <= 0.85])
        print(f"    persistencia mais funda: margin={best[0]:+.5f} em "
              f"pi_H={best[1]:.2f} — audit: chi={ag['chi']:.4f} "
              f"ms={ag['max_share']:.4f} census={ag['composite']:.4f} "
              f"grid {n_ok}/5 -> {n_clauses}/4 clausulas K")
        return dict(reproduced=True, best_margin=best[0], best_pi=best[1],
                    n_clauses=n_clauses, chi=ag["chi"], ms=ag["max_share"],
                    census=ag["composite"], n_ok=n_ok)
    print("    SEM persistencia in-domain (nao viabiliza em nenhum ponto)")
    return dict(reproduced=True, best_margin=None)


def verify_econ_record(name, r, ln):
    """Protocolo para registro sem z (TRIPLE) — usa econ dict completo."""
    b = r["battery"]
    e = {k: (np.asarray(v, dtype=float) if isinstance(v, list) else v)
         for k, v in (b["econ"] or {}).items()}
    eps = b["eps"]
    print("=" * 92)
    print(f"{name} (line {ln}) — strategy={b.get('strategy')} "
          f"seed={b.get('seed')} verdict={b.get('verdict')} "
          f"(sem z — econ dict completo)")
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                            tol=1e-10, max_outer=2000, **e)
    if sol is None:
        print("F0 NAO CONVERGE"); return
    au = audit(sol, e, eps)
    cd = f2.closed_dots(sol, e, eps)
    ob = f3.lemmaB_objects(sol, e, eps)
    print(f"F0: r_V={au['r_V']:.4f} r_H={au['r_H']:.4f} res={au['res']:.1e} "
          f"chi={au['chi']:.6f} ms={au['max_share']:.4f} "
          f"census={au['composite']:.4f}")
    rel = abs(f1.relerr(b["closed_form"]["chidot"], cd["chidot"]))
    print(f"closed: chidot={cd['chidot']:+.10f} (relerr {rel:.1e}) "
          f"Sdot_V={cd['Sdot_V']:+.4f} Sdot_H={cd['Sdot_H']:+.4f} "
          f"margin={ob['margin']:+.6f}")
    for h in HS:
        sp = solve({**e, "pi_H": e["pi_H"] + h}, eps)
        sm = solve({**e, "pi_H": e["pi_H"] - h}, eps)
        fdv = (sp["chi"] - sm["chi"]) / (2 * h)
        print(f"FD h={h:.0e}: {fdv:+.10f}")
    n_ok, status = grid_clause(e, eps)
    n_clauses = sum([n_ok >= 4, au["max_share"] <= 0.85,
                     au["chi"] >= 0.40, au["composite"] <= 0.85])
    print(f"K: (a) {n_ok}/5 {status} (b) {au['max_share']:.4f} "
          f"(c) {au['chi']:.4f} census {au['composite']:.4f} "
          f"-> {n_clauses}/4, {'EM-K' if n_clauses == 4 else 'FORA-DE-K'}")


def main():
    battery = load_battery()

    def has_z(r):
        return r.get("z") is not None

    # Grupo A: in-domain ROBUST_VIOLATION com |chidot| >= 1e-3
    grp_a = []
    for ln, r in battery:
        b = r["battery"]
        cf = b.get("closed_form") or {}
        pi = (b.get("econ") or {}).get("pi_H")
        if (b.get("verdict") == "ROBUST_VIOLATION" and pi is not None
                and pi >= 0.10 and cf.get("chidot") is not None
                and abs(cf["chidot"]) >= 1e-3):
            grp_a.append((ln, r))
    print(f"GRUPO A: {len(grp_a)} violadores in-domain por chidot "
          f"(|chidot| >= 1e-3)")
    results_a = []
    for ln, r in sorted(grp_a, key=lambda t: t[1]["battery"]["closed_form"]["chidot"]):
        b = r["battery"]
        label = (f"A{len(results_a)+1} pi={b['econ']['pi_H']:.4f} "
                 f"chidot={b['closed_form']['chidot']:+.5f}")
        res = verify_z_record(label, r, ln)
        results_a.append(res)
    n_k = sum(1 for r in results_a if r.get("n_clauses") == 4)
    print(f"GRUPO A: {len(results_a)} reproduzidos, "
          f"{n_k} EM-K (todas as 4 clausulas)")
    for res in results_a:
        print(f"   -> {res}")

    # Grupo B: recordes fd_unavailable profundos (margin-mode)
    grp_b = []
    for ln, r in battery:
        b = r["battery"]
        if (b.get("verdict") == "fd_unavailable"
                and b.get("margin") is not None
                and b["margin"] < -80):
            grp_b.append((ln, r))
    print()
    print(f"GRUPO B: {len(grp_b)} recordes margin-mode fd_unavailable "
          f"(margin < -80)")
    results_b = []
    for ln, r in sorted(grp_b, key=lambda t: t[1]["battery"]["margin"]):
        b = r["battery"]
        label = f"B{len(results_b)+1} margin={b['margin']:.2f}"
        res = verify_z_record(label, r, ln, audit_k=False)
        results_b.append(res)

    # Grupo C: TRIPLE (sem z)
    print()
    print("GRUPO C: TRIPLE")
    for ln, r in battery:
        if r["battery"].get("verdict") == "ROBUST_VIOLATION_TRIPLE":
            verify_econ_record("TRIPLE", r, ln)
            break


if __name__ == "__main__":
    main()
