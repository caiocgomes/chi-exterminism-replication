r"""
coord — certificacao de gap em pontos PERSISTIDOS (sem depender dos
roundtrips transitórios do poolD, que nao tiveram z arquivado).

Pontos-alvo (violations-battery.jsonl, por assinatura):
  * entry 144 (c2deep2 s101): chidot -43.48258548   [certificado Adendo 5]
  * entry 284 (c2deep2 s202): chidot ~ -302.13
  * entry 277 (c2deep2 s101): chidot ~ -175.15
  * entry 288 (f07 s101):     chidot ~ -126.10
  * entry 22  (poolD-c2deep s101, T9 hit): margin ~ -0.588 (Lemma B)
Controles: memo-38 (saudavel).

Forma de gap (memo 49 §6, unilateral exata):
  margem_inf > 0  <=>  Delta_amp < T,
  Delta_amp = r(eta_c) - r(b_min), T = eps*mhat*(gS_b)/(ge*(1-rho)*vT.b_min)
Identidade: W_M = Delta_amp * vhat * vT.b_min.

Run: .venv/bin/python verify-gap-persisted.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
BUSCA = ATTACK / "round5-attack" / "busca"
PROVA = ATTACK / "round5-attack" / "prova"

KAPPA = 0.5


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


f0 = load("f0", ATTACK / "25-round4-F0-dictionary.py")
f1 = load("f1", ATTACK / "26-round4-F1-identities.py")
f3 = load("f3", ATTACK / "29-round4-F3-lemmaB.py")
s45 = load("s45", PROVA / "45-round5-lemmaA-identities-verify.py")
s30 = load("s30", BUSCA / "30-r5-busca-solver.py")

TARGETS = [("entry284", -302.13), ("entry277", -175.15),
           ("entry288", -126.10), ("entry144", -43.48258548)]


def perron(Bhat):
    ev, evec = np.linalg.eig(Bhat)
    k = int(np.argmax(np.abs(ev)))
    evL, evecL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evL)))
    u = np.abs(np.real(evec[:, k])); u = u / u.sum()
    vT = np.abs(np.real(evecL[:, kL])); vT = vT / vT.sum()
    return float(np.real(ev[k])), u, vT


def solve(econ, eps, tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", tol=tol,
                             max_outer=max_outer, **econ)


def gap_objects(sol, econ, eps):
    obj = f1.effective_objects(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rho, u, vT = perron(obj["Bhat"])
    Mtil = obj["Mtil"]
    bmin = econ["b_min"]; eta = econ["eta_compose"]
    g = sol["p_V"] @ econ["A_VV"] @ obj["R_V"]
    ge = float(g.sum())
    b_H = sol["b_H"]
    bhat = float(vT @ b_H)
    vhat = float(vT @ eta)
    vbmin = float(vT @ bmin)
    mhat = float(vT @ econ["tilde_A_HV"] @ obj["R_V"] @ np.ones(len(bmin)))
    gSb = float(g @ econ["A_VH"] @ Mtil @ b_H)
    r_eta = float(vT @ Mtil @ eta) / vhat
    r_b = float(vT @ Mtil @ bmin) / vbmin
    WM = float(vT @ Mtil @ eta) * vbmin - vhat * float(vT @ Mtil @ bmin)
    Damp = r_eta - r_b
    T_unil = eps * mhat * gSb / (ge * (1 - rho) * vbmin)
    return dict(Damp=Damp, T=T_unil, ratio=Damp / T_unil,
                WM=WM, rel_ident=abs((WM - Damp * vhat * vbmin) / WM),
                margin_fin=ob["margin"], D2=ob["D2"], chi=sol["chi"],
                pi_H=econ["pi_H"], eps=eps, r_V=sol["r_V"])


def load_battery():
    out = []
    with open(BUSCA / "violations-battery.jsonl") as f:
        for line in f:
            out.append(json.loads(line))
    return out


def main():
    rows = []
    batt = load_battery()
    print("=" * 92)
    print("GAP em pontos PERSISTIDOS (sem os roundtrips transitórios)")
    print("=" * 92)

    # --- entry 22: T9 hit (margin mode) ---
    for r in batt:
        b = r.get("battery", {})
        m = b.get("margin")
        if (b.get("seed") == 101 and str(r.get("strategy", "")).startswith(
                "poolD-c2deep") and m is not None and abs(m - (-0.588)) < 0.01):
            z = np.array(r["z"])
            econ, eps = s30.decode_econ(z, 2)
            sol = solve(econ, eps)
            if sol is None:
                print("entry22: F0 None"); continue
            g = gap_objects(sol, econ, eps)
            rows.append(("entry22 (T9 hit)", g))
            break

    # --- deep entries por assinatura de chidot ---
    for name, target in TARGETS:
        for r in batt:
            b = r.get("battery", {})
            cd = b.get("closed_form", {}).get("chidot")
            if cd is not None and abs(cd - target) / abs(target) < 1e-4:
                z = np.array(r["z"])
                econ, eps = s30.decode_econ(z, 2)
                sol = solve(econ, eps)
                if sol is None:
                    print(f"{name}: F0 None"); continue
                g = gap_objects(sol, econ, eps)
                rows.append((name, g))
                break
        else:
            print(f"{name}: nao achado no battery")

    # --- memo-38 controle ---
    e38 = s45._delta_neg_econ()
    sol38 = solve(e38, 0.15)
    if sol38 is not None:
        rows.append(("memo-38 (controle)", gap_objects(sol38, e38, 0.15)))

    print(f"\n{'ponto':22s} {'pi_H':>9s} {'eps':>7s} {'ratio unil':>11s} "
          f"{'margem_fin':>11s} {'rel_ident':>9s}  verdict")
    print("-" * 92)
    for name, g in rows:
        ok = g["ratio"] < 1
        print(f"{name:22s} {g['pi_H']:9.2e} {g['eps']:7.4f} "
              f"{g['ratio']:+11.4f} {g['margin_fin']:+11.4f} "
              f"{g['rel_ident']:9.1e}  "
              f"{'OK margem>0' if ok else 'VIOLA margem<0'}")
    n_ok = sum(1 for _, g in rows if g["ratio"] < 1)
    n_viola = sum(1 for _, g in rows if g["ratio"] >= 1)
    print("-" * 92)
    print(f"classificacao: {n_ok} saudaveis + {n_viola} gap-exceedance "
          f"({n_ok + n_viola} pontos persistidos)")


if __name__ == "__main__":
    main()
