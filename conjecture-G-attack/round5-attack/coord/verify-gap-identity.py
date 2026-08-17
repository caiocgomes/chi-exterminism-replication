r"""
coord — verificacao independente do fechamento do GAP(kappa) (memo 49 §6,
atk-prova): identidade exata W_M = Delta_amp * vhat * (vT @ b_min),
equivalencia unilateral margem_inf > 0 <=> Delta_amp < T, e cota afim
margem_inf >= (1-kappa) * vhat * eps * mhat * (gS_b) / (ge * bhat^2).

Teste nos dois extremos que o coord ja tem em maos:
  * memo-38 (saudavel, margem +2.2429, razao antiga |Damp|/T_cons = 0.0088)
  * entry 144 (record -43.5, margem Lemma B = -21.11 — quebra real)

Run: .venv/bin/python verify-gap-identity.py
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
    T_cons = eps * mhat * gSb / (ge * bhat * (1 - rho))
    margin_inf = ob["margin"]
    leader = vhat * eps * mhat * gSb / (ge * bhat ** 2)
    return dict(rho=rho, Mtil=Mtil, R_V=obj["R_V"], bmin=bmin, eta=eta,
                bhat=bhat, vhat=vhat, vbmin=vbmin, mhat=mhat, gSb=gSb,
                r_eta=r_eta, r_b=r_b, WM=WM, Damp=Damp, T_unil=T_unil,
                T_cons=T_cons, margin_inf=margin_inf, leader=leader,
                rel_ident=abs((WM - Damp * vhat * vbmin) / WM),
                ratio_unil=Damp / T_unil, ratio_cons=abs(Damp) / T_cons,
                bound_affine=(1 - KAPPA) * leader)


def report(name, e):
    print(f"\n=== {name} ===")
    print(f"  r_eta={e['r_eta']:.6f} r_b={e['r_b']:.6f} "
          f"Delta_amp={e['Damp']:+.6f}")
    print(f"  W_M={e['WM']:+.6f} vs Delta_amp*vhat*vbmin="
          f"{e['Damp'] * e['vhat'] * e['vbmin']:+.6f} "
          f"(relerr {e['rel_ident']:.1e})")
    print(f"  T_unilateral={e['T_unil']:.6f} T_cons(bhat)={e['T_cons']:.6f} "
          f"bhat/vbmin={e['bhat'] / e['vbmin']:.3f}")
    print(f"  ratio_unil = Delta_amp/T = {e['ratio_unil']:+.6f} "
          f"(margem_inf > 0 <=> < 1: {'OK' if e['ratio_unil'] < 1 else 'VIOLA'})")
    print(f"  ratio_cons |Damp|/T = {e['ratio_cons']:.6f}")
    print(f"  margem_inf={e['margin_inf']:+.6f}")
    print(f"  termo lider vhat*eps*mhat*gSb/(ge*bhat^2) = {e['leader']:.6f}")
    print(f"  cota afim (1-kappa)*lider = {e['bound_affine']:.6f} "
          f"<= margem_inf? {'OK' if e['bound_affine'] <= e['margin_inf'] + 1e-9 else 'FALHA'}")


def main():
    # --- memo-38 (saudavel) ---
    e38 = s45._delta_neg_econ()
    sol38 = solve(e38, 0.15)
    if sol38 is None:
        print("memo-38: F0 None"); return
    report("memo-38 (saudavel, margem +2.24)", gap_objects(sol38, e38, 0.15))
    print(f"[eps corrigido: memo-38 usa eps=0.15 (spec do memo) — correto]")

    # --- entry 144 (record -43.5, margem -21.11) ---
    with open(BUSCA / "violations-battery.jsonl") as f:
        for line in f:
            r = json.loads(line)
            b = r.get("battery", {})
            cd = b.get("closed_form", {}).get("chidot")
            if (b.get("seed") == 101 and r.get("strategy") == "c2deep2"
                    and cd is not None and abs(cd - (-43.48)) < 0.02):
                z = np.array(r["z"])
                break
        else:
            print("entry 144 nao encontrado"); return
    econ, eps = s30.decode_econ(z, 2)
    sol = solve(econ, eps)
    if sol is None:
        print("entry 144: F0 None"); return
    report("entry 144 (record -43.5, margem -21.11)", gap_objects(sol, econ, eps))
    print(f"[eps usado: {eps:.4f} (do decode do z) — correto]")


if __name__ == "__main__":
    main()
