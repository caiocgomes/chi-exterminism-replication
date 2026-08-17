# Round 5, atk-prova — discriminador do Adendo 14A: delta(eps) na rota eps
# dos FP.
#
# Contexto: o coord testou a rota l_H (escalar trabalho por s -> delta->0)
# e a rota eps ("aprofundar o canal de custo": 0/8 cruzam) nos 47 FP do
# censo (memo 52, Adendo 13). A explicacao estrutural (assimetria l_H vs
# eps) prediz: ao longo da rota eps o acoplamento W = Bhat - Btil se move
# junto (T ~ eps*mhat*(gS_b)) e delta NAO tende a 0 — se delta->0, o
# regime de exatidao da forma valeria e cruzamentos apareceriam (mas 0/8
# cruzaram). O discriminador pedido pelo coord: delta(base) -> delta(eps_max)
# na rota eps dos 8 pontos testados por ele.
#
# Como a selecao exata dos 8 nao foi registrada no ledger (so o idx 177
# aparece nomeado), testo os 47 FP INTEIROS (superset de qualquer selecao
# de 8) com rota eps(s) = s * eps_base, s em {1, 1.25, 1.5, 2, 2.5, 3},
# registrando delta, margin e ratio por passo. Ancora de validacao: idx 177
# (margin 0.61 -> 5.30 no teste do coord) — a parametrizacao que reproduzir
# esse par e a correta.
#
# Entradas do battery novo (schema com z): linhas 0-346 alinham com o idx
# do censo antigo (verificado); todos os FP tem idx < 327.
#
# Uso: python 54-round5-epsilon-route-delta.py [--save]

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUSCA = HERE.parent / "busca"
OUT = HERE / "54-round5-epsilon-route-delta.jsonl"

def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE.parent.parent / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")
s30 = _load("s30", "round5-attack/busca/30-r5-busca-solver.py")


def perron(Bhat):
    ev, evec = np.linalg.eig(Bhat)
    k = int(np.argmax(np.abs(ev)))
    evL, evecL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evL)))
    u = np.abs(np.real(evec[:, k])); u = u / u.sum()
    vT = np.abs(np.real(evecL[:, kL])); vT = vT / vT.sum()
    return float(np.real(ev[k])), u, vT


def step(econ, eps):
    """Solve em eps dado e devolve (delta, margin, ratio) ou None."""
    sol = s30.solve_canonical(econ, eps)
    if sol is None:
        return None
    obj = f1.effective_objects(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    rho, u, vT = perron(obj["Bhat"])
    delta = 1.0 - (1.0 + sol["r_H"]) * rho
    R_V, Mtil = obj["R_V"], obj["Mtil"]
    b_H = sol["b_H"]; bmin = econ["b_min"]; eta = econ["eta_compose"]
    g = sol["p_V"] @ econ["A_VV"] @ R_V
    ge = float(g.sum())
    vhat = float(vT @ eta)
    vbmin = float(vT @ bmin)
    mhat = float(vT @ econ["tilde_A_HV"] @ R_V @ np.ones(econ["A_VV"].shape[0]))
    gSb = float(g @ econ["A_VH"] @ Mtil @ b_H)
    Damp = float(vT @ Mtil @ eta) / vhat - float(vT @ Mtil @ bmin) / vbmin
    T = eps * mhat * gSb / (ge * (1.0 - rho) * vbmin)
    ratio = Damp / T if T > 0 else float("nan")
    return dict(delta=delta, margin=float(ob["margin"]),
                D2=float(ob["D2"]), ratio=float(ratio),
                r_H=float(sol["r_H"]), rho=rho)


def main():
    save = "--save" in sys.argv
    # FP do censo antigo (last-write-wins por idx)
    rows = {}
    for l in open(HERE / "52-round5-battery-gap-class.jsonl"):
        d = json.loads(l)
        rows[d["idx"]] = d
    fp = sorted((d for d in rows.values()
                 if d.get("solve") == "ok" and d["margin"] >= 0 and d["ratio"] > 1),
                key=lambda x: x["idx"])
    # econ do battery novo (linha idx; idx < 347 alinha)
    blines = [json.loads(l) for l in open(BUSCA / "violations-battery.jsonl")]
    scales = (1.0, 1.25, 1.5, 2.0, 2.5, 3.0)
    recs = []
    for d in fp:
        idx = d["idx"]
        r = blines[idx]
        econ = {k: (np.array(v) if isinstance(v, list) else v)
                for k, v in r["battery"]["econ"].items()}
        eps0 = float(r["battery"]["eps"])
        row = dict(idx=idx, strategy=d["strategy"], seed=d["seed"],
                   eps0=eps0, n_dim=d["n_dim"])
        for s in scales:
            eps = eps0 * s
            st = step(econ, eps)
            if st is None:
                row[f"s{s:.2f}"] = None
            else:
                row[f"s{s:.2f}"] = [st["delta"], st["margin"], st["ratio"]]
        recs.append(row)
        if save:
            print(json.dumps(row))
    if save:
        with open(OUT, "w") as fh:
            for r_ in recs:
                fh.write(json.dumps(r_) + "\n")
    # resumo
    print(f"FP: {len(fp)} | rota eps(s)=s*eps0, s in {scales}")
    for r_ in recs:
        vals = [r_[f"s{s:.2f}"] for s in scales]
        ok = [v for v in vals if v is not None]
        if not ok:
            print(f"idx {r_['idx']:3d} {r_['strategy']:12s} eps0 {r_['eps0']:.3f}: "
                  f"TODOS None")
            continue
        d0 = vals[0][0]; m0 = vals[0][1]
        dlast = ok[-1][0]; mlast = ok[-1][1]
        dmin = min(v[0] for v in ok)
        crossed = any(v[1] < 0 for v in ok)
        print(f"idx {r_['idx']:3d} {r_['strategy']:12s} s{r_['seed']:3d} "
              f"eps0 {r_['eps0']:.3f} delta {d0:.3f}->{dlast:.3f} (min {dmin:.3f}) "
              f"margin {m0:.3f}->{mlast:.3f} crossed={crossed} "
              f"| n_steps ok {len(ok)}/{len(scales)}")


if __name__ == "__main__":
    main()
