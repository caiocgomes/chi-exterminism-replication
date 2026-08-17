# Round 5, atk-prova — classificacao GAP em massa na bateria de violacoes
# (violations-battery.jsonl, atk-busca): para cada entry, re-solve no eps
# armazenado (basket linear — reproduz D2 da closed_form a 1e-13) e computa
#   margin (finita, lemmaB_objects), Damp, T (forma unilateral exata do
#   memo 49 sec. 6), ratio = Damp/T, delta (distancia da fronteira).
# Classificador: margin < 0  <=>  ratio > 1 (por continuidade; exato na
# fronteira). Saida incremental (checkpoint por entry), tolerante a
# solve None / failure. Uso: python 52-round5-battery-gap-classify.py
# [max_outer=400] [--resume]
#
# 2026-08-16 (batch-2): o battery foi convertido para schema novo (z no
# topo; idx removido; margin/danger/fd_* em battery) e ganhou entradas
# novas com reordenacao no fim (posicoes 347+ diferem da versao antiga).
# NAO usar --resume contra o class.jsonl antigo nesse caso — rodar fresh
# (o idx antigo nao alinha com as linhas novas).

import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUSCA = HERE.parent / "busca"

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


def classify(econ, eps):
    """Re-solve e computa margin finita + razoes GAP. Retorna dict ou None.
    Usa s30.solve_canonical (tol=1e-10, max_outer=2000): o fixed point
    estrito (tol=1e-13) nao converge em parte da bateria (c2deep etc.);
    o pipeline real do atk-busca (que gerou a closed_form) e o relaxado."""
    sol = s30.solve_canonical(econ, eps)
    if sol is None:
        return {"solve": None}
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
    return dict(
        solve="ok",
        margin=float(ob["margin"]), D2=float(ob["D2"]),
        Ttil_Om=float(ob["Ttil"] + ob["Om_eta"]),
        v=float(ob["v"]), Delta=float(ob["Delta"]),
        rho=rho, delta=delta, r_H=float(sol["r_H"]),
        Damp=float(Damp), T=float(T), ratio=float(ratio),
        resid=float(sol["system_residual"]),
    )


def main():
    max_outer = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    resume = "--resume" in sys.argv
    recs = [json.loads(l) for l in open(BUSCA / "violations-battery.jsonl")]
    outp = HERE / "52-round5-battery-gap-class.jsonl"
    done = {}
    if resume and outp.exists():
        for l in open(outp):
            d = json.loads(l)
            done[d["idx"]] = d
    t0 = time.time()
    n_new = 0
    with open(outp, "a") as fh:
        for idx, r in enumerate(recs):
            if idx in done and done[idx].get("solve") == "ok":
                continue
            econ = {k: (np.array(v) if isinstance(v, list) else v)
                    for k, v in r["battery"]["econ"].items()}
            eps = r["battery"]["eps"]
            n_dim = econ["A_VV"].shape[0] + econ["A_HH"].shape[0]
            rec = dict(idx=idx, seed=r["seed"], strategy=r["strategy"],
                       eps=float(eps), n_dim=n_dim,
                       verdict=r["battery"]["verdict"],
                       D2_cf=float(r["battery"]["closed_form"]["D2"]))
            # ancora estavel (Adendo 14B): z sobrevive a rebuilds; o idx/linha
            # vira referencia efemera. assinatura = sha256(json(z))[:16]
            z = r.get("z")
            if z is None:
                z = r["battery"].get("z")
            if z is None:
                z = {k: (v.tolist() if isinstance(v, np.ndarray) else v)
                     for k, v in econ.items()}
            rec["z_sig"] = hashlib.sha256(
                json.dumps(z, sort_keys=True).encode()).hexdigest()[:16]
            # cross-check com a margem do proprio atk-busca (nova coluna do
            # battery apos a conversao p/ schema com z): relerr esperado 0.0
            bat = r["battery"]
            if bat.get("margin") is not None:
                rec["margin_atk"] = float(bat["margin"])
            if bat.get("danger") is not None:
                rec["danger_atk"] = float(bat["danger"])
            try:
                rec.update(classify(econ, eps))
            except Exception as e:
                rec["solve"] = "fail"; rec["err"] = f"{type(e).__name__}: {e}"
            # rho_s da decomposicao de margem (memo 40; atk-busca 2026-08-17:
            # margin = (Ttil+Om_eta)*(1+rho_s), rho_s = v*Delta/(D2*Ttil_Om);
            # danger do battery = |rho_s| — cross-check abaixo
            if rec.get("solve") == "ok" and rec["D2"] * rec["Ttil_Om"] != 0:
                rec["rho_s"] = rec["v"] * rec["Delta"] / (rec["D2"] * rec["Ttil_Om"])
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            done[idx] = rec
            n_new += 1
            if n_new % 25 == 0:
                print(f"  ...{idx + 1}/{len(recs)} (novos {n_new}, "
                      f"{time.time() - t0:.0f}s)", flush=True)
    rows = [d for d in done.values() if d.get("solve") == "ok"]
    neg = [d for d in rows if d["margin"] < 0]
    pos = [d for d in rows if d["margin"] >= 0]
    hits = [d for d in neg if d["ratio"] > 1]
    fp = [d for d in pos if d["ratio"] > 1]
    fn_ = [d for d in neg if d["ratio"] <= 1]
    tn = [d for d in pos if d["ratio"] <= 1]
    print(f"== resumo (max_outer={max_outer}, {time.time() - t0:.0f}s)")
    print(f"total {len(recs)} | ok {len(rows)} | None/fail "
          f"{len(recs) - len(rows)}")
    print(f"margin<0: {len(neg)} | margin>=0: {len(pos)}")
    if neg:
        print(f"  ratio>1 (hit): {len(hits)}/{len(neg)} "
              f"({100.0 * len(hits) / len(neg):.1f}%) | FN {len(fn_)}")
    if pos:
        print(f"  ratio>1 (FP): {len(fp)}/{len(pos)} "
              f"({100.0 * len(fp) / len(pos):.1f}%) | TN {len(tn)}")
    if neg:
        m = sorted(d["margin"] for d in neg)
        print(f"  margens neg: min {m[0]:.3f} max {m[-1]:.3f} med "
              f"{float(np.median(m)):.3f}")
    # estratificacao por delta (regime de tracking por continuidade)
    for lo, hi in ((0.0, 1e-2), (1e-2, 1e-1), (1e-1, 1.0)):
        sub = [d for d in rows if lo <= d["delta"] < hi]
        if not sub:
            continue
        bad = [d for d in sub if (d["margin"] < 0) != (d["ratio"] > 1)]
        print(f"  delta [{lo:.0e},{hi:.0e}): n {len(sub)}, "
              f"mismatch {len(bad)} ({100.0 * len(bad) / len(sub):.1f}%)")
    if fp:
        print("  FP (margin>=0, ratio>1):")
        for d in sorted(fp, key=lambda x: x["ratio"])[:10]:
            print(f"    seed {d['seed']} {d['strategy']} eps {d['eps']:.3f} "
                  f"n {d['n_dim']} delta {d['delta']:.2e} margin {d['margin']:.5f} "
                  f"ratio {d['ratio']:.3f}")
    if fn_:
        print("  FN (margin<0, ratio<=1):")
        for d in sorted(fn_, key=lambda x: x["ratio"])[:10]:
            print(f"    seed {d['seed']} {d['strategy']} eps {d['eps']:.3f} "
                  f"n {d['n_dim']} delta {d['delta']:.2e} margin {d['margin']:.5f} "
                  f"ratio {d['ratio']:.3f}")
    # cross-check contra margin_atk (battery p/ schema novo)
    xc = [d for d in rows if d.get("margin_atk") is not None]
    if xc:
        bad = [d for d in xc
               if d["margin_atk"] == 0 or abs(d["margin"] - d["margin_atk"]) /
               abs(d["margin_atk"]) > 1e-9]
        print(f"cross-check margin vs atk-busca: {len(xc)}/{len(rows)} "
              f"com margin_atk | relerr>1e-9: {len(bad)}")
        if bad:
            for d in bad[:8]:
                print(f"    seed {d['seed']} {d['strategy']} eps {d['eps']:.4f} "
                      f"minha {d['margin']:.6e} atk {d['margin_atk']:.6e}")
        else:
            print("  margens bit-idênticas (relerr 0.0)")
    # cross-check do danger (|rho_s|) contra o campo persistido do battery
    xd = [d for d in rows if d.get("danger_atk") is not None
          and d.get("rho_s") is not None]
    if xd:
        bad = [d for d in xd if abs(abs(d["rho_s"]) - d["danger_atk"]) /
               max(d["danger_atk"], 1e-12) > 1e-6]
        print(f"cross-check danger=|rho_s| vs battery: {len(xd)} c/ danger "
              f"| relerr>1e-6: {len(bad)}")
        if bad:
            for d in bad[:8]:
                print(f"    seed {d['seed']} {d['strategy']} eps {d['eps']:.4f} "
                      f"|rho_s| {abs(d['rho_s']):.4f} danger {d['danger_atk']:.4f}")
        else:
            print("  danger = |rho_s| bit-idêntico (relerr 0.0)")


if __name__ == "__main__":
    main()
