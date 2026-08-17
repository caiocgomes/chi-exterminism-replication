"""
12-verify-deep-records — verificacao T3 (multi-h) dos finais de descida
profundos da tripla dirigida (07, bookkeeping corrigido).

O rerun de 07 com o bookkeeping corrigido revelou finais de descida com
chidot ~ -3.7e-3 / Sdot_V ~ -3.9e-3 — 4 ordens acima das violacoes
verificadas F07/F09 (~1e-7..1e-6), e com Sdot_H > 0 (Lemma B violado).
Magnitude desse tipo em ponto nao-verificado pode ser artefato da forma
fechada em configuracao degenerada; o protocolo T3 (re-solve + FD em
h = 1e-3..1e-7 + gates de viabilidade + in_K) decide.

Aplica o protocolo aos dois recordes de 07-tripla-deep-records.json e ao
violador F09 (07-tripla-negativo.json) como referencia de calibracao.

Run: .venv/bin/python 12-verify-deep-records.py
Output: 12-verify-deep-records-results.json
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")

HS = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
R_MIN = 1e-6
GHOST_RATIO = 1e-3


def econ_from(d):
    return {k: (np.array(v) if isinstance(v, list) else v) for k, v in d.items()}


def verify(label, econ, eps):
    res = dict(label=label, eps=eps)
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None:
        res["resolved"] = False
        return res
    res["resolved"] = True
    res["chi0"] = sol["chi"]
    res["r_V"] = sol["r_V"]
    res["r_H"] = sol["r_H"]
    res["Sigma_V"] = sol["Sigma_V"]
    res["Sigma_H"] = sol["Sigma_H"]
    res["residual"] = sol.get("residual")
    res["gates"] = dict(
        chi_ok=bool(0.0 < sol["chi"] < 1.0),
        rates_ok=bool(sol["r_H"] >= R_MIN and sol["r_V"] >= R_MIN),
        sigma_ok=bool(sol["Sigma_V"] > 0 and sol["Sigma_H"] > 0),
        ghost_ok=bool(GHOST_RATIO < sol["Sigma_V"] / sol["Sigma_H"]
                      < 1.0 / GHOST_RATIO),
    )
    res["in_K"], res["K_parts"] = f2.in_K(sol, econ)
    cd = f2.closed_dots(sol, econ, eps)
    res["closed"] = dict(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                         Sdot_H=cd["Sdot_H"])
    rows = []
    for h in HS:
        fd = f2.fd_dots(econ, eps, h=h, basket="linear")
        if fd is None:
            rows.append(dict(h=h, fd=None))
            continue
        rows.append(dict(
            h=h,
            chidot=fd["chidot"], Sdot_V=fd["Sdot_V"], Sdot_H=fd["Sdot_H"],
            relerr_chidot=f1.relerr(cd["chidot"], fd["chidot"]),
            sign_chidot_ok=bool(np.sign(cd["chidot"]) == np.sign(fd["chidot"])),
            sign_SV_ok=bool(np.sign(cd["Sdot_V"]) == np.sign(fd["Sdot_V"])),
            sign_SH_ok=bool(np.sign(cd["Sdot_H"]) == np.sign(fd["Sdot_H"])),
        ))
    res["fd"] = rows
    return res


def main():
    out = {}
    deep = json.loads((HERE / "07-tripla-deep-records.json").read_text())
    for label, rec in deep.items():
        out[f"deep_{label}"] = verify(
            f"deep-{label}", econ_from(rec["econ"]), rec["eps"])
        out[f"deep_{label}"]["reported"] = dict(
            chidot=rec["chidot"], Sdot_V=rec["Sdot_V"], Sdot_H=rec["Sdot_H"])

    # referencia F09 (violador verificado) para calibrar o protocolo
    viol = json.loads((HERE / "07-tripla-negativo.json").read_text())
    out["ref_f09"] = verify("ref-f09", econ_from(viol["econ"]), viol["eps"])
    out["ref_f09"]["reported"] = dict(
        chidot=viol["chidot"], Sdot_V=viol["Sdot_V"], Sdot_H=viol["Sdot_H"])

    (HERE / "12-verify-deep-records-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    for k, v in out.items():
        if not v.get("resolved"):
            print(f"{k}: NAO RESOLVEU")
            continue
        ok = all(r["sign_chidot_ok"] for r in v["fd"] if "chidot" in r)
        print(f"{k}: chi0={v['chi0']:.4g} closed chidot={v['closed']['chidot']:.3e} "
              f"in_K={v['in_K']} gates={v['gates']}")
        print(f"   sign chidot por h: "
              f"{[(r['h'], np.sign(r['chidot'])) for r in v['fd'] if 'chidot' in r]}")
        print(f"   sinal ok em todos h: {ok}  residual={v['residual']}")


if __name__ == "__main__":
    main()
