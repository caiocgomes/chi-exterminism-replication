"""
12b-diagnose-pi-neighborhood — diagnostico dos recordes profundos (07 deep).

Os finais de descida profundos (chidot ~ -3.7e-3) resolvem no proprio pi_H
mas o FD falha em h pequenos (perturbado em pi_H +- h nao resolve). Pergunta:
a falha do perturbado e inexistencia genuina do equilibrio (fronteira da
variedade em pi_H) ou falha numerica do solver? Usa o solver instrumentado
(causa de morte) para classificar cada ponto pi_H +- h.

Run: .venv/bin/python 12b-diagnose-pi-neighborhood.py
Output: 12b-diagnose-pi-neighborhood-results.json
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
li = _load("libinstr", "lib_instrument.py")

HS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]


def diagnose(econ, eps, label):
    res = dict(label=label, eps=eps)
    rows = []
    for sign in (+1.0, -1.0):
        for h in HS:
            e2 = dict(econ)
            e2["pi_H"] = float(econ["pi_H"] + sign * h)
            sol, cause = li.solve_wa_convB_instrumented(
                basket="linear", **e2, eps=eps)
            rows.append(dict(sign=sign, h=h, ok=sol is not None,
                             cause=cause,
                             r_V=sol["r_V"] if sol is not None else None))
    res["perturbed"] = rows
    # re-solve do proprio ponto (referencia)
    sol, cause = li.solve_wa_convB_instrumented(
        basket="linear", **econ, eps=eps)
    res["base"] = dict(ok=sol is not None, cause=cause,
                       chi=sol["chi"] if sol is not None else None)
    return res


def main():
    deep = json.loads((HERE / "07-tripla-deep-records.json").read_text())
    out = {}
    for label, rec in deep.items():
        econ = {k: (np.array(v) if isinstance(v, list) else v)
                for k, v in rec["econ"].items()}
        out[label] = diagnose(econ, rec["eps"], label)

    (HERE / "12b-diagnose-pi-neighborhood-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    for label, r in out.items():
        print(f"=== {label}  base ok={r['base']['ok']} cause={r['base']['cause']} "
              f"chi={r['base']['chi']}")
        for row in r["perturbed"]:
            print(f"  pi {row['sign']:+1.0f} h=%.0e: ok={row['ok']} "
                  f"cause={row['cause']} r_V={row['r_V']}"
                  % row["h"])


if __name__ == "__main__":
    main()
