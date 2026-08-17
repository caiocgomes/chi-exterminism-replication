"""
09-c2-eps-bands — T2/T13 na regiao do falsificador C2: fracao de economias
que resolve em 1, 2 ou 3 eps e assimetria por estrutura (A_VV dominante-
diagonal vs quase-ciclica n=2 vs ciclica n=3), com causas de morte.

Complementa o 08 (mesma pergunta no prior do censo): o canal B e a regiao
onde a banda parcial mais importaria (rho perto de 1 torna o equilibrio
fragil em eps; se so um eps resolve, o gate do censo "resolve nos 3"
exclui a economia).

Run: .venv/bin/python 09-c2-eps-bands.py [--n-econ 2000] [--seed 6060]
Output: 09-c2-eps-bands-results.json
"""

from __future__ import annotations

import argparse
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
f2 = _load("f2census", "27-round4-F2-census.py")
li = _load("linst", "lib_instrument.py")
s04 = _load("s04", "04-c2-region-probe.py")

EPS_BAND = (0.10, 0.15, 0.20)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=6060)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    per_structure = {}
    deaths = {}
    total = dict(n=0, solved={0: 0, 1: 0, 2: 0, 3: 0})
    for i in range(args.n_econ):
        n = 2 if (i % 4) else 3
        econ, struct = s04.sample_c2_region(rng, n)
        skey = {0: "dominant-diag", 1: "cyclic-n2", 2: "cyclic-n3"}.get(
            int(struct), "unknown")
        row = per_structure.setdefault(
            skey, dict(n=0, solved={0: 0, 1: 0, 2: 0, 3: 0},
                       eps_solved_hist=[]))
        row["n"] += 1
        total["n"] += 1
        n_solved = 0
        for eps in EPS_BAND:
            sol, death = li.solve_wa_convB_instrumented(
                eps=eps, eta=0.0, basket="linear", **econ)
            deaths[death] = deaths.get(death, 0) + 1
            if sol is None:
                continue
            if 0 < sol["chi"] < 1:
                n_solved += 1
        total["solved"][n_solved] += 1
        row["solved"][n_solved] += 1
        row["eps_solved_hist"].append(n_solved)

    for skey, row in per_structure.items():
        hist = np.array(row["eps_solved_hist"])
        row["frac_ge2"] = float((hist >= 2).mean())
        row["frac_ge1"] = float((hist >= 1).mean())
        row.pop("eps_solved_hist")

    out = dict(n_econ=args.n_econ, seed=args.seed, deaths=deaths,
               total_solved=total["solved"], per_structure=per_structure)
    (HERE / "09-c2-eps-bands-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
