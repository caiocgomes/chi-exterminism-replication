"""
08-repro-seeds — reprodutibilidade do censo C1 com seeds adicionais
(coord: "rode o censo com >=2 seeds adicionais (ex: 2027, 2028) e compare
counts/violacoes; reporte divergencias") + T2/T13: fracao de economias que
resolve em 1, 2 ou 3 eps (bandas parciais) e assimetria por regiao.

Mesmo loop do 27 (prior f0.sample_economy, eps na banda, mesmo criterio de
aceite), com seed parametrizado e sem gate A0 / validacao FD / multiplicador
(ja cobertos por F01/F05). Para cada economia registra quantos dos 3 eps
resolveram e a causa de morte por eps.

Run: .venv/bin/python 08-repro-seeds.py [--n-econ 3000]
     [--seeds 2027 2028]
Output: 08-repro-seeds-results.json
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
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
li = _load("linst", "lib_instrument.py")

EPS_BAND = (0.10, 0.15, 0.20)


def run_seed(seed, n_econ):
    rng = np.random.default_rng(seed)
    counts = dict(K=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0),
                  nonK=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0))
    eps_solved = {0: 0, 1: 0, 2: 0, 3: 0}
    region_tab = {}
    ms_tab = {}
    deaths = {}
    worst = []
    accepted, attempts = 0, 0
    while accepted < n_econ and attempts < n_econ * 80:
        attempts += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        n_solved = 0
        rhoVV = f0.spectral_radius(econ["A_VV"])
        prim_key = ("rhoVV>=0.5" if rhoVV >= 0.5 else "rhoVV<0.5",
                    "piH<=0.3" if econ["pi_H"] <= 0.3 else "piH>0.3",
                    "alphaH<=0.2" if econ["alpha_H"] <= 0.2 else "alphaH>0.2")
        rk = "|".join(prim_key)
        for eps in EPS_BAND:
            sol, death = li.solve_wa_convB_instrumented(
                eps=eps, eta=0.0, basket="linear", **econ)
            deaths[death] = deaths.get(death, 0) + 1
            if sol is None or not (0 < sol["chi"] < 1):
                continue
            n_solved += 1
            cd = f2.closed_dots(sol, econ, eps)
            isK, kinfo = f2.in_K(sol, econ)
            bucket = counts["K" if isK else "nonK"]
            bucket["n"] += 1
            if not (cd["Sdot_V"] > 0):
                bucket["lemmaA_viol"] += 1
            if not (cd["Sdot_H"] < 0):
                bucket["lemmaB_viol"] += 1
            if not (cd["chidot"] > 0):
                bucket["q8_viol"] += 1
            ms = float(sol["b_H"].max() / sol["b_H"].sum())
            ms_tab.setdefault(rk, []).append(ms)
            if not (cd["chidot"] > 0) or (isK and (not (cd["Sdot_V"] > 0) or
                                                   not (cd["Sdot_H"] < 0))):
                worst.append(dict(eps=eps, isK=isK, chidot=cd["chidot"],
                                  Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                                  econ={k: (v.tolist() if isinstance(v, np.ndarray)
                                            else v) for k, v in econ.items()}))
        eps_solved[n_solved] += 1
        region_tab.setdefault(rk, [0, 0, 0, 0])[n_solved] += 1
        accepted += 1
    return dict(counts=counts, eps_solved=eps_solved, deaths=deaths,
                n_region=len(region_tab), region_tab=region_tab,
                ms_by_region={k: (float(np.min(v)), float(np.max(v)))
                              for k, v in ms_tab.items()},
                n_worst=len(worst), worst=worst[:20], accepted=accepted,
                attempts=attempts)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=3000)
    ap.add_argument("--seeds", type=int, nargs="+", default=[2027, 2028])
    args = ap.parse_args()
    out = {}
    for seed in args.seeds:
        print(f"running seed {seed}...", flush=True)
        out[str(seed)] = run_seed(seed, args.n_econ)
        print(json.dumps({k: v for k, v in out[str(seed)].items()
                          if k != "worst"}, indent=1)[:1500], flush=True)
    (HERE / "08-repro-seeds-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    # comparativo
    for seed in args.seeds:
        r = out[str(seed)]
        tot = r["counts"]["K"]["n"] + r["counts"]["nonK"]["n"]
        viol = (r["counts"]["K"]["lemmaA_viol"] + r["counts"]["K"]["q8_viol"]
                + r["counts"]["nonK"]["lemmaA_viol"]
                + r["counts"]["nonK"]["q8_viol"])
        print(f"seed {seed}: equilibrios={tot}, violacoes A/Q8={viol}, "
              f"eps_solved={r['eps_solved']}")


if __name__ == "__main__":
    main()
