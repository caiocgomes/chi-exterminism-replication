r"""
05-refine-c2 — descida local a partir dos pontos mais baixos (chidot) da
regiao C2 (04-c2-region-probe). Pergunta: na regiao do falsificador historico,
a descida local empurra chidot / Sdot_V abaixo do plateau do round 4
(+1.1e-6) ou encontra valor negativo?

Re-roda o sampler de 04 com o mesmo seed (reproduzivel), retem os 20 menores
chidot com suas economias, e aplica descida local (perturb multiplicativo
identico ao do 28) com varios sigmas.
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
s04 = _load("s04", "04-c2-region-probe.py")

EPS_BAND = (0.10, 0.15, 0.20)


def eval_viable(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0 < sol["chi"] < 1):
        return None, None
    return sol, f2.closed_dots(sol, econ, eps)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=4242)
    ap.add_argument("--n-cands", type=int, default=20)
    ap.add_argument("--steps", type=int, default=300)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    lowest = []
    for i in range(args.n_samples):
        n = 2 if (i % 4) else 3
        econ, struct = s04.sample_c2_region(rng, n)
        eps = float(EPS_BAND[i % 3])
        sol, cd = eval_viable(econ, eps)
        if sol is None:
            continue
        lowest.append((cd["chidot"], econ, eps, sol))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_cands]

    out = {}
    for sigma in (0.08, 0.02, 0.005, 0.001):
        rng2 = np.random.default_rng(777 + int(sigma * 10000))
        finals = []
        neg_found = 0
        min_SV = np.inf
        min_SV_info = None
        for chidot0, econ0, eps0, sol0 in lowest:
            best, best_econ = chidot0, econ0
            bH0 = sol0["b_H"]
            for _ in range(args.steps):
                cand = s04_sample_perturb(best_econ, rng2, sigma)
                sol, cd = eval_viable(cand, eps0)
                if sol is None:
                    continue
                if cd["chidot"] < best:
                    best, best_econ = cd["chidot"], cand
                    if cd["Sdot_V"] < min_SV:
                        min_SV = cd["Sdot_V"]
                        min_SV_info = dict(
                            Sdot_V=cd["Sdot_V"], chidot=cd["chidot"],
                            chi0=sol["chi"], eps=eps0)
            finals.append(best)
            if best < 0:
                neg_found += 1
        out[str(sigma)] = dict(
            min_final=min(finals),
            finals_under_1e6=sum(1 for f in finals if f < 1e-6),
            finals_under_1e5=sum(1 for f in finals if f < 1e-5),
            neg_found=neg_found,
            min_SdotV_seen=min_SV,
            min_SdotV_info=min_SV_info,
        )
    out["seed"] = args.seed
    out["n_cands"] = args.n_cands
    (HERE / "05-refine-c2-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


def s04_sample_perturb(econ, rng, sigma):
    """Mesma perturb do 28, adaptada aos campos do sampler C2."""
    out = {}
    for k, v in econ.items():
        if isinstance(v, np.ndarray):
            out[k] = np.abs(v * (1.0 + sigma * rng.standard_normal(v.shape)))
        elif k in ("alpha_H", "pi_H"):
            out[k] = float(np.clip(v * (1.0 + sigma * rng.standard_normal()),
                                   0.01, 0.99 if k == "pi_H" else 5.0))
        else:
            out[k] = v
    return out


if __name__ == "__main__":
    main()
