r"""
Adversarial probe: the pi_H -> 0 region.

The paper documents a degenerate violation outside K under the OLD (hybrid-
convention) solver: dchi/dpi_H = -0.019 at chi0 = 0.322, max_share = 0.980,
pi_H ~= 0.021 (paper-en-part2.tex lines 382/693). Round 4 never sampled this
region: census sampler has pi_H >= 0.05, F2b corners have pi_H >= 0.3. Its
artifact claim covers only the -4.5e-5 record (max_share 0.99, chi0 0.01,
pi_H 0.622). Here we sweep pi_H -> 0 in the canonical WA system, on
concentrated-basket corner economies, both linear and operational baskets,
and FD-verify any chidot <= 0.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R4 = HERE.parent.parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, R4 / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f2b = _load("f2sharp", "28-round4-F2b-sharpness.py")

EPS_BAND = (0.10, 0.15, 0.20)
PI_GRID = [0.005, 0.01, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.08, 0.1]


def evaluate(econ, eps, basket):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, **econ)
    if sol is None or not (0.0 < sol["chi"] < 1.0):
        return None
    cd = f2.closed_dots(sol, econ, eps)
    b_H = sol["b_H"]
    return dict(
        chi0=sol["chi"], chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
        Sdot_H=cd["Sdot_H"], D2=cd["D2"],
        max_share=float(b_H.max() / b_H.sum()),
        composite=(1.0 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"]),
        r_V=sol["r_V"], r_H=sol["r_H"])


def fd_verify(econ, eps, basket, h):
    pi = econ["pi_H"]
    sp = f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket,
                           **{**econ, "pi_H": pi + h})
    sm = f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket,
                           **{**econ, "pi_H": pi - h})
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2.0 * h)


def main():
    rng = np.random.default_rng(20260817)
    out = dict(n_viable=0, n_violations=[0, 0, 0], lowest=[], fd_verified=[])
    n_samples = 6000
    for i in range(n_samples):
        econ = f2b.sample_adversarial(rng)
        # force the pi_H -> 0 region (the paper's -0.019 record lives here)
        econ = {**econ, "pi_H": float(rng.choice(PI_GRID))}
        eps = float(EPS_BAND[i % 3])
        for basket in ("linear", "operational"):
            info = evaluate(econ, eps, basket)
            if info is None:
                continue
            out["n_viable"] += 1
            out["n_violations"][0] += int(info["Sdot_V"] <= 0)
            out["n_violations"][1] += int(info["Sdot_H"] >= 0)
            out["n_violations"][2] += int(info["chidot"] <= 0)
            rec = {**info, "basket": basket, "eps": eps, "pi_H": econ["pi_H"]}
            out["lowest"].append(rec)
            out["lowest"].sort(key=lambda r: r["chidot"])
            out["lowest"] = out["lowest"][:6]
            if info["chidot"] <= 0:
                fd = {h: fd_verify(econ, eps, basket, h)
                      for h in (1e-3, 1e-4, 1e-5)}
                out["fd_verified"].append(dict(rec=rec, fd=fd))

    (HERE / "piH_zero_probe_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
