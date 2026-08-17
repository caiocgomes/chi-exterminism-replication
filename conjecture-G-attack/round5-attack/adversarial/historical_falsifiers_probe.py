r"""
Adversarial probe: re-run the HISTORICAL falsifier economies (pre-F1, mixed
conventions) through the canonical WA block F0. Round 4 claimed 0 violations
in the canonical system, but its samplers cannot reach the Canal-A manifold
(A_VH up to ~1.5; round-4 sampler caps A_VH at 0.5-0.6). If a historical
falsifier violates Q8 under the canonical system, the "0 violations" claims
(C1/C2/C6) have an untested region; if not, the region is certified but was
never documented as covered.

Also sweeps eps and pi_H around each falsifier (the band is [0.1, 0.2]; the
historical eps for Canal A was 0.193).
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R4 = HERE.parent.parent


def _load(name, fname, base=R4):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")
busca = _load("busca", "30-r5-busca-solver.py", base=HERE.parent / "busca")

CANAL_A = busca.CANAL_A
CANAL_B_C20 = busca.CANAL_B_C20


def probe(econ, eps, pi_sweep=None):
    """Evaluate at base pi_H and (optionally) sweep pi_H."""
    rows = []
    pis = [econ["pi_H"]] if pi_sweep is None else pi_sweep
    for pi in pis:
        ec = {**econ, "pi_H": float(pi)}
        sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **ec)
        if sol is None or not (0.0 < sol["chi"] < 1.0):
            rows.append(dict(pi_H=pi, viable=False))
            continue
        cd = f2.closed_dots(sol, ec, eps)
        ob = f3.lemmaB_objects(sol, ec, eps)
        rows.append(dict(
            pi_H=pi, viable=True, chi0=sol["chi"],
            chidot=cd["chidot"], Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
            r_V=sol["r_V"], r_H=sol["r_H"], D2=cd["D2"], Delta=ob["Delta"],
            margin=ob["margin"],
            max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
            composite=(1.0 + sol["r_V"]) * f0.spectral_radius(ec["A_VV"])))
    return rows


def fd_verify(econ, eps, h):
    pi = econ["pi_H"]
    kw = dict(eps=eps, eta=0.0, basket="linear")
    sp = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2.0 * h)


def main():
    out = {}

    # --- Canal A: band points + eps sweep + pi sweep
    out["CANAL_A"] = {}
    for eps in (0.10, 0.15, 0.19307459206889727, 0.20, 0.25, 0.30):
        out["CANAL_A"][str(eps)] = probe(CANAL_A, eps)
    # pi_H sweep at the historical eps
    out["CANAL_A"]["pi_sweep_eps0.193"] = probe(
        CANAL_A, 0.19307459206889727,
        pi_sweep=[0.05, 0.2, 0.4, 0.6, 0.8, 0.95, 0.98])
    # FD verification at the base point
    fd = {}
    for h in (1e-3, 1e-4, 1e-5):
        fd[str(h)] = fd_verify(CANAL_A, 0.19307459206889727, h)
    out["CANAL_A"]["fd_base_eps0.193"] = fd

    # --- Canal B (C2.0)
    out["CANAL_B_C20"] = {}
    for eps in (0.10, 0.103, 0.15, 0.20):
        out["CANAL_B_C20"][str(eps)] = probe(CANAL_B_C20, eps)
    out["CANAL_B_C20"]["pi_sweep_eps0.103"] = probe(
        CANAL_B_C20, 0.103, pi_sweep=[0.01, 0.05, 0.1, 0.2, 0.5, 0.9])

    (HERE / "historical_falsifiers_probe_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
