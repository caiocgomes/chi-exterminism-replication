r"""
Round 5, busca front — the pi_V channel (Q8's second half).

Round 4 fixed pi_V = 0. The paper's Q8 (thm:q8-restated) claims, under the
linear-additive basket eq:bH-endogenous
  b_H = b_min + pi_H alpha_H (Sigma_H/L_H) eta + pi_V alpha_V (Sigma_V/L_H) eta:
    dchi/dpi_H > 0  and  dchi/dpi_V < 0.

This script extends the canonical WA solver with the pi_V term and measures
both derivatives by central finite differences (h in {1e-4, 1e-5}) on:
  * the historical falsifiers (Canal A, Canal B/C2.0),
  * the round-4 sampler region (random batch),
  * high-pi_V corners (pi_V up to 0.95),
  * the mixed-composition caveat of the paper (eta_V != eta_H).

Verdict: sign census of dchi/dpi_V and dchi/dpi_H at pi_V > 0.

Run: python3 33-r5-busca-piV.py [--n-econ 60] [--seed 11]
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "sol", HERE / "30-r5-busca-solver.py")
sol = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sol)

R_MIN = sol.R_MIN
GHOST = sol.GHOST_RATIO


def solve_piV(econ, eps, pi_V, alpha_V=1.0, eta=None, basket="operational"):
    """Canonical WA + full endogenous basket at (pi_H, pi_V)."""
    e = {k: v.copy() if isinstance(v, np.ndarray) else v
         for k, v in econ.items()}
    if eta is not None:
        e["eta_compose"] = eta
    s = sol.solve_wa_convB_piV(eps=eps, eta=0.0, basket=basket,
                               pi_V=pi_V, alpha_V=alpha_V, **e)
    if s is None:
        return None
    # canonical filters
    if not (0.0 < s["chi"] < 1.0 and s["r_H"] > R_MIN and s["r_V"] > R_MIN):
        return None
    ratios = np.concatenate([s["q_H"] / max(s["q_H"].sum(), 1e-300),
                             s["q_V"] / max(s["q_V"].sum(), 1e-300)])
    if ratios.min() <= GHOST:
        return None
    return s


def fd_piV(econ, eps, pi_V, h=1e-4, which="chi", alpha_V=1.0, eta=None):
    sp = solve_piV(econ, eps, pi_V + h, alpha_V, eta)
    sm = solve_piV(econ, eps, pi_V - h, alpha_V, eta)
    if sp is None or sm is None:
        return None
    if which == "chi":
        return (sp["chi"] - sm["chi"]) / (2 * h)
    if which == "Sigma_V":
        return (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)
    return (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)


def fd_piH_full(econ, eps, pi_V, h=1e-4, alpha_V=1.0, eta=None):
    """dchi/dpi_H under the full basket at given pi_V."""
    def at(piH):
        e = {k: v.copy() if isinstance(v, np.ndarray) else v
             for k, v in econ.items()}
        e["pi_H"] = piH
        return solve_piV(e, eps, pi_V, alpha_V, eta)
    sp, sm = at(econ["pi_H"] + h), at(econ["pi_H"] - h)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2 * h)


def evaluate_one(name, econ, eps, pi_V_list=(0.0, 0.1, 0.5, 0.9), alpha_V=1.0,
                 eta=None):
    out = dict(name=name, eps=eps)
    for pv in pi_V_list:
        s = solve_piV(econ, eps, pv, alpha_V, eta)
        if s is None:
            out[f"piV{pv}"] = None
            continue
        dchiV = fd_piV(econ, eps, pv, h=1e-4, alpha_V=alpha_V, eta=eta)
        dchiV5 = fd_piV(econ, eps, pv, h=1e-5, alpha_V=alpha_V, eta=eta)
        dchiH = fd_piH_full(econ, eps, pv, alpha_V=alpha_V, eta=eta)
        out[f"piV{pv}"] = dict(chi=s["chi"], r_V=s["r_V"], r_H=s["r_H"],
                               dchi_dpiV=dchiV, dchi_dpiV_h5=dchiV5,
                               dchi_dpiH=dchiH,
                               Sigma_V=s["Sigma_V"], Sigma_H=s["Sigma_H"])
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=60)
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    rows = []

    # historical falsifiers
    rows.append(evaluate_one("canal_A", sol.CANAL_A, 0.20))
    rows.append(evaluate_one("canal_B_C20", sol.CANAL_B_C20, 0.10))

    # random batch (round-4 region) + high-piV corners
    n_ok = 0
    attempts = 0
    while n_ok < args.n_econ and attempts < args.n_econ * 40:
        attempts += 1
        n = 2 if (attempts % 3) else 3
        z = sol.sample_random_z(rng, n, "random")
        econ, eps = sol.decode_econ(z, n)
        s0 = solve_piV(econ, eps, 0.0)
        if s0 is None:
            continue
        n_ok += 1
        rows.append(evaluate_one(f"rand{n_ok}_n{n}", econ, eps,
                                 pi_V_list=(0.0, 0.1, 0.5, 0.95)))

    # mixed-composition caveat: eta_V != eta_H on a subsample
    for i, r in enumerate(rows[: max(1, args.n_econ // 3)]):
        if "piV0" not in r or r["piV0"] is None:
            continue
        # build eta_V as anti-aligned with eta_H
        name = r["name"]
        if not name.startswith("rand"):
            continue
        z = sol.sample_random_z(rng, 2 if "n2" in name else 3, "random")
        econ, eps = sol.decode_econ(z, 2 if "n2" in name else 3)
        eta_H = econ["eta_compose"]
        eta_V = np.flip(eta_H).copy()
        rows.append(evaluate_one(f"mixed_{name}", econ, eps,
                                 pi_V_list=(0.1, 0.5), eta=eta_V))

    (HERE / "piV-results.json").write_text(
        json.dumps(rows, indent=1, default=float))

    # sign census
    n_dchiv = 0
    neg_dchiv = 0
    pos_dchiv = 0
    n_dchih = 0
    neg_dchih = 0
    for r in rows:
        for k, v in r.items():
            if k.startswith("piV") and v is not None and v["dchi_dpiV"] is not None:
                n_dchiv += 1
                if v["dchi_dpiV"] < 0:
                    neg_dchiv += 1
                else:
                    pos_dchiv += 1
            if k.startswith("piV") and v is not None and v["dchi_dpiH"] is not None:
                n_dchih += 1
                if v["dchi_dpiH"] < 0:
                    neg_dchih += 1
    print(f"dchi/dpi_V: {neg_dchiv}/{n_dchiv} negative (Q8 claim: all)")
    print(f"dchi/dpi_H (full basket, pi_V>0): {neg_dchih}/{n_dchih} negative "
          f"(Q8 claim: 0)")
    worst = None
    for r in rows:
        for k, v in r.items():
            if k.startswith("piV") and v is not None and v["dchi_dpiV"] is not None:
                if v["dchi_dpiV"] >= 0 and (worst is None
                                            or v["dchi_dpiV"] > worst["val"]):
                    worst = dict(name=r["name"], piV=k, val=v["dchi_dpiV"],
                                 chi=v["chi"], dchiH=v["dchi_dpiH"])
    print("worst non-negative dchi/dpi_V:", json.dumps(worst, default=float))
    print("results -> piV-results.json")


if __name__ == "__main__":
    main()
