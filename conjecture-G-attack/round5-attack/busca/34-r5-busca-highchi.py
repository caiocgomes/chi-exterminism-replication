r"""
Round 5, busca front — targeted high-chi probe of dchi/dpi_V.

Open question from the pi_V census (33): dchi/dpi_V > 0 in 151/151 cases.
Mechanically chi = SV/(SV+SH), dchi/dpiV = (dSV*SH - SV*dSH)/(SV+SH)^2:
with dSH < 0 (Lemma B direction) and dSV > 0 the sign is forced positive,
but as chi -> 1 (SH -> 0, SV large) a flip would require dSV < 0 while SH
is tiny. This probe pushes chi up directly by scaling A_VH (the V sector's
H-input intensity — bigger V sector -> bigger SV) and re-measures
dchi/dpi_V at every level, over multiple base economies and eps.

Run: python3 34-r5-busca-highchi.py [--n-econ 24] [--seed 17]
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


def solve_piV(econ, eps, pi_V, alpha_V=1.0):
    e = {k: v.copy() if isinstance(v, np.ndarray) else v
         for k, v in econ.items()}
    s = sol.solve_wa_convB_piV(eps=eps, eta=0.0, basket="operational",
                               pi_V=pi_V, alpha_V=alpha_V, **e)
    if s is None:
        return None
    if not (0.0 < s["chi"] < 1.0 and s["r_H"] > R_MIN and s["r_V"] > R_MIN):
        return None
    ratios = np.concatenate([s["q_H"] / max(s["q_H"].sum(), 1e-300),
                             s["q_V"] / max(s["q_V"].sum(), 1e-300)])
    if ratios.min() <= GHOST:
        return None
    return s


def fd_piV(econ, eps, pi_V, h=1e-4, which="chi"):
    sp = solve_piV(econ, eps, pi_V + h)
    sm = solve_piV(econ, eps, pi_V - h)
    if sp is None or sm is None:
        return None
    if which == "chi":
        return (sp["chi"] - sm["chi"]) / (2 * h)
    if which == "Sigma_V":
        return (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)
    return (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)


def probe(econ0, eps, lam_list, piV=0.5, name="probe"):
    rows = []
    for lam in lam_list:
        e = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in econ0.items()}
        e["A_VH"] = e["A_VH"] * lam
        s = solve_piV(e, eps, piV)
        if s is None:
            rows.append(dict(name=name, eps=eps, lam=float(lam), viable=False))
            continue
        d = fd_piV(e, eps, piV)
        d5 = fd_piV(e, eps, piV, h=1e-5)
        dSV = fd_piV(e, eps, piV, which="Sigma_V")
        dSH = fd_piV(e, eps, piV, which="Sigma_H")
        rows.append(dict(name=name, eps=eps, lam=float(lam), viable=True,
                         chi=s["chi"], r_V=s["r_V"], r_H=s["r_H"],
                         Sigma_V=s["Sigma_V"], Sigma_H=s["Sigma_H"],
                         dchi_dpiV=d, dchi_dpiV_h5=d5,
                         dSV_dpiV=dSV, dSH_dpiV=dSH,
                         SV_over_SH=float(s["Sigma_V"] / max(s["Sigma_H"], 1e-300))))
    return rows


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=24)
    ap.add_argument("--seed", type=int, default=17)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    lam_list = [1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 35.0, 60.0, 100.0]
    rows = []
    rows += probe(sol.CANAL_A, 0.20, lam_list, name="canal_A")
    rows += probe(sol.CANAL_B_C20, 0.10, lam_list, name="canal_B_C20")
    n_ok = 0
    attempts = 0
    while n_ok < args.n_econ and attempts < args.n_econ * 30:
        attempts += 1
        z = sol.sample_random_z(rng, 2, "random")
        econ, eps = sol.decode_econ(z, 2)
        if solve_piV(econ, eps, 0.0) is None:
            continue
        n_ok += 1
        rows += probe(econ, eps, lam_list, name=f"rand{n_ok}")

    (HERE / "highchi-probe-results.json").write_text(
        json.dumps(rows, indent=1, default=float))

    # summary: chi coverage and dchi/dpiV sign per band
    bands = [(0.5, 0.8), (0.8, 0.95), (0.95, 0.999), (0.999, 1.0)]
    print("chi band          n    dchi/dpiV<0   min d   median d   max d")
    for lo, hi in bands:
        sel = [r for r in rows if r.get("viable") and lo <= r["chi"] < hi]
        if not sel:
            print(f"[{lo:.3f},{hi:.3f})   0     -            -        -        -")
            continue
        ds = [r["dchi_dpiV"] for r in sel if r["dchi_dpiV"] is not None]
        neg = sum(1 for d in ds if d < 0)
        print(f"[{lo:.3f},{hi:.3f})  {len(sel):4d}  {neg:5d}     "
              f"{min(ds):+.3e}  {float(np.median(ds)):+.3e}  {max(ds):+.3e}")
    top = [r for r in rows if r.get("viable")]
    top.sort(key=lambda r: -r["chi"])
    print("top-5 chi:")
    for r in top[:5]:
        print(f"  chi={r['chi']:.6f} lam={r['lam']:>4} dchi/dpiV={r['dchi_dpiV']:+.4e} "
              f"dSV={r['dSV_dpiV']:+.4e} dSH={r['dSH_dpiV']:+.4e}")
    print("results -> highchi-probe-results.json")


if __name__ == "__main__":
    main()
