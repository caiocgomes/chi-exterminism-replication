r"""
Round 5, busca front — boundary walks on the canonical WA system.

Three walks (mission item 3):
  W1 ghost-sector boundary: the historical Canal A economy sits at min
     quantity share ~ 5.5e-4 < 1e-3 (excluded by the canonical filter).
     Walk the small sector's inputs (A_VH row 1 * lambda) until the share
     crosses 1e-3, and evaluate chidot just inside the domain.
  W2 viability boundaries: (a) r_H -> 1e-6 by scaling the basket level;
     (b) r_V -> 1e-6 by pushing rho(A_VV) -> 1 (Canal B regime).
  W3 eps edges: evaluate a batch of adversarial economies at
     eps in {0.05, 0.10, 0.15, 0.20, 0.25, 0.30} (band edges + outside).

Also reports the raw (unfiltered) chidot of Canal A and C2.0 for the record.

Run: python3 32-r5-busca-boundary.py [--outdir HERE]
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


def eval_row(name, econ, eps, filt=True):
    s = sol.f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if s is None:
        return dict(name=name, eps=eps, viable=False)
    ok, info, res = sol.full_audit(econ, s, eps)
    if not filt:
        ok = True
        info = dict(min_quantity_share=float(np.concatenate(
            [s["q_H"] / s["q_H"].sum(), s["q_V"] / s["q_V"].sum()]).min()))
    cd = sol.f2_closed_dots(s, econ, eps)
    fd = sol.chidot_fd(econ, eps)
    return dict(name=name, eps=eps, viable=ok, chi=s["chi"], r_V=s["r_V"],
                r_H=s["r_H"], max_share=float(s["b_H"].max() / s["b_H"].sum()),
                min_q=info.get("min_quantity_share"),
                chidot_cf=cd["chidot"], chidot_fd=fd,
                Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"], D2=cd["D2"],
                max_residual=info.get("max_residual"),
                reason=info.get("reason"))


def walk_ghost(canal_econ, name, n_pts=40, seed=5):
    """Scale A_VH row 1 (small V sector's H-inputs) by lambda in
    [1, 20]; find where min quantity share crosses 1e-3; report chidot
    just inside the canonical domain."""
    def cp(d):
        return {k: (v.copy() if isinstance(v, np.ndarray) else v)
                for k, v in d.items()}
    rng = np.random.default_rng(seed)
    rows = []
    for t in range(n_pts):
        lam = 10 ** (t / (n_pts - 1) * 1.6)          # 1 -> ~40
        econ = cp(canal_econ)
        econ["A_VH"] = econ["A_VH"].copy()
        econ["A_VH"][1, :] *= lam
        rows.append(eval_row(f"{name}_ghostwalk", econ, 0.20))
    return rows


def walk_rH_boundary(econ, name, n_pts=30, seed=7):
    """Scale b_min (basket level) up until r_H -> 1e-6; chidot along it."""
    rng = np.random.default_rng(seed)
    rows = []
    scale0 = float(econ["b_min"].sum())
    for t in range(n_pts):
        f = 1.0 + 3.0 * t / (n_pts - 1)               # 1x .. 4x basket level
        e = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in econ.items()}
        e["b_min"] = e["b_min"] / scale0 * (scale0 * f)
        rows.append(eval_row(f"{name}_rH_walk", e, 0.15))
    return rows


def walk_rhoVV(econ, name, n_pts=25, seed=9):
    """Push rho(A_VV) from its current value toward 0.99; r_V -> 1e-6."""
    rng = np.random.default_rng(seed)
    rho0 = sol.f0.spectral_radius(econ["A_VV"])
    rows = []
    for t in range(n_pts):
        rho_t = rho0 + (0.99 - rho0) * t / (n_pts - 1)
        e = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in econ.items()}
        e["A_VV"] = e["A_VV"] / sol.f0.spectral_radius(e["A_VV"]) * rho_t
        rows.append(eval_row(f"{name}_rhoVV_walk", e, 0.15))
    return rows


def walk_eps(batch, eps_list):
    rows = []
    for name, econ in batch:
        for eps in eps_list:
            rows.append(eval_row(name, econ, eps))
    return rows


def main():
    # W0: raw record of historical falsifiers (filters OFF for the record,
    # ON for the verdict)
    hist = []
    for name, econ in [("canal_A", sol.CANAL_A), ("canal_B_C20", sol.CANAL_B_C20)]:
        for eps in (0.10, 0.15, 0.20, 0.25):
            hist.append(eval_row(name, econ, eps, filt=False))
            hist.append(eval_row(name, econ, eps, filt=True))

    out = {"W0_historical_raw": hist}
    out["W1_ghost_canal_A"] = walk_ghost(sol.CANAL_A, "canalA")
    out["W1_ghost_canal_B"] = walk_ghost(sol.CANAL_B_C20, "canalB")
    out["W2_rH_canal_A"] = walk_rH_boundary(sol.CANAL_A, "canalA")
    out["W2_rH_canal_B"] = walk_rH_boundary(sol.CANAL_B_C20, "canalB")
    out["W2_rhoVV_canal_B"] = walk_rhoVV(sol.CANAL_B_C20, "canalB")

    # W3: eps edges on a fixed adversarial batch (round-4 sampler extremes)
    rng = np.random.default_rng(42)
    batch = [("canal_A", sol.CANAL_A), ("canal_B_C20", sol.CANAL_B_C20)]
    for t in range(20):
        z = sol.sample_random_z(rng, 2, "random")
        e, _ = sol.decode_econ(z, 2)
        batch.append((f"rand{t}", e))
    out["W3_eps_edges"] = walk_eps(
        batch, [0.05, 0.10, 0.15, 0.20, 0.25, 0.30])

    (HERE / "boundary-walks-results.json").write_text(
        json.dumps(out, indent=1, default=float))

    # human summary: any negative chidot in viable rows?
    n_neg = 0
    for walk, rows in out.items():
        for r in rows:
            if r.get("viable") and r.get("chidot_cf") is not None \
                    and r["chidot_cf"] <= 0:
                n_neg += 1
                print(f"NEG {walk}: {json.dumps({k: v for k, v in r.items()
                      if k not in ('name',)})}", flush=True)
    print(f"boundary walks: {n_neg} viable rows with chidot <= 0")
    print("results -> boundary-walks-results.json")


if __name__ == "__main__":
    main()
