r"""
Adversarial independent verification of the piV finding (atk-busca, adjudicated
by coord as PAPER-level): dchi/dpi_V > 0 in 51/51 economies under the paper's
full operational basket (alpha_V = 1) in the canonical WA system, contradicting
the paper's Q8 second clause (dchi/dpi_V < 0, paper-en-part1.tex:55) and the
scalar theorem status claimed at part1:857(i).

Ruler applied here (same as for any reported violation):
  (i)   reproduce with the canonical block (f0.solve_wa_convB + the front's
        solve_wa_convB_piV, which is a structural copy of F0's outer fixed
        point with the extended basket -- audited: iterates the
        b_H -> q_H -> Sigma_V -> b_H circularity to tol 1e-13, residual gate
        max(F1-F6) < 1e-9);
  (ii)  independent central finite differences at h in {1e-3, 1e-4, 1e-5};
  (iii) non-degenerate: chi in (0, 1), r_V, r_H > 0 (report them);
  (iv)  scalar n=1 case (paper's declared theorem register): 10 random
        economies, central FD, sign census.

Run:  .venv/bin/python verify_piV_finding.py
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
busca = _load("busca", "30-r5-busca-solver.py", base=HERE.parent / "busca")

BASKET = "operational"


def chi_at(econ, eps, pi_V):
    sol = busca.solve_wa_convB_piV(eps=eps, pi_V=pi_V, alpha_V=1.0,
                                   basket=BASKET, **econ)
    if sol is None:
        return None
    return sol


def fd_central(econ, eps, pi_V0, h):
    sp = chi_at(econ, eps, pi_V0 + h)
    sm = chi_at(econ, eps, pi_V0 - h)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2.0 * h)


def fd_forward(econ, eps, pi_V0, h):
    s0 = chi_at(econ, eps, pi_V0)
    sp = chi_at(econ, eps, pi_V0 + h)
    if s0 is None or sp is None:
        return None
    return (sp["chi"] - s0["chi"]) / h


def main():
    out = {}

    # --- (1) canal_B_C20 at eps 0.1 (front's record: dchi_dpiV = +0.06676)
    econ = busca.CANAL_B_C20
    eps = 0.1
    s0 = chi_at(econ, eps, 0.0)
    out["canalB_chi_piV0"] = None if s0 is None else s0["chi"]
    out["canalB_rV_piV0"] = None if s0 is None else s0["r_V"]
    fwd = {str(h): fd_forward(econ, eps, 0.0, h) for h in (1e-2, 1e-3, 1e-4)}
    out["canalB_forward_from_0"] = fwd
    cen = {str(h): fd_central(econ, eps, 0.1, h) for h in (1e-3, 1e-4, 1e-5)}
    out["canalB_central_at_0.1"] = cen

    # --- (2) scalar n=1 census (paper's theorem register at part1:857(i))
    rng = np.random.default_rng(20260819)
    scalar = []
    for i in range(10):
        a = float(rng.uniform(0.20, 0.90))
        b = float(rng.uniform(0.10, 0.70))
        v = float(rng.uniform(0.05, 0.50))
        h = float(rng.uniform(0.05, 0.50))
        l = float(rng.uniform(0.20, 1.50))
        # b_min must sit in the F3 bracket: p_H(0)*b_H < 1 with p_H(0) ~ 1,
        # so b_min ~ 0.15-0.6 (the 2D sampler's scale), not ~1-2
        c = float(rng.uniform(0.15, 0.60))
        ec = dict(A_VV=np.array([[a]]), A_HH=np.array([[b]]),
                  A_VH=np.array([[v]]), tilde_A_HV=np.array([[h]]),
                  l_H=np.array([l]), b_min=np.array([c]),
                  eta_compose=np.array([1.0]), alpha_H=float(rng.uniform(0.2, 1.5)),
                  pi_H=float(rng.uniform(0.3, 0.9)), L_H=1.0)
        eps = float(rng.choice([0.10, 0.15, 0.20]))
        s0 = chi_at(ec, eps, 0.0)
        if s0 is None:
            scalar.append(dict(i=i, viable=False)); continue
        der = fd_central(ec, eps, 0.1, 1e-4)
        scalar.append(dict(i=i, viable=True, chi0=s0["chi"],
                           r_V=s0["r_V"], r_H=s0["r_H"],
                           dchi_dpiV_fd=der))
    out["scalar_n1"] = dict(
        n_viable=sum(1 for r in scalar if r.get("viable")),
        all_positive=all(r.get("dchi_dpiV_fd") is not None and r["dchi_dpiV_fd"] > 0
                         for r in scalar if r.get("viable")),
        records=scalar)

    (HERE / "verify_piV_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
