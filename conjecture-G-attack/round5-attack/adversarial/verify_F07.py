r"""
Adversarial independent verification of F07 (atk-amostral; adjudicated by
coord as CONFIRMADO): the FIRST verified Lemma A + Q8 violation in the
canonical WA system, outside K (max_share 0.920, chi0 0.0248, eps 0.1,
pi_H 0.0785, alpha_H 0.0112, A_VH_max 0.697).

Ruler applied (the same as for any reported violation):
  (i)   reproduce with the canonical block f0.solve_wa_convB on the economy
        serialized by the front (amostral/06-negative-verification.json);
  (ii)  INDEPENDENT central finite differences through the F0 solver (my own
        driver code and h grid, NOT f2.fd_dots) at h in {1e-3, 1e-4, 1e-5, 1e-6}
        for Sdot_V, Sdot_H, chidot;
  (iii) direct operational-basket check: chidot via solve_wa_convB
        basket="operational" (the paper's Q8 object), FD through the solver;
  (iv)  non-degeneracy gates: r > 1e-6, min quantity share > 1e-3,
        chi in (0,1), rho(A_VV) < 1, b_min > 0, pi_H/alpha_H off clips;
  (v)   fat-region check with MY OWN seed: 200 multiplicative neighbors at
        sigma = 0.005, persistence rates of chidot < 0 and Sdot_V < 0;
  (vi)  K membership via f2.in_K.

Run:  .venv/bin/python verify_F07.py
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
f2 = _load("f2census", "27-round4-F2-census.py")

GHOST = 1e-3
R_MIN = 1e-6


def load_econ():
    rec = json.load(open(HERE.parent / "amostral" / "06-negative-verification.json"))
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in rec["econ"].items()}
    return econ, rec["found"]["eps"]


def fd_central(econ, eps, h, basket="linear"):
    """Central FD of Sigma_V, Sigma_H, chi through the F0 solver."""
    pi = econ["pi_H"]
    kw = dict(eps=eps, eta=0.0, basket=basket)
    sp = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp is None or sm is None:
        return None
    return dict(
        Sdot_V=(sp["Sigma_V"] - sm["Sigma_V"]) / (2.0 * h),
        Sdot_H=(sp["Sigma_H"] - sm["Sigma_H"]) / (2.0 * h),
        chidot=(sp["chi"] - sm["chi"]) / (2.0 * h))


def main():
    econ, eps = load_econ()
    out = {"eps": eps}

    # --- (i) canonical equilibrium
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    assert sol is not None, "solver returned None"
    out["residual"] = sol["system_residual"]
    out["r_V"], out["r_H"] = sol["r_V"], sol["r_H"]
    out["chi0"] = sol["chi"]
    out["Sigma_V"], out["Sigma_H"] = sol["Sigma_V"], sol["Sigma_H"]

    # --- (iv) degeneracy gates
    qH, qV = sol["q_H"], sol["q_V"]
    out["min_q_share"] = min(float(qH.min() / qH.sum()),
                             float(qV.min() / qV.sum()))
    out["max_share"] = float(sol["b_H"].max() / sol["b_H"].sum())
    out["rho_A_VV"] = f0.spectral_radius(econ["A_VV"])
    out["composite"] = (1.0 + sol["r_V"]) * out["rho_A_VV"]
    out["b_min_min"] = float(econ["b_min"].min())
    out["gates"] = dict(
        r_ok=sol["r_V"] > R_MIN and sol["r_H"] > R_MIN,
        q_share_ok=out["min_q_share"] > GHOST,
        chi_ok=0.0 < sol["chi"] < 1.0,
        rho_ok=out["rho_A_VV"] < 1.0,
        b_min_ok=out["b_min_min"] > 0.0,
        clips_ok=not (econ["pi_H"] <= 0.0101 or econ["pi_H"] >= 0.99
                      or econ["alpha_H"] <= 0.0101))

    # --- (ii) closed form vs MY central FD, 4 h's
    cd = f2.closed_dots(sol, econ, eps)
    out["closed"] = dict(Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                         chidot=cd["chidot"])
    out["fd"] = {}
    for h in (1e-3, 1e-4, 1e-5, 1e-6):
        out["fd"][str(h)] = fd_central(econ, eps, h)

    # --- (iii) operational basket (paper's Q8 object), direct FD
    sol_op = f0.solve_wa_convB(eps=eps, eta=0.0, basket="operational", **econ)
    out["operational"] = {}
    if sol_op is not None:
        out["operational"]["chi0"] = sol_op["chi"]
        out["operational"]["fd"] = {}
        for h in (1e-3, 1e-4, 1e-5):
            out["operational"]["fd"][str(h)] = fd_central(
                econ, eps, h, basket="operational")

    # --- (vi) K membership
    isK, kinfo = f2.in_K(sol, econ)
    out["in_K"] = bool(isK)
    out["kinfo"] = kinfo

    # --- (v) fat region, MY seed
    rng = np.random.default_rng(20260819)
    n_viable, n_neg_chidot, n_neg_sV, worst = 0, 0, 0, (0.0, 0.0)
    for _ in range(200):
        ec = {}
        for k, v in econ.items():
            if isinstance(v, np.ndarray):
                ec[k] = np.abs(v * np.exp(0.005 * rng.standard_normal(v.shape)))
            elif k in ("alpha_H", "pi_H"):
                ec[k] = float(np.clip(v * np.exp(0.005 * rng.standard_normal()),
                                      0.005, 0.99))
            else:
                ec[k] = v
        s = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **ec)
        if s is None or not (0.0 < s["chi"] < 1.0):
            continue
        c = f2.closed_dots(s, ec, eps)
        n_viable += 1
        n_neg_chidot += int(c["chidot"] < 0)
        n_neg_sV += int(c["Sdot_V"] < 0)
        worst = min(worst, (c["chidot"], c["Sdot_V"]))
    out["neighborhood_sigma0.005"] = dict(
        n_viable=n_viable, n_chidot_neg=n_neg_chidot,
        n_SdotV_neg=n_neg_sV,
        frac_chidot_neg=n_neg_chidot / max(n_viable, 1),
        frac_SdotV_neg=n_neg_sV / max(n_viable, 1),
        worst=(worst[0], worst[1]))

    (HERE / "verify_F07_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
