"""
10-multiplier-200 — T17: multiplicador operacional rank-um com >= 200
checagens incluindo corners e o violador F07.

O check do 27 (n=40): resolve a economia na cesta OPERACIONAL, calcula a
predicao rank-um
    pred = [alpha_H * Sigma_H / L_H / (1 - lambda_b)] * (chidot_lin / alpha_H)
    lambda_b = pi_H * alpha_H / L_H * Dc_Sigma_H
e compara com fd_dots na cesta operacional. Acordo = a ponte cesta linear ->
cesta operacional.

Aqui: 200+ pontos de 4 origens — (a) prior do censo, (b) regiao C2 (04),
(c) corners do 28 (Canal B: A_VV diag rho 0.90-0.99), (d) vizinhanca do
violador F07 — + o proprio violador. Reporta worst relerr, n de 1-lambda_b
negativo (sinal invertido), e n de sign(pred) != sign(fd_op chidot).

Run: .venv/bin/python 10-multiplier-200.py [--seed 7070]
Output: 10-multiplier-200-results.json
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
s04 = _load("s04", "04-c2-region-probe.py")

EPS_BAND = (0.10, 0.15, 0.20)


def mult_check(econ, eps, with_fd=True):
    """Retorna dict com pred, fd, relerr, lambda_b, sign flag, ou None."""
    sol_op = f0.solve_wa_convB(eps=eps, eta=0.0, basket="operational", **econ)
    if sol_op is None:
        return None
    cd_op = f2.closed_dots(sol_op, econ, eps)
    Dc_SH = cd_op["Sdot_H"] / econ["alpha_H"]
    lam_b = econ["pi_H"] * econ["alpha_H"] / econ["L_H"] * Dc_SH
    pred = (econ["alpha_H"] * sol_op["Sigma_H"] / econ["L_H"]
            / (1.0 - lam_b)) * (cd_op["chidot"] / econ["alpha_H"])
    out = dict(lam_b=lam_b, one_minus_lam=1.0 - lam_b,
               pred=pred, fd=None, relerr=None,
               sign_match=None, chi0=sol_op["chi"])
    if with_fd:
        fd_op = f2.fd_dots(econ, eps, basket="operational")
        if fd_op is not None:
            out["fd"] = fd_op["chidot"]
            out["relerr"] = f1.relerr(pred, fd_op["chidot"])
            out["sign_match"] = (np.sign(pred) == np.sign(fd_op["chidot"]))
    return out


def sample_corner28(rng):
    """Um dos corners do 28 (replicacao aproximada): Canal B diag."""
    n = 2
    rho_t = rng.uniform(0.90, 0.99)
    A_VV = rng.uniform(0.0, 0.05, size=(n, n)) * (1 - np.eye(n))
    np.fill_diagonal(A_VV, [rho_t, rng.uniform(0.01, 0.1)])
    A_HH = rng.uniform(0.0, 0.4, size=(n, n))
    np.fill_diagonal(A_HH, rng.uniform(0.1, 0.5, size=n))
    A_VH = rng.uniform(0.01, 0.6, size=(n, n))
    tilde_A_HV = rng.uniform(0.01, 0.6, size=(n, n))
    l_H = rng.uniform(0.2, 1.5, size=n)
    share = rng.uniform(0.85, 0.999)
    b_min = np.array([share, 1.0 - share]) * rng.uniform(0.1, 0.6)
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min,
                eta_compose=np.full(n, 0.5),
                alpha_H=float(rng.uniform(0.2, 1.5)),
                pi_H=float(rng.uniform(0.3, 0.95)), L_H=1.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=7070)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    viol = json.load(open(HERE / "06-negative-verification.json"))
    viol_econ = {k: (np.array(v) if isinstance(v, list) else v)
                 for k, v in viol["econ"].items()}
    viol_eps = viol["found"]["eps"]

    results = dict(census=[], c2=[], corner28=[], violator=[],
                   violator_nbhd=[])
    n_checked = 0
    # (a) prior do censo
    for i in range(60):
        econ = f0.sample_economy(rng, 2 if i % 2 else 3)
        eps = float(EPS_BAND[i % 3])
        r = mult_check(econ, eps)
        if r is not None:
            results["census"].append(r)
            n_checked += 1
    # (b) regiao C2
    for i in range(60):
        econ, _ = s04.sample_c2_region(rng, 2 if i % 4 else 3)
        eps = float(EPS_BAND[i % 3])
        r = mult_check(econ, eps)
        if r is not None:
            results["c2"].append(r)
            n_checked += 1
    # (c) corners 28 (Canal B)
    for i in range(50):
        econ = sample_corner28(rng)
        eps = float(EPS_BAND[i % 3])
        r = mult_check(econ, eps)
        if r is not None:
            results["corner28"].append(r)
            n_checked += 1
    # (d) violador F07 + vizinhanca
    r = mult_check(viol_econ, viol_eps)
    if r is not None:
        results["violator"].append(r)
        n_checked += 1
    for _ in range(40):
        cand = {}
        for k, v in viol_econ.items():
            if isinstance(v, np.ndarray):
                cand[k] = np.abs(v * (1.0 + 0.02 * rng.standard_normal(v.shape)))
            elif k in ("alpha_H", "pi_H"):
                cand[k] = float(np.clip(v * (1.0 + 0.02 * rng.standard_normal()),
                                        0.01, 0.99 if k == "pi_H" else 5.0))
            else:
                cand[k] = v
        r = mult_check(cand, viol_eps)
        if r is not None:
            results["violator_nbhd"].append(r)
            n_checked += 1

    # sumario
    all_ = [r for lst in results.values() for r in lst]
    relerrs = [r["relerr"] for r in all_ if r["relerr"] is not None]
    lam_neg = [r for r in all_ if r["one_minus_lam"] <= 0]
    sign_bad = [r for r in all_ if r["sign_match"] is False]
    summary = dict(
        n_checked=n_checked,
        worst_relerr=float(max(relerrs)) if relerrs else None,
        median_relerr=float(np.median(relerrs)) if relerrs else None,
        n_one_minus_lam_le0=len(lam_neg),
        n_sign_mismatch=len(sign_bad),
        n_fd_fail=sum(1 for r in all_ if r["fd"] is None),
        violator_check=results["violator"][0] if results["violator"] else None,
    )
    out = dict(summary=summary, per_source={
        k: dict(n=len(v), n_lam_le0=sum(1 for r in v if r["one_minus_lam"] <= 0),
                n_sign_bad=sum(1 for r in v if r["sign_match"] is False),
                worst_relerr=(max([r["relerr"] for r in v
                                   if r["relerr"] is not None], default=None)))
        for k, v in results.items()})
    out["violator_econ"] = viol["econ"]
    out["violator_eps"] = viol_eps
    out["seed"] = args.seed
    (HERE / "10-multiplier-200-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
