"""
10b-multiplier-full — T17 completo: multiplicador operacional rank-um com
>= 200 checagens, corners EXATOS do 28, e causa de morte quando o equilibrio
da cesta operacional nao existe.

Motivacao (10 rodou com 60 checks): o equilibrio na cesta OPERACIONAL e bem
mais seletivo que o linear (censo 18/60, corners Canal B 0/50). Para T17
preciso (a) >= 200 checks, (b) corners reais do 28 (sample_adversarial),
(c) distinguir "op nao resolve" de "check falha": registro de causa de morte
via lib_instrument na cesta operacional.

Run: .venv/bin/python 10b-multiplier-full.py [--seed 7171]
Output: 10b-multiplier-full-results.json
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
s04 = _load("s04", "04-c2-region-probe.py")
s28 = _load("s28", "28-round4-F2b-sharpness.py")

EPS_BAND = (0.10, 0.15, 0.20)


def op_solve_death(econ, eps):
    """Resolve na cesta operacional com causa de morte (None, None = ok)."""
    sol, death = li.solve_wa_convB_instrumented(
        eps=eps, eta=0.0, basket="operational", **econ)
    return sol, death


def mult_check(econ, eps):
    sol_op, death = op_solve_death(econ, eps)
    if sol_op is None:
        return None, death
    if not (0 < sol_op["chi"] < 1):
        return None, "D_CHI_OP"
    cd_op = f2.closed_dots(sol_op, econ, eps)
    Dc_SH = cd_op["Sdot_H"] / econ["alpha_H"]
    lam_b = econ["pi_H"] * econ["alpha_H"] / econ["L_H"] * Dc_SH
    pred = (econ["alpha_H"] * sol_op["Sigma_H"] / econ["L_H"]
            / (1.0 - lam_b)) * (cd_op["chidot"] / econ["alpha_H"])
    fd_op = f2.fd_dots(econ, eps, basket="operational")
    if fd_op is None:
        return None, "D_FD_OP"
    return dict(lam_b=lam_b, one_minus_lam=1.0 - lam_b, pred=pred,
                fd=fd_op["chidot"], relerr=f1.relerr(pred, fd_op["chidot"]),
                sign_match=bool(np.sign(pred) == np.sign(fd_op["chidot"])),
                chi0=sol_op["chi"]), None


def run_source(econ_fn, n_attempts, eps_fn, label):
    checked, deaths = [], {}
    attempts = 0
    rng_local = np.random.default_rng()
    for i in range(n_attempts):
        econ = econ_fn(rng_local)
        eps = eps_fn(i)
        attempts += 1
        r, death = mult_check(econ, eps)
        if death is not None:
            deaths[death] = deaths.get(death, 0) + 1
            continue
        checked.append(r)
    return dict(label=label, attempts=attempts, n_checked=len(checked),
                deaths=deaths, results=checked)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=7171)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    viol = json.load(open(HERE / "06-negative-verification.json"))
    v_econ = {k: (np.array(v) if isinstance(v, list) else v)
              for k, v in viol["econ"].items()}
    v_eps = viol["found"]["eps"]

    srcs = []
    srcs.append(run_source(
        lambda r: f0.sample_economy(r, 2 if r.integers(0, 2) else 3),
        700, lambda i: float(EPS_BAND[i % 3]), "census"))
    srcs.append(run_source(
        lambda r: s04.sample_c2_region(r, 2 if r.integers(0, 4) else 3)[0],
        700, lambda i: float(EPS_BAND[i % 3]), "c2"))
    srcs.append(run_source(
        lambda r: s28.sample_adversarial(r), 900,
        lambda i: float(EPS_BAND[i % 3]), "corners28"))
    # violador + vizinhanca
    srcs.append(run_source(
        lambda r: {k: (np.abs(v * (1.0 + 0.02 * rng.standard_normal(v.shape)))
                       if isinstance(v, np.ndarray)
                       else float(np.clip(v * (1.0 + 0.02 * rng.standard_normal()),
                                          0.01, 0.99 if k == "pi_H" else 5.0))
                       if k in ("alpha_H", "pi_H") else v)
                   for k, v in v_econ.items()},
        80, lambda i: v_eps, "violator_nbhd"))

    all_ = [r for s in srcs for r in s["results"]]
    relerrs = [r["relerr"] for r in all_]
    summary = dict(
        n_checked=len(all_),
        worst_relerr=float(max(relerrs)) if relerrs else None,
        median_relerr=float(np.median(relerrs)) if relerrs else None,
        n_one_minus_lam_le0=sum(1 for r in all_ if r["one_minus_lam"] <= 0),
        n_sign_mismatch=sum(1 for r in all_ if not r["sign_match"]),
    )
    out = dict(summary=summary,
               per_source=[{k: v for k, v in s.items() if k != "results"}
                           for s in srcs],
               violator_check=None)
    vc, vd = mult_check(v_econ, v_eps)
    out["violator_check"] = vc
    out["violator_death"] = vd
    out["seed"] = args.seed
    (HERE / "10b-multiplier-full-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
