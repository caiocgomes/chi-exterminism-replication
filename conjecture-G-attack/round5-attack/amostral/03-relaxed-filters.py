r"""
03-relaxed-filters — o censo do round 4 rejeita 87% das tentativas em
filtros de viabilidade (D_HB_LO: r_H < 1e-9; D_VB_LO: r_V < 0). Este script:

A) Re-roda o loop do censo (seed 2026, 3000 economias) com o piso do r_H
   relaxado (1e-9 -> 1e-12, 1e-14, e sem piso via 1e-16) e mede: quantos
   novos equilibrios entram, qual a distribuicao de r_H deles, e se alguma
   violacao de Lemma A/B/Q8 aparece entre os novos admitidos.

B) Para as mortes D_VB_LO (r_V* < 0), mede a distancia a fronteira
   f_V(0) = sum(p_V(0)) - 1: quantas estao "quase viaveis" (f_V(0) <= 0.01)?

C) Sonda direcionada a fronteira r_V -> 0+: amostra economias com
   f_V(0) em (-delta, 0], resolve e mede violacoes/margens. A fronteira
   r_V -> 0 corresponde a rho(A_VV) -> 1 (Canal B) no limite.

Saida: 03-relaxed-filters-results.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

import importlib.util  # noqa: E402


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
from lib_instrument import solve_wa_convB_instrumented  # noqa: E402

EPS_BAND = (0.10, 0.15, 0.20)
N_ECON = 3000
SEED = 2026


def f_V0(econ, eps):
    """f(0) = sum(p_V(r_V=0)) - 1 (usado no bisect V com lo=0)."""
    n = econ["A_VV"].shape[0]
    I = np.eye(n)
    M = I - econ["A_VV"]
    rhs = eps * (np.ones(n) @ econ["tilde_A_HV"])
    p_V = np.linalg.solve(M.T, rhs)
    return float(p_V.sum()) - 1.0


def part_A():
    rng = np.random.default_rng(SEED)
    floors = [1e-9, 1e-12, 1e-14, 1e-16]
    res = {f: dict(extra_viable=0, n_viol_A=0, n_viol_B=0, n_viol_Q8=0,
                   rH_list=[], chidot_list=[], SdotV_list=[],
                   still_dying=0) for f in floors}
    attempts = 0
    accepted = 0
    while accepted < N_ECON and attempts < N_ECON * 80:
        attempts += 1
        accepted += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        for eps in EPS_BAND:
            sol, cause = solve_wa_convB_instrumented(
                eps=eps, eta=0.0, basket="linear", **econ)
            if sol is not None and 0 < sol["chi"] < 1:
                continue   # ja aceito pelo censo original
            if cause != "D_HB_LO":
                continue   # so relaxamos o piso do r_H aqui
            for fl in floors:
                sol_r, cause_r = solve_wa_convB_instrumented(
                    eps=eps, eta=0.0, basket="linear", rH_floor=fl, **econ)
                if sol_r is not None and 0 < sol_r["chi"] < 1:
                    cd = f2.closed_dots(sol_r, econ, eps)
                    res[fl]["extra_viable"] += 1
                    res[fl]["rH_list"].append(sol_r["r_H"])
                    res[fl]["chidot_list"].append(cd["chidot"])
                    res[fl]["SdotV_list"].append(cd["Sdot_V"])
                    if not cd["Sdot_V"] > 0:
                        res[fl]["n_viol_A"] += 1
                    if not cd["Sdot_H"] < 0:
                        res[fl]["n_viol_B"] += 1
                    if not cd["chidot"] > 0:
                        res[fl]["n_viol_Q8"] += 1
                else:
                    res[fl]["still_dying"] += 1
    out = {}
    for fl, r in res.items():
        out[str(fl)] = dict(
            extra_viable=r["extra_viable"],
            still_dying=r["still_dying"],
            n_viol_A=r["n_viol_A"], n_viol_B=r["n_viol_B"],
            n_viol_Q8=r["n_viol_Q8"],
            rH_min=(min(r["rH_list"]) if r["rH_list"] else None),
            rH_median=(float(np.median(r["rH_list"]))
                       if r["rH_list"] else None),
            rH_max=(max(r["rH_list"]) if r["rH_list"] else None),
            chidot_min=(min(r["chidot_list"]) if r["chidot_list"] else None),
            SdotV_min=(min(r["SdotV_list"]) if r["SdotV_list"] else None),
        )
    return out


def part_B():
    rng = np.random.default_rng(SEED)
    n_deaths = 0
    n_close = 0
    close_f0s = []
    attempts = 0
    accepted = 0
    while accepted < N_ECON and attempts < N_ECON * 80:
        attempts += 1
        accepted += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        for eps in EPS_BAND:
            sol, cause = solve_wa_convB_instrumented(
                eps=eps, eta=0.0, basket="linear", **econ)
            if cause == "D_VB_LO":
                n_deaths += 1
                f0v = f_V0(econ, eps)
                if -0.01 <= f0v <= 0.05:
                    n_close += 1
                    close_f0s.append(f0v)
    return dict(n_DVBLO_deaths=n_deaths,
                n_close_to_boundary=n_close,
                f0_close_hist=dict(
                    min=(min(close_f0s) if close_f0s else None),
                    median=(float(np.median(close_f0s))
                            if close_f0s else None),
                    max=(max(close_f0s) if close_f0s else None)))


def part_C(n_target=500, seed=99):
    """Sonda direcionada a fronteira r_V -> 0+.

    Amostra economias (prior do censo), retem as com f_V(0) em (-0.05, 0]
    (r_V* pequeno positivo), resolve e mede violacoes e margens.
    """
    rng = np.random.default_rng(seed)
    got = 0
    tried = 0
    out = dict(n_target=n_target, n_tried=0, n_viable=0,
               n_viol_A=0, n_viol_B=0, n_viol_Q8=0,
               rV_list=[], chidot_list=[], SdotV_list=[],
               rho_list=[])
    while got < n_target and tried < n_target * 200:
        tried += 1
        n = 2 if (tried % 3) else 2
        econ = f0.sample_economy(rng, n)
        eps = 0.1
        f0v = f_V0(econ, eps)
        if not (-0.05 < f0v <= 0.0):
            continue
        got += 1
        sol, cause = solve_wa_convB_instrumented(
            eps=eps, eta=0.0, basket="linear", **econ)
        if sol is None or not (0 < sol["chi"] < 1):
            continue
        cd = f2.closed_dots(sol, econ, eps)
        out["n_viable"] += 1
        out["rV_list"].append(sol["r_V"])
        out["chidot_list"].append(cd["chidot"])
        out["SdotV_list"].append(cd["Sdot_V"])
        out["rho_list"].append(f0.spectral_radius(econ["A_VV"]))
        if not cd["Sdot_V"] > 0:
            out["n_viol_A"] += 1
        if not cd["Sdot_H"] < 0:
            out["n_viol_B"] += 1
        if not cd["chidot"] > 0:
            out["n_viol_Q8"] += 1
    out["n_tried"] = tried
    if out["chidot_list"]:
        out["chidot_min"] = min(out["chidot_list"])
        out["SdotV_min"] = min(out["SdotV_list"])
        out["rV_min"] = min(out["rV_list"])
        out["rV_median"] = float(np.median(out["rV_list"]))
        out["rho_max"] = max(out["rho_list"])
    else:
        out["chidot_min"] = out["SdotV_min"] = out["rV_min"] = None
        out["rho_max"] = None
    return out


def main():
    print("part A: relaxar piso do r_H...")
    A = part_A()
    print("part B: distancia a fronteira D_VB_LO...")
    B = part_B()
    print("part C: sonda direcionada r_V -> 0+...")
    C = part_C()
    out = dict(part_A=dict(floors=A), part_B=B, part_C=C)
    (HERE / "03-relaxed-filters-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
