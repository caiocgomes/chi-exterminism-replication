r"""
01-census-coverage — censo do round 4 re-rodado com instrumentacao:
causa de morte por (economia, eps), geometria de cada equilibrio aceito, e
cobertura das regioes dos falsificadores historicos (Canal A / Canal B / C2).

Replica o loop do censo original (27-round4-F2-census.py, seed 2026, 3000
economias, eps in {0.10, 0.15, 0.20}, n in {2,3}) usando o solver instrumentado
(lib_instrument), verificado identico ao de referencia por teste diferencial.

Falsificadores historicos (geometria):
  Canal B / counterex C2 (round 2, 11-counterex-C2.0.json):
    rho(A_VV) ~ 0.945 dominante-diagonal, pi_H ~ 0.031, alpha_H ~ 0.047,
    A_VH ate ~0.90, eps ~ 0.103.
  Canal A (cesta concentrada): max_share(b_H) -> 1 + alinhamento com A_VH.

Saidas:
  - counts de equilibrio (K/nonK, violacoes) — deve bater com o original
  - distribuicao de causas de morte sobre todos os (economia, eps) tentados
  - tabela de cobertura: contagem de tentativas e de equilibrios aceitos em
    cada regiao de perigo, + min chidot / min Sdot_V na regiao
  - estatisticas de margem dentro e FORA de K (o original so reporta K)
  - nivel economia: quantas economias distintas contribuem equilibrio(s)
"""

from __future__ import annotations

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
from lib_instrument import solve_wa_convB_instrumented  # noqa: E402

EPS_BAND = (0.10, 0.15, 0.20)
N_ECON = 3000
SEED = 2026

# ---------------------------------------------------------------------------
# Regioes de perigo (geometria dos falsificadores historicos)
# ---------------------------------------------------------------------------

# R1: Canal B span — rho(A_VV) >= 0.79 (falsificadores verificados do round 2
#     alcancam rho_VV = 0.798; o C2 original tinha 0.945)
# R2: Canal B com pi_H baixo (C2: pi_H = 0.031)
# R3: nucleo C2 — soma das restricoes do C2 original
# R4: A_VH forte (C2: entradas ate 0.90)
# R5: Canal A — cesta concentrada no equilibrio (max_share(b_H) >= 0.9)
# R6: chi0 baixo (a violacao -4.5e-5 da convencao mista vivia em chi0 ~ 0.01)
# R7: R2 ∩ R4 (C2 conjunta)
# R8: Canal A extremo: max_share(b_H) >= 0.98


def region_flags(geom: dict) -> dict:
    rho = geom["rho_A_VV"]
    piH = geom["pi_H"]
    alH = geom["alpha_H"]
    a_vh_max = geom["A_VH_max"]
    ms = geom["max_share_bH"]
    chi0 = geom["chi0"]
    return dict(
        R1_rho_ge_0p79=rho >= 0.79,
        R2_rho_and_lowpi=rho >= 0.79 and piH <= 0.2,
        R3_C2_core=rho >= 0.79 and piH <= 0.2 and alH <= 0.2,
        R4_A_VH_ge_0p6=a_vh_max >= 0.6,
        R5_maxshare_ge_0p9=ms >= 0.9,
        R6_chi0_le_0p05=chi0 <= 0.05,
        R7_C2_joint=(rho >= 0.79 and piH <= 0.2 and a_vh_max >= 0.6),
        R8_maxshare_ge_0p98=ms >= 0.98,
    )


def main():
    rng = np.random.default_rng(SEED)

    death_counts = {}
    counts = dict(K=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0),
                  nonK=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0))
    per_eps = {e: 0 for e in EPS_BAND}
    per_n = {2: 0, 3: 0}
    viable_points = []     # geometria + dots de cada equilibrio aceito
    econ_ids_with_sol = set()
    sol_per_econ = {}      # eps -> count por economia
    min_chidot = dict(K=np.inf, nonK=np.inf)
    min_SdotV = dict(K=np.inf, nonK=np.inf)
    max_abs_defl_ratio = -np.inf
    min_SdotV_info = None
    attempts = 0
    accepted = 0

    while accepted < N_ECON and attempts < N_ECON * 80:
        attempts += 1
        accepted += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        n_viable_here = 0
        for eps in EPS_BAND:
            sol, cause = solve_wa_convB_instrumented(
                eps=eps, eta=0.0, basket="linear", **econ)
            if cause is not None:
                death_counts[cause] = death_counts.get(cause, 0) + 1
                continue
            if not (0 < sol["chi"] < 1):
                death_counts["D_CHI"] = death_counts.get("D_CHI", 0) + 1
                continue
            cd = f2.closed_dots(sol, econ, eps)
            b_H = sol["b_H"]
            max_share = float(b_H.max() / b_H.sum())
            A_VV = econ["A_VV"]
            ew = np.linalg.eigvals(A_VV)
            abs_ew = np.sort(np.abs(ew))[::-1]
            spectral_gap = abs_ew[0] - abs_ew[1] if len(abs_ew) > 1 else 0.0
            rho_A_VV = float(abs_ew[0])
            geom = dict(
                n=n, eps=eps,
                max_share_bH=max_share,
                max_share_bmin=float(econ["b_min"].max() / econ["b_min"].sum()),
                chi0=sol["chi"], rho_A_VV=rho_A_VV,
                spectral_gap=spectral_gap,
                eig_ratio=(float(abs_ew[1] / abs_ew[0]) if len(abs_ew) > 1
                           else 0.0),
                pi_H=econ["pi_H"], alpha_H=econ["alpha_H"],
                A_VH_max=float(econ["A_VH"].max()),
                A_HV_max=float(econ["tilde_A_HV"].max()),
                l_H_max=float(econ["l_H"].max()),
                r_H=sol["r_H"], r_V=sol["r_V"],
                composite=(1.0 + sol["r_V"]) * rho_A_VV,
                # alinhamento b_H vs coluna dominante de A_VH (proxy Canal A)
                align_bH_A_VH=float(
                    (b_H / np.linalg.norm(b_H))
                    @ (econ["A_VH"].T @ np.ones(n))
                    / np.linalg.norm(econ["A_VH"].T @ np.ones(n))),
                Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"], chidot=cd["chidot"],
                term_defl=cd["term_defl"], term_wide=cd["term_wide"],
                term_vol=cd["term_vol"],
                system_residual=sol["system_residual"],
            )
            isK, _ = f2.in_K(sol, econ)
            bucket = counts["K" if isK else "nonK"]
            bucket["n"] += 1
            if not cd["Sdot_V"] > 0:
                bucket["lemmaA_viol"] += 1
            if not cd["Sdot_H"] < 0:
                bucket["lemmaB_viol"] += 1
            if not cd["chidot"] > 0:
                bucket["q8_viol"] += 1
            per_eps[eps] += 1
            per_n[n] += 1
            n_viable_here += 1
            min_chidot["K" if isK else "nonK"] = min(
                min_chidot["K" if isK else "nonK"], cd["chidot"])
            min_SdotV["K" if isK else "nonK"] = min(
                min_SdotV["K" if isK else "nonK"], cd["Sdot_V"])
            pos = cd["term_wide"] + cd["term_vol"]
            ratio = cd["term_defl"] / max(pos, 1e-300)
            if abs(ratio) > max_abs_defl_ratio:
                max_abs_defl_ratio = abs(ratio)
            if cd["Sdot_V"] < 0.01:
                min_SdotV_info = dict(eps=eps, n=n, chidot=cd["chidot"],
                                      Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                                      chi0=sol["chi"], max_share=max_share,
                                      rho_A_VV=rho_A_VV, pi_H=econ["pi_H"],
                                      isK=isK)
            rflags = region_flags(geom)
            viable_points.append(dict(geom=geom, regions=rflags))
        if n_viable_here > 0:
            econ_ids_with_sol.add(attempts)
            sol_per_econ[attempts] = n_viable_here

    # ------------------------------------------------------------------
    # Tabelas de cobertura
    # ------------------------------------------------------------------
    n_viable = len(viable_points)
    region_names = ["R1_rho_ge_0p79", "R2_rho_and_lowpi", "R3_C2_core",
                    "R4_A_VH_ge_0p6", "R5_maxshare_ge_0p9", "R6_chi0_le_0p05",
                    "R7_C2_joint", "R8_maxshare_ge_0p98"]
    coverage = {}
    for rname in region_names:
        pts = [p for p in viable_points if p["regions"][rname]]
        if pts:
            chidots = [p["geom"]["chidot"] for p in pts]
            sdots = [p["geom"]["Sdot_V"] for p in pts]
            coverage[rname] = dict(
                n_viable=len(pts),
                min_chidot=float(min(chidots)),
                min_SdotV=float(min(sdots)),
                n_viol=sum(1 for c in chidots if c <= 0),
            )
        else:
            coverage[rname] = dict(n_viable=0)

    # distribuicao conjunta max_share x chi0 x rho (quantis da borda)
    gs = [p["geom"] for p in viable_points]
    def qs(key):
        arr = np.array([g[key] for g in gs])
        return dict(min=float(arr.min()), p10=float(np.percentile(arr, 10)),
                    median=float(np.median(arr)),
                    p90=float(np.percentile(arr, 90)),
                    max=float(arr.max()))
    edges = {k: qs(k) for k in
             ["max_share_bH", "chi0", "rho_A_VV", "pi_H", "alpha_H",
              "A_VH_max", "l_H_max", "r_H", "r_V", "spectral_gap",
              "eig_ratio", "chidot", "Sdot_V"]}

    # margens de K vs nonK (o original so reporta K)
    def stats_dict(key, sel):
        arr = np.array([g[key] for g in gs if sel(g)])
        if len(arr) == 0:
            return None
        return dict(n=len(arr), min=float(arr.min()),
                    p05=float(np.percentile(arr, 5)),
                    median=float(np.median(arr)),
                    p95=float(np.percentile(arr, 95)),
                    max=float(arr.max()))

    selK = lambda g: g["chi0"] >= 0.40 and g["max_share_bH"] <= 0.85 \
        and g["composite"] <= 0.85
    margins = dict(
        chidot_K=stats_dict("chidot", selK),
        chidot_nonK=stats_dict("chidot", lambda g: not selK(g)),
        SdotV_K=stats_dict("Sdot_V", selK),
        SdotV_nonK=stats_dict("Sdot_V", lambda g: not selK(g)),
    )

    out = dict(
        counts=counts,
        total_viable_pairs=n_viable,
        distinct_econs_with_sol=len(econ_ids_with_sol),
        sol_per_econ_dist=dict(
            n_1eps=sum(1 for v in sol_per_econ.values() if v == 1),
            n_2eps=sum(1 for v in sol_per_econ.values() if v == 2),
            n_3eps=sum(1 for v in sol_per_econ.values() if v == 3)),
        per_eps=per_eps,
        per_n=per_n,
        death_causes=dict(sorted(death_counts.items(),
                                 key=lambda kv: -kv[1])),
        death_causes_total=sum(death_counts.values()),
        coverage=coverage,
        edges=edges,
        margins=margins,
        max_abs_defl_ratio=max_abs_defl_ratio,
        min_SdotV_info=min_SdotV_info,
        seed=SEED, n_econ=N_ECON,
    )
    (HERE / "01-census-coverage-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items()}, indent=2, default=float))


if __name__ == "__main__":
    main()
