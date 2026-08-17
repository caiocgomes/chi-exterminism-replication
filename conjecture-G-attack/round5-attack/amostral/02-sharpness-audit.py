r"""
02-sharpness-audit — auditoria da sonda adversarial do round 4 (28-F2b):

A) Cobertura dos 2535 pontos viaveis: distribuicao de rho(A_VV), pi_H,
   alpha_H, A_VH, max_share(b_H), chi0, taxa de viabilidade por corner.
B) Auditoria do refinamento (plateau +1.1e-6): descidas locais com varios
   sigmas e seeds; estatisticas do walk (passos aceitos, rejeicao por solver
   None, pontos distintos visitados, min chidot final, algum negativo?).
C) Minimizacao direta de Sdot_V (margem do Lemma A) a partir do record
   refinado, com sigmas finos — Sdot_V < 0 e alcancavel?
D) Sonda de vizinhanca do record: perturbacoes multi-sigma; fracao de
   vizinhos viaveis com Sdot_V < 0 e com chidot < 0.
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


f0 = _load("f0dict", "repro/25-round4-F0-dictionary.py")
f2 = _load("f2census", "repro/27-round4-F2-census.py")
s28 = _load("s28", "repro/28-round4-F2b-sharpness.py")

EPS_BAND = (0.10, 0.15, 0.20)


def eval_viable(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0 < sol["chi"] < 1):
        return None, None
    return sol, f2.closed_dots(sol, econ, eps)


def presample_coverage(n_samples, seed, rng=None):
    rng = rng or np.random.default_rng(seed)
    viable = []
    for i in range(n_samples):
        econ = s28.sample_adversarial(rng)
        eps = float(EPS_BAND[i % 3])
        sol, cd = eval_viable(econ, eps)
        if sol is None:
            continue
        b_H = sol["b_H"]
        viable.append(dict(
            econ=econ, eps=eps, sol=sol, cd=cd,
            chi0=sol["chi"], max_share=float(b_H.max() / b_H.sum()),
            rho_VV=f0.spectral_radius(econ["A_VV"]),
            pi_H=econ["pi_H"], alpha_H=econ["alpha_H"],
            A_VH_max=float(econ["A_VH"].max()),
            l_H_max=float(econ["l_H"].max()),
        ))
    return viable


def coverage_stats(viable):
    rho = np.array([v["rho_VV"] for v in viable])
    piH = np.array([v["pi_H"] for v in viable])
    alH = np.array([v["alpha_H"] for v in viable])
    ms = np.array([v["max_share"] for v in viable])
    chi0 = np.array([v["chi0"] for v in viable])
    avh = np.array([v["A_VH_max"] for v in viable])

    def hist(x, edges):
        h, _ = np.histogram(x, bins=edges)
        return {f"[{edges[i]:.3f},{edges[i+1]:.3f})": int(h[i])
                for i in range(len(h))}

    return dict(
        n_viable=len(viable),
        rho_VV_hist=hist(rho, [0, 0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.99, 1.001]),
        n_rho_ge_0p9=int((rho >= 0.9).sum()),
        n_rho_ge_0p95=int((rho >= 0.95).sum()),
        pi_H_min=float(piH.min()), pi_H_hist=hist(piH, [0, 0.1, 0.3, 0.5, 0.7, 1.0]),
        alpha_H_min=float(alH.min()), n_alpha_le_0p2=int((alH <= 0.2).sum()),
        A_VH_max_max=float(avh.max()), n_avh_ge_0p6=int((avh >= 0.6).sum()),
        maxshare_hist=hist(ms, [0.3, 0.6, 0.8, 0.9, 0.95, 0.98, 0.999, 1.0]),
        n_maxshare_ge_0p9=int((ms >= 0.9).sum()),
        n_maxshare_ge_0p98=int((ms >= 0.98).sum()),
        chi0_hist=hist(chi0, [0, 0.01, 0.05, 0.1, 0.3, 0.6, 1.0]),
        n_chi0_le_0p05=int((chi0 <= 0.05).sum()),
        # regiao C2 historica: rho>=0.79 e pi_H<=0.2 e alpha_H<=0.2 e A_VH>=0.6
        n_C2_joint=int(((rho >= 0.79) & (piH <= 0.2) & (alH <= 0.2)
                        & (avh >= 0.6)).sum()),
        n_rho_ge_0p79_and_piH_le_0p2=int(((rho >= 0.79) & (piH <= 0.2)).sum()),
    )


def run_descent(presample_cands, seed, sigma, steps, objective="chidot",
                track=False):
    """Descido local identico ao do 28 mas com rastreio do walk."""
    rng = np.random.default_rng(seed)
    results = []
    for chidot0, econ0, eps0, info0 in presample_cands:
        best, best_econ = chidot0, econ0
        n_accept = 0
        n_none = 0
        n_distinct = 1
        seen = {b"".join(np.asarray(econ0[k]).ravel().tobytes()
                         for k in ("A_VV", "A_HH", "A_VH", "tilde_A_HV"))}
        best_series = [chidot0]
        for _ in range(steps):
            cand = s28.perturb(best_econ, rng, sigma=sigma)
            sol, cd = eval_viable(cand, eps0)
            if sol is None:
                n_none += 1
                continue
            val = cd[objective]
            if val < best:
                best, best_econ = val, cand
                n_accept += 1
                key = b"".join(np.asarray(cand[k]).ravel().tobytes()
                               for k in ("A_VV", "A_HH", "A_VH",
                                         "tilde_A_HV"))
                if key not in seen:
                    seen.add(key)
                    n_distinct += 1
                best_series.append(best)
        results.append(dict(chidot0=chidot0, final=best,
                            n_accept=n_accept, n_none=n_none,
                            n_distinct=n_distinct))
    return results


def part_C_SdotV_min(record_econ, record_eps, seed, sigmas,
                     steps=500):
    """Minimizacao direta de Sdot_V a partir do record refinado."""
    rng = np.random.default_rng(seed)
    out = {}
    for sigma in sigmas:
        best_econ = {k: (v.copy() if isinstance(v, np.ndarray) else v)
                     for k, v in record_econ.items()}
        sol, cd = eval_viable(best_econ, record_eps)
        best_SV = cd["Sdot_V"]
        best_chidot = cd["chidot"]
        n_none = 0
        n_neg_SV = 0
        n_neg_chidot = 0
        series = [best_SV]
        for _ in range(steps):
            cand = s28.perturb(best_econ, rng, sigma=sigma)
            sol, cd = eval_viable(cand, record_eps)
            if sol is None:
                n_none += 1
                continue
            if cd["Sdot_V"] < best_SV:
                best_SV = cd["Sdot_V"]
                best_chidot = cd["chidot"]
                best_econ = cand
                series.append(best_SV)
            if cd["Sdot_V"] < 0:
                n_neg_SV += 1
            if cd["chidot"] < 0:
                n_neg_chidot += 1
        out[str(sigma)] = dict(min_SdotV=best_SV, min_chidot_at_min=best_chidot,
                               n_none=n_none, n_neg_SV_visited=n_neg_SV,
                               n_neg_chidot_visited=n_neg_chidot,
                               final_len=len(series))
    return out


def part_D_neighborhood(record_econ, record_eps, seed, sigmas, n_per=4000):
    """Fracao de vizinhos viaveis com Sdot_V < 0 / chidot < 0."""
    rng = np.random.default_rng(seed)
    out = {}
    for sigma in sigmas:
        n_viable = 0
        n_SV_neg = 0
        n_chidot_neg = 0
        for _ in range(n_per):
            cand = s28.perturb(record_econ, rng, sigma=sigma)
            sol, cd = eval_viable(cand, record_eps)
            if sol is None:
                continue
            n_viable += 1
            if cd["Sdot_V"] < 0:
                n_SV_neg += 1
            if cd["chidot"] < 0:
                n_chidot_neg += 1
        out[str(sigma)] = dict(n_viable=n_viable, n_SV_neg=n_SV_neg,
                               n_chidot_neg=n_chidot_neg,
                               frac_SV_neg=(n_SV_neg / n_viable
                                            if n_viable else None),
                               frac_chidot_neg=(n_chidot_neg / n_viable
                                                if n_viable else None))
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=31415)
    args = ap.parse_args()

    # A) cobertura do presample (mesmo seed do round 4)
    viable = presample_coverage(args.n_samples, args.seed)
    cov = coverage_stats(viable)

    # presample candidates identicos ao 28 (os 20 mais baixos em chidot)
    lowest = []
    for v in viable:
        lowest.append((v["cd"]["chidot"], v["econ"], v["eps"], dict(
            chi0=v["chi0"], max_share=v["max_share"])))
    lowest.sort(key=lambda t: t[0])
    cands = lowest[:20]

    # B) auditoria do refinamento
    audits = []
    for sigma, seed in [(0.08, 31415), (0.08, 7), (0.02, 31415),
                        (0.02, 7), (0.005, 31415), (0.005, 7),
                        (0.001, 31415)]:
        res = run_descent(cands, seed, sigma, steps=300)
        finals = [r["final"] for r in res]
        audits.append(dict(
            sigma=sigma, seed=seed,
            min_final=min(finals),
            any_negative=any(f < 0 for f in finals),
            mean_accept=int(np.mean([r["n_accept"] for r in res])),
            mean_none=int(np.mean([r["n_none"] for r in res])),
            mean_distinct=int(np.mean([r["n_distinct"] for r in res])),
            finals_under_1e5=sum(1 for f in finals if f < 1e-5),
            finals_under_1e6=sum(1 for f in finals if f < 1e-6),
        ))

    # C) minimizacao direta de Sdot_V a partir do record
    refined_record = json.loads(
        (Path(__file__).parent / "repro" /
         "28-round4-F2b-sharpness-results.json").read_text()
    ).get("refined_record")
    partC = None
    if refined_record:
        rec_econ = {k: (np.array(v) if isinstance(v, list) else v)
                    for k, v in refined_record["econ"].items()}
        partC = part_C_SdotV_min(rec_econ, refined_record["eps"], seed=123,
                                 sigmas=[0.08, 0.02, 0.005, 0.001, 0.0002])
        partD = part_D_neighborhood(rec_econ, refined_record["eps"], seed=456,
                                    sigmas=[0.08, 0.02, 0.005, 0.001])

    out = dict(coverage=cov, refinement_audit=audits,
               presample_lowest=[round(t[0], 8) for t in lowest[:10]],
               partC_SdotV_min=partC,
               partD_neighborhood=partD,
               n_samples=args.n_samples, seed=args.seed)
    (Path(__file__).parent / "02-sharpness-audit-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
