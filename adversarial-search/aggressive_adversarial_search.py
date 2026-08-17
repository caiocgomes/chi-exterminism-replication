#!/usr/bin/env python3
"""
aggressive_adversarial_search.py — Busca adversarial agressiva por violacoes de Q8.

Estrategia: 50+ restarts CMA-ES, popsize=20, 5 estrategias de inicializacao,
~1000 evals por restart = ~55000 avaliacoes totais.

Objetivo: minimizar dchi/dpi_H (encontrar violacao REAL, se existir).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from adversarial_search_corrected import (
    Encoding, solve_full, compute_dchi_dpi, viability_check,
    evaluate, reverify, INIT_FUNCS, derive_seed, perron_left,
    PENALTY, run_cma,
)

OUTPUT = HERE / "aggressive_adversarial_results.json"


def max_share_bmin(econ) -> float:
    return float(econ.b_min.max() / econ.b_min.sum())

def decode_theta(theta, encoding):
    decoded = encoding.decode(theta)
    if decoded is None:
        return None
    econ, eta_s, eps_s, pi_H = decoded
    return econ, eta_s, eps_s, pi_H


# Force corrected solver path
sys.path.insert(0, str(HERE))
from adversarial_search_corrected import (
    Encoding, solve_full, compute_dchi_dpi, viability_check,
    evaluate, reverify, INIT_FUNCS, derive_seed, perron_left,
    PENALTY, run_cma,
)


def run_single_cma(encoding, strat, restart_idx, max_evals, popsize):
    """Run a single CMA-ES restart, return best result."""
    seed = derive_seed("aggressive", "C", 2, 2, strat, restart_idx, 20260506)
    rng = np.random.default_rng(seed)
    init_fn = INIT_FUNCS[strat]
    x0 = init_fn(encoding, rng)
    t0 = time.time()
    try:
        res = run_cma(encoding, x0, seed=seed, max_evals=max_evals)
    except Exception as e:
        return {"strategy": strat, "restart": restart_idx, "error": str(e),
                "elapsed_s": time.time() - t0}
    dt = time.time() - t0
    best_obj = res["best_obj"]
    return {
        "strategy": strat, "restart": restart_idx, "seed": seed,
        "best_obj": float(best_obj), "n_evals": res["n_evals"],
        "elapsed_s": dt, "best_theta": res["best_theta"],
    }


def verify_violation(theta, encoding):
    """Full verification of a candidate violation."""
    decoded = decode_theta(theta, encoding)
    if decoded is None:
        return {"verified": False, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded
    ms = max_share_bmin(econ)
    sol = solve_full(econ, eta_s, eps_s, pi_H)
    if sol is None:
        return {"verified": False, "reason": "solve_failed_baseline"}
    chi0 = sol["chi"]
    r_V, r_H = sol["r_V"], sol["r_H"]
    Sigma_V, Sigma_H = sol["Sigma_V"], sol["Sigma_H"]

    # Multi-h finite difference
    h_list = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
    dchi_by_h = {}
    for h in h_list:
        dchi, sp, sm = compute_dchi_dpi(econ, eta_s, eps_s, pi_H, h=h)
        dchi_by_h[str(h)] = float(dchi) if (dchi is not None and np.isfinite(dchi)) else None

    valid = [v for v in dchi_by_h.values() if v is not None]
    if not valid:
        return {"verified": False, "reason": "all_h_invalid"}

    sign_consistent = all(v < 0 for v in valid) or all(v > 0 for v in valid)
    all_neg = all(v < 0 for v in valid)
    min_abs = min(abs(v) for v in valid)

    # Economic sanity: non-degenerate chi, positive profits
    economically_valid = (0.01 < chi0 < 0.99 and r_V > 0.01 and r_H > 0.01
                          and Sigma_V > 0 and Sigma_H > 0)

    return {
        "verified": sign_consistent and economically_valid,
        "sign_consistent": sign_consistent,
        "all_negative": all_neg,
        "min_abs_dchi": min_abs,
        "dchi_by_h": dchi_by_h,
        "chi0": float(chi0), "max_share": float(ms),
        "r_V": float(r_V), "r_H": float(r_H),
        "Sigma_V": float(Sigma_V), "Sigma_H": float(Sigma_H),
        "pi_H": float(pi_H), "eta": float(eta_s), "eps": float(eps_s),
        "economically_valid": economically_valid,
        "in_K": ms <= 0.85 and chi0 >= 0.40,
    }


def aggressive_search():
    encoding = Encoding(n_V=2, n_H=2, scenario="C")

    # Strategy distribution: focus on most promising
    strategies_config = [
        ("concentrated_basket", 20),
        ("random", 15),
        ("low_chi0", 10),
        ("quasi_imprimitive", 5),
        ("high_chi0", 5),
    ]
    max_evals = 1000  # sufficient for convergence with popsize=20
    total_planned = sum(n for _, n in strategies_config)

    print(f"Aggressive adversarial search: {total_planned} restarts, {max_evals} evals/restart")
    print(f"Total planned evaluations: ~{total_planned * max_evals}")
    print(f"Strategies: {[(s, n) for s, n in strategies_config]}")
    print()

    results = []
    best_obj = float("inf")
    best_theta = None
    best_info = None
    candidate_violations = []
    n_viol_verified = 0
    n_viol_econ = 0
    n_penalty = 0
    n_bad_but_positive = 0
    n_zero = 0
    t_start = time.time()

    for strat, n_restarts in strategies_config:
        for r in range(n_restarts):
            rmeta = run_single_cma(encoding, strat, r, max_evals, popsize=20)
            results.append(rmeta)
            obj = rmeta.get("best_obj", float("inf"))

            if obj >= PENALTY * 0.5:
                n_penalty += 1
            elif obj > 0 and obj < 1e-3:
                n_bad_but_positive += 1
            elif obj < -1e-9:
                candidate_violations.append(rmeta)
            else:
                n_zero += 1

            # Status line
            elapsed = time.time() - t_start
            done = len(results)
            rate = done / elapsed * 60
            eta = (total_planned - done) / max(rate, 1)
            print(f"[{done}/{total_planned} | {elapsed:.0f}s | {rate:.1f} run/min | "
                  f"ETA {eta:.0f}s] {strat} r{r}: best={obj:+.6f}")

            if obj < best_obj:
                best_obj = obj
                best_theta = rmeta.get("best_theta")
                best_info = rmeta

    # Verify violations
    print(f"\n=== Verifying {len(candidate_violations)} candidate violations ===")
    verified_violations = []
    for cv in candidate_violations:
        theta = cv.get("best_theta")
        if theta is None:
            continue
        # Re-evaluate to get proper obj
        obj = evaluate(np.array(theta), encoding)
        print(f"  [{cv['strategy']} r{cv['restart']}] obj={obj:+.6f}")
        vv = verify_violation(np.array(theta), encoding)
        vv["strategy"] = cv["strategy"]
        vv["restart"] = cv["restart"]
        verified_violations.append(vv)
        if vv["verified"]:
            n_viol_verified += 1
            print(f"    *** VERIFIED: dchi={vv['dchi_by_h']} chi0={vv['chi0']:.4f} ms={vv['max_share']:.4f} K={vv['in_K']}")
            if vv["economically_valid"]:
                n_viol_econ += 1
            # Decode full primitives for verified violations
            decoded = decode_theta(np.array(theta), encoding)
            if decoded:
                econ, eta_s, eps_s, pi_H = decoded
                sol = solve_full(econ, eta_s, eps_s, pi_H)
                vv["primitives"] = {
                    "A_VV": econ.A_VV.tolist(),
                    "A_HH": econ.A_HH.tolist(),
                    "A_VH": econ.A_VH.tolist(),
                    "tilde_A_HV": econ.tilde_A_HV.tolist(),
                    "tilde_l_V": econ.tilde_l_V.tolist(),
                    "l_H": econ.l_H.tolist(),
                    "b_min": econ.b_min.tolist(),
                    "eta_compose": econ.eta_compose.tolist(),
                    "q_H": econ.q_H.tolist(),
                    "alpha_H": econ.alpha_H,
                    "lambda_V": econ.lambda_V,
                    "eta": float(eta_s), "eps": float(eps_s), "pi_H": float(pi_H),
                }
                if sol:
                    if "q_V" in sol:
                        vv["primitives"]["q_V"] = sol["q_V"].tolist()
                    else:
                        q_V_rec = np.linalg.solve(
                            np.eye(len(econ.A_VV)) - econ.A_VV,
                            econ.A_VH @ econ.q_H,
                        )
                        vv["primitives"]["q_V"] = q_V_rec.tolist()
                    vv["primitives"]["p_V"] = sol["p_V"].tolist()
                    vv["primitives"]["p_H"] = sol["p_H"].tolist()
        else:
            # Brief reason
            reason = []
            if not vv.get("sign_consistent"):
                reason.append("sign_inconsistent")
            if not vv.get("economically_valid"):
                reason.append("econ_degenerate")
            print(f"    rejected: {','.join(reason)}")

    # Summary
    elapsed = time.time() - t_start
    summary = {
        "total_restarts": total_planned,
        "total_runs_done": len(results),
        "max_evals_per_run": max_evals,
        "estimated_total_evals": len(results) * max_evals,
        "elapsed_sec": elapsed,
        "strategies": [{"name": s, "n_restarts": n} for s, n in strategies_config],
        "best_obj_all_runs": float(best_obj),
        "n_penalty": n_penalty,
        "n_positive_small": n_bad_but_positive,
        "n_zero": n_zero,
        "n_candidate_violations": len(candidate_violations),
        "n_verified_violations": n_viol_verified,
        "n_economically_valid_violations": n_viol_econ,
        "verified_violations": verified_violations,
    }

    # Also cross-check: reverify on best theta
    if best_theta is not None:
        rev = reverify(np.array(best_theta), encoding)
        summary["best_reverify"] = {k: str(v) if isinstance(v, dict) else v
                                     for k, v in rev.items()}
        decoded = decode_theta(np.array(best_theta), encoding)
        if decoded:
            econ, _, _, _ = decoded
            summary["best_max_share"] = max_share_bmin(econ)

    with open(OUTPUT, "w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"\nResults saved to {OUTPUT}")

    print(f"\n{'='*60}")
    print(f"SUMMARY")
    print(f"{'='*60}")
    print(f"Total runs: {len(results)}")
    print(f"Estimated total evaluations: ~{len(results) * max_evals}")
    print(f"Best obj: {best_obj:+.6f}")
    print(f"Penalty (no viable econ): {n_penalty}/{len(results)}")
    print(f"Candidate violations (obj < -1e-9): {len(candidate_violations)}")
    print(f"Verified violations: {n_viol_verified}")
    print(f"Economically valid violations: {n_viol_econ}")
    print(f"Elapsed: {elapsed:.0f}s ({elapsed/60:.1f}min)")

    if n_viol_verified > 0:
        print(f"\nVERIFIED VIOLATIONS DETAIL:")
        for v in verified_violations:
            if v.get("verified"):
                print(f"  {v['strategy']} r{v['restart']}: dchi~{v.get('min_abs_dchi', '?'):.6f} "
                      f"chi0={v['chi0']:.4f} ms={v['max_share']:.4f} K={v['in_K']} "
                      f"pi_H={v['pi_H']:.4f} eps={v['eps']:.4f}")
    else:
        print(f"\nNO VERIFIED VIOLATIONS FOUND.")
        print(f"This supports Q8 holding across the sampled primitive space.")


if __name__ == "__main__":
    aggressive_search()
