#!/usr/bin/env python3
"""
revalidate_K_composite.py — Revalida certificacao K_composite sob solver F1 corrigido.

Contexto: certificacao original (12k CMA-ES + 1k uniforme) foi sob solver com
4 bugs no F1. Este script re-executa sob adversarial_search.py (versao corrigida).

Pipeline:
  1. Uniform random sampling (N=500+), filtra por K_composite, mede dchi/dpi_H
  2. CMA-ES adversarial unrestricted, post-hoc K analysis
  3. Detailed violation surface mapping

Uso:
  .venv/bin/python revalidate_K_composite.py [--uniform-only] [--n-uniform 500]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ADV_DIR = HERE
sys.path.insert(0, str(ADV_DIR))

# Import SWAPPED solver: adversarial_search.py is now the CORRECTED version
from adversarial_search import (  # noqa: E402
    Economy, Encoding, solve_full, compute_dchi_dpi, viability_check,
    evaluate, reverify, INIT_FUNCS, run_cma, derive_seed, perron_left,
    PENALTY,
)


# ============================================================================
# Helpers
# ============================================================================

def max_share_bmin(econ: Economy) -> float:
    return float(econ.b_min.max() / econ.b_min.sum())

def is_K(econ: Economy, chi0: float) -> bool:
    return max_share_bmin(econ) <= 0.85 and chi0 >= 0.40

def decode_theta(theta: np.ndarray, encoding: Encoding):
    decoded = encoding.decode(theta)
    if decoded is None:
        return None
    econ, eta_s, eps_s, pi_H = decoded
    return econ, eta_s, eps_s, pi_H


# ============================================================================
# 1) Uniform sampling (unbiased: no dchi filter)
# ============================================================================

def sample_uniform(
    n_target: int = 500,
    scenario: str = "C",
    n_V: int = 2, n_H: int = 2,
    base_seed: int = 20260503,
    max_attempts_factor: int = 100,
) -> list[dict]:
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    rng = np.random.default_rng(derive_seed("revalidate", scenario, base_seed))
    accepted = []
    n_tried = 0
    n_max = n_target * max_attempts_factor

    while len(accepted) < n_target and n_tried < n_max:
        n_tried += 1
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = decode_theta(theta, encoding)
        if decoded is None:
            continue
        econ, eta_s, eps_s, pi_H = decoded
        if scenario == "A":
            eta_s = eps_s = 0.0

        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue

        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol0 is None:
            continue
        chi0 = sol0["chi"]
        if chi0 <= 0.001 or chi0 >= 0.999:
            continue

        dchi, _, _ = compute_dchi_dpi(econ, eta=eta_s, eps=eps_s, pi_H=pi_H, h=1e-4)
        if dchi is None or not np.isfinite(dchi):
            continue

        ms = max_share_bmin(econ)
        accepted.append({
            "econ": econ,
            "eta_s": eta_s, "eps_s": eps_s, "pi_H": pi_H,
            "chi_0": chi0, "dchi": float(dchi),
            "max_share": ms, "is_K": is_K(econ, chi0),
            "r_V": sol0["r_V"], "r_H": sol0["r_H"],
            "Sigma_V": sol0["Sigma_V"], "Sigma_H": sol0["Sigma_H"],
            "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real),
            "scenario": scenario, "n_V": n_V, "n_H": n_H,
        })
        if len(accepted) % 100 == 0:
            print(f"  sampled {len(accepted)}/{n_target} (tried {n_tried})")

    print(f"  uniform: target={n_target} tried={n_tried} accepted={len(accepted)}")
    return accepted


def run_uniform_certification(n_uniform: int = 500, scenario: str = "C") -> dict:
    print(f"\n{'='*65}")
    print(f"[1] UNIFORM SAMPLING (corrected solver, scenario={scenario})")
    print(f"{'='*65}")

    all_e = sample_uniform(n_target=n_uniform, scenario=scenario)
    n_total = len(all_e)
    in_K = [r for r in all_e if r["is_K"]]
    out_K = [r for r in all_e if not r["is_K"]]
    n_K = len(in_K)
    n_out = len(out_K)

    print(f"\nTotal viable: {n_total} | In K: {n_K} | Outside K: {n_out}")

    result = {"n_total": n_total, "n_K": n_K, "n_out": n_out}

    if in_K:
        dc = np.array([r["dchi"] for r in in_K])
        viol = int((dc <= 0).sum())
        result["K_dchi_min"] = float(dc.min())
        result["K_dchi_max"] = float(dc.max())
        result["K_dchi_median"] = float(np.median(dc))
        result["K_dchi_mean"] = float(dc.mean())
        result["K_dchi_std"] = float(dc.std())
        result["K_violations"] = viol
        result["K_margin"] = float(dc.min()) if viol == 0 else float("nan")
        print(f"  K dchi: min={dc.min():+.6f} median={np.median(dc):+.6f} max={dc.max():+.6f}")
        print(f"  K violations (dchi<=0): {viol}/{n_K} ({viol/n_K*100:.1f}%)")
        if viol > 0:
            viol_ex = sorted(in_K, key=lambda r: r["dchi"])[:5]
            for v in viol_ex:
                print(f"    dchi={v['dchi']:+.6f} chi0={v['chi_0']:.4f} ms={v['max_share']:.4f}")
    else:
        result["K_violations"] = -1

    if out_K:
        dc = np.array([r["dchi"] for r in out_K])
        viol = int((dc <= 0).sum())
        result["out_K_dchi_min"] = float(dc.min())
        result["out_K_dchi_median"] = float(np.median(dc))
        result["out_K_violations"] = viol
        print(f"  Outside K dchi: min={dc.min():+.6f} median={np.median(dc):+.6f}")
        print(f"  Outside K violations: {viol}/{n_out}")

    all_viol = [r for r in all_e if r["dchi"] <= 0]
    result["n_violations_total"] = len(all_viol)
    if all_viol:
        ms_v = np.array([v["max_share"] for v in all_viol])
        cv_v = np.array([v["chi_0"] for v in all_viol])
        result["violations_max_share_min"] = float(ms_v.min())
        result["violations_max_share_median"] = float(np.median(ms_v))
        result["violations_max_share_max"] = float(ms_v.max())
        result["violations_chi0_min"] = float(cv_v.min())
        result["violations_chi0_median"] = float(np.median(cv_v))
        result["violations_chi0_max"] = float(cv_v.max())
        result["violations_in_K"] = sum(1 for v in all_viol if v["is_K"])
        print(f"\n  Total violations: {len(all_viol)}")
        print(f"    max_share: min={ms_v.min():.4f} median={np.median(ms_v):.4f} max={ms_v.max():.4f}")
        print(f"    chi0: min={cv_v.min():.4f} median={np.median(cv_v):.4f} max={cv_v.max():.4f}")
        print(f"    violations in K: {result['violations_in_K']}")

    return result


# ============================================================================
# 2) CMA-ES adversarial (unrestricted, post-hoc K analysis)
# ============================================================================

def run_cma_unrestricted(
    scenario: str = "C", n_V: int = 2, n_H: int = 2,
    max_evals: int = 2000, restarts: int = 3,
    tag: str = "adversarial", base_seed: int = 20260503,
) -> dict:
    strategies = ["random", "concentrated_basket", "low_chi0", "high_chi0", "near_imprimitive"]
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)

    global_best_obj = np.inf
    global_best_theta = None
    global_best_meta = None
    runs = []

    for strat in strategies:
        if strat not in INIT_FUNCS:
            continue
        init_fn = INIT_FUNCS[strat]
        for r in range(restarts):
            seed = derive_seed(tag, scenario, n_V, n_H, strat, r, base_seed)
            rng = np.random.default_rng(seed)
            x0 = init_fn(encoding, rng)
            t0 = time.time()
            try:
                result = run_cma(encoding, x0, seed=seed, max_evals=max_evals)
            except Exception as e:
                print(f"  [{strat} r{r}] FAILED: {e}")
                continue
            dt = time.time() - t0
            best_obj = result["best_obj"]
            print(f"  [{strat} r{r}] best={best_obj:+.6f} evals={result['n_evals']} time={dt:.1f}s")
            if best_obj < global_best_obj and best_obj < PENALTY * 0.99:
                global_best_obj = best_obj
                global_best_theta = result["best_theta"]
                global_best_meta = {"strategy": strat, "restart": r, "seed": seed}
            runs.append({"strategy": strat, "restart": r, "seed": seed,
                         "best_obj": float(best_obj), "n_evals": result["n_evals"],
                         "elapsed_s": dt})

    rev = in_K_best = ms_best = chi0_best = None
    if global_best_theta is not None:
        rev = reverify(np.array(global_best_theta), encoding)
        decoded = decode_theta(np.array(global_best_theta), encoding)
        if decoded is not None:
            econ, _, _, _ = decoded
            ms_best = max_share_bmin(econ)
            sol0 = solve_full(econ, decoded[1], decoded[2], decoded[3])
            chi0_best = sol0["chi"] if sol0 else float("nan")
            in_K_best = is_K(econ, chi0_best) if sol0 else None

        print(f"\n  Global best: obj={global_best_obj:+.6f}")
        print(f"    K: {in_K_best} (max_share={ms_best:.4f}, chi0={chi0_best:.4f})")
        if rev:
            print(f"    verified: {rev.get('verified')}, all_negative: {rev.get('all_negative')}")
            print(f"    dchi_by_h: {rev.get('dchi_by_h')}")

    return {
        "global_best_obj": float(global_best_obj),
        "in_K": in_K_best, "max_share": ms_best, "chi0": chi0_best,
        "reverify": rev, "runs": runs,
    }


# ============================================================================
# 3) Violation surface mapping
# ============================================================================

def map_violation_surface(scenario: str = "C", n_grid: int = 200,
                          base_seed: int = 20260505) -> dict:
    print(f"\n{'='*65}")
    print(f"[3] VIOLATION SURFACE MAPPING")
    print(f"{'='*65}")

    all_e = sample_uniform(n_target=n_grid, scenario=scenario,
                           base_seed=base_seed, max_attempts_factor=200)
    viol = [r for r in all_e if r["dchi"] <= 0]

    print(f"  Total: {len(all_e)} | Violations: {len(viol)}")

    if viol:
        viol_above = [v for v in viol if v["chi_0"] >= 0.40]
        viol_below = [v for v in viol if v["chi_0"] < 0.40]
        print(f"  Violations above chi0>=0.40: {len(viol_above)}")
        print(f"  Violations below chi0<0.40: {len(viol_below)}")

        if viol_above:
            max_ms = max(v["max_share"] for v in viol_above)
            min_chi = max(v["chi_0"] for v in viol)
            print(f"  Tightest K to exclude ALL violations: max_share < {max_ms:.4f} OR chi0 > {min_chi:.4f}")
            return {"n_total": len(all_e), "n_viol": len(viol),
                    "viol_above_chi040": len(viol_above),
                    "max_ms_viol_above_chi040": max_ms,
                    "tightest_max_share": max_ms,
                    "tightest_chi0": min_chi}
        else:
            return {"n_total": len(all_e), "n_viol": len(viol),
                    "viol_above_chi040": 0,
                    "note": "no violations at chi0>=0.40"}
    return {"n_total": len(all_e), "n_viol": 0, "note": "no violations"}


# ============================================================================
# 4) Main
# ============================================================================

def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--uniform-only", action="store_true")
    parser.add_argument("--n-uniform", type=int, default=500)
    parser.add_argument("--cma-evals", type=int, default=1000)
    parser.add_argument("--cma-restarts", type=int, default=2)
    parser.add_argument("--scenario", default="C")
    parser.add_argument("--map-surface", action="store_true")
    args = parser.parse_args()

    t_start = time.time()
    results = {
        "solver": "adversarial_search.py (F1/F4/r_V bracket corrected)",
        "scenario": args.scenario,
    }

    # 1. Uniform
    u = run_uniform_certification(n_uniform=args.n_uniform, scenario=args.scenario)
    results["uniform"] = u

    # 2. CMA-ES
    if not args.uniform_only:
        cma = run_cma_unrestricted(
            scenario=args.scenario,
            max_evals=args.cma_evals, restarts=args.cma_restarts,
        )
        results["cma"] = cma

    # 3. Surface
    if args.map_surface:
        results["violation_surface"] = map_violation_surface(scenario=args.scenario)

    results["elapsed_sec"] = time.time() - t_start

    out_path = HERE / "revalidate_K_summary.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2, default=str)
    print(f"\nResults saved to {out_path} ({results['elapsed_sec']:.1f}s)")

    # === Honest status ===
    print(f"\n{'='*65}")
    print(f"HONEST STATUS — K_Composite sob solver corrigido")
    print(f"{'='*65}")

    u = results["uniform"]
    if u.get("K_violations", -1) == 0:
        print(f"[PASS] Uniform K: {u['n_K']} econ, 0 violacoes.")
        print(f"       dchi(K) in [{u.get('K_dchi_min','?'):+.6f}, {u.get('K_dchi_max','?'):+.6f}]")
    elif u.get("K_violations", -1) > 0:
        print(f"[FAIL] Uniform K: {u['K_violations']} viol em {u['n_K']} econ!")
    else:
        print(f"[WARN] Uniform K: sem dados (n_K=0)")

    if not args.uniform_only:
        c = results.get("cma", {})
        best = c.get("global_best_obj", float("nan"))
        in_K_b = c.get("in_K")
        print(f"  CMA-ES best: {best:+.6f}, in K={in_K_b}")
        if isinstance(best, (int, float)) and np.isfinite(best) and best < -1e-6:
            print(f"  {'[FAIL] in K!' if in_K_b else '[INFO] outside K (expected)'}")
        else:
            print(f"  [PASS] CMA-ES: no viable counterexample")

    print(f"\nComparison with ORIGINAL (bugged solver):")
    print(f"  Original: 1000 uniform K: 0 viol | 12000 CMA-ES K: 0 | best outside: -2.31")
    print(f"  Agora:    {u.get('n_K','?')} uniform K: {u.get('K_violations','?')} viol")
    if u.get("K_violations", -1) == 0:
        print(f"\n=> K_composite SURVIVES the corrected solver. Status: partial theorem stands.")
    else:
        print(f"\n=> K_composite DOES NOT SURVIVE. Threshold adjustment required.")


if __name__ == "__main__":
    main()
