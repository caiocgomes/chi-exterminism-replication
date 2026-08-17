r"""
Quick adversarial sweep using the corrected solver.

Loads adversarial_search_corrected.py's solver and runs CMA-ES search
on scenario C (material perturbation, where original found -2.31).
Reports best dchi/dpi_H found.

Usage:
    python run_corrected_sweep.py [--quick]
"""
import json
import sys
import os
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

# We import from the corrected file directly
import numpy as np
from adversarial_search_corrected import (
    Encoding, Economy, solve_full, compute_dchi_dpi, evaluate, reverify,
    viability_check, derive_seed, PENALTY,
    solve_V_prices_given_pH, solve_H_prices,
    perron_left,
)
from adversarial_search_corrected import INIT_FUNCS as CORRECTED_INIT


def run_single_search(encoding, x0, seed, max_evals=500):
    """Minimal CMA-ES to find negative dchi/dpi_H."""
    import cma

    popsize = 4 + int(3 * np.log(encoding.dim))
    opts = {
        'seed': seed, 'verbose': -9, 'maxfevals': max_evals,
        'popsize': popsize, 'tolfun': 1e-9, 'tolx': 1e-9,
    }
    es = cma.CMAEvolutionStrategy(x0, 0.5, opts)
    n_evals = 0
    best_obj = np.inf
    best_theta = x0.copy()

    while not es.stop() and n_evals < max_evals:
        sols = es.ask()
        objs = [evaluate(s, encoding) for s in sols]
        es.tell(sols, objs)
        n_evals += len(sols)
        for s, o in zip(sols, objs):
            if o < best_obj:
                best_obj = o
                best_theta = s.copy()

    return best_theta, best_obj, n_evals


def json_primitive_verification():
    """Verify the corrected solver on the saved JSON primitives."""
    json_path = HERE / "near_miss_C_2x2.json"
    if not json_path.exists():
        print(f"  JSON not found at {json_path}, skipping.")
        return

    print("=" * 60)
    print("1. PRIMITIVE VERIFICATION (near_miss_C_2x2.json)")
    print("=" * 60)
    with open(json_path) as f:
        data = json.load(f)

    A_VV = np.array(data['A_VV']); A_HH = np.array(data['A_HH'])
    A_VH = np.array(data['A_VH']); tilde_A_HV = np.array(data['tilde_A_HV'])
    tilde_l_V = np.array(data['tilde_l_V']); l_H = np.array(data['l_H'])
    b_min = np.array(data['b_min']); eta_compose = np.array(data['eta_compose'])
    q_H = np.array(data['q_H']); q_V = np.array(data['q_V'])
    lambda_V = data['lambda_V']; alpha_H = data['alpha_H']; eps = data['eps']

    econ = Economy(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                   tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min,
                   eta_compose=eta_compose, alpha_H=alpha_H,
                   q_H=q_H, q_V=q_V, lambda_V=lambda_V)

    for pi_H in [0.10, 0.50, 0.90, 0.99]:
        sol = solve_full(econ, eta=0.0, eps=eps, pi_H=pi_H)
        if sol is None:
            print(f"  pi_H={pi_H:.2f}: FAILED")
            continue
        dchi, _, _ = compute_dchi_dpi(econ, eta=0.0, eps=eps, pi_H=pi_H)
        print(f"  pi_H={pi_H:.2f}: chi={sol['chi']:.6f}  r_V={sol['r_V']:.4f}  "
              f"r_H={sol['r_H']:.4f}  dchi/dpi={dchi:+.6f}")


def run_adversarial_sweep():
    """Run a quick CMA-ES search looking for negative dchi/dpi_H."""
    print("\n" + "=" * 60)
    print("2. ADVERSARIAL SWEEP (corrected solver, scenario C, 2x2)")
    print("=" * 60)

    encoding = Encoding(n_V=2, n_H=2, scenario='C')
    strategies = ['random', 'concentrated_basket', 'low_chi0', 'high_chi0', 'perturbation_max']
    restarts = 2
    max_evals = 600

    global_best = np.inf
    global_best_details = None

    for strat in strategies:
        if strat not in CORRECTED_INIT:
            print(f"  [{strat}] unknown init, skip")
            continue
        for r in range(restarts):
            seed = derive_seed("C", 2, 2, strat, r, 0)
            rng = np.random.default_rng(seed)
            x0 = CORRECTED_INIT[strat](encoding, rng)
            t0 = time.time()
            best_theta, best_obj, n_evals = run_single_search(
                encoding, x0, seed, max_evals=max_evals)
            dt = time.time() - t0
            print(f"  [{strat} r{r}] best={best_obj:+.6f}  evals={n_evals}  time={dt:.1f}s")

            if best_obj < global_best and best_obj < PENALTY * 0.99:
                global_best = best_obj
                details = evaluate(best_theta, encoding, return_details=True)
                if isinstance(details, dict):
                    global_best_details = details
                    rev = reverify(best_theta, encoding)
                    global_best_details['reverify'] = rev
                    print(f"    *** new global best: dchi/dpi = {best_obj:+.6f} ***")
                    if rev.get('verified') and rev.get('all_negative'):
                        print(f"    *** COUNTEREXAMPLE: dchi by h = {rev['dchi_by_h']} ***")
                    else:
                        print(f"    reverify: verified={rev.get('verified')} "
                              f"neg={rev.get('all_negative')} min_abs={rev.get('min_abs_dchi', '?')}")

    return global_best, global_best_details


def main():
    json_primitive_verification()
    global_best, details = run_adversarial_sweep()

    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"Global best dchi/dpi_H = {global_best:+.6f}")
    if details:
        print(f"  chi0 = {details.get('chi0', '?'):.4f}")
        print(f"  r_V = {details.get('r_V', '?'):.4f}")
        print(f"  r_H = {details.get('r_H', '?'):.4f}")
        print(f"  pi_H = {details.get('pi_H', '?'):.4f}")
        print(f"  eps = {details.get('eps', '?'):.4f}")
        print(f"  eta = {details.get('eta', '?'):.4f}")
        rev = details.get('reverify', {})
        if rev:
            print(f"  reverify dchi by h: {rev.get('dchi_by_h', '?')}")
            print(f"  verified = {rev.get('verified')}")
            print(f"  all_negative = {rev.get('all_negative')}")
    print(f"\nCounterexample found: {global_best < -1e-6 and details.get('reverify', {}).get('verified') and details['reverify'].get('all_negative')}")
    print(f"Best achievable violation (most negative dchi): {global_best:+.6f}")


if __name__ == "__main__":
    main()
