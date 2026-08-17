"""
B_i verification sweep: entrywise positivity of -B_i (Conjecture 1, eq:entrywise-positivity).

Anchors the Part-I rows of Table (consolidated evidence) of the working paper.
Replaces the legacy counts (5,323 / 1,320 / 5,002) whose generating scripts were
not archived, with a fully documented protocol.

Protocol (seed 12345):
  - Strata: n = 2 and n = 3, 2,500 admissible economies each.
  - A_HH ~ U(0.05, 0.25) entrywise. Strictly positive entries, hence primitive by
    construction (A_HH > 0 componentwise implies A_HH^k > 0 for all k).
  - b_H ~ U(0.5, 1.5); c ~ U(0.05, 0.30); l_H = c * U(0.2, 0.5) componentwise.
  - Viability: rho* solves rho* c (I - rho* A_HH)^{-1} b_H = 1, accepted for
    rho* in (1.05, 1/rho(A_HH) - 0.05).
  - Checks per economy, over all i in {1..n} (economy-level counts):
      1. entrywise:       (-B_i)_jk >= 0 for all j, k and all i
      2. strict positive: each -B_i has at least one strictly positive entry
      3. scalar off-diag: (-B_i)_jk >= 0 for all j != i, k != i and all i
         (the scalar translation eq:desigualdade-chave of the reduction draft,
         restricted to off-diagonal positions relative to i)

Outputs: B_i_verification_sweep_results.json (counts + any violation details).
"""

import json
import numpy as np

from B_i_module import build_B_i, solve_rho_star

SEED = 12345
TARGET_PER_STRATUM = 2500


def sample_economy(rng, n):
    A = rng.uniform(0.05, 0.25, (n, n))
    b = rng.uniform(0.5, 1.5, n)
    c = rng.uniform(0.05, 0.30, n)
    l = c * rng.uniform(0.2, 0.5, n)
    return A, b, c, l


def admissible(A, b, c):
    """Viability gate: rho* in (1.05, 1/rho(A) - 0.05)."""
    eig_max = np.max(np.abs(np.linalg.eigvals(A)))
    if eig_max <= 0:
        return None
    rho_max = 1.0 / eig_max
    if rho_max - 0.05 <= 1.05:
        return None
    try:
        rho = solve_rho_star(A, b, c, eps=1e-6)
    except ValueError:
        return None
    if 1.05 < rho < rho_max - 0.05:
        return rho
    return None


def run_stratum(rng, n, target):
    tested, adm = 0, 0
    violations = {k: [] for k in ("entrywise", "strict_positive", "scalar_offdiag")}
    while adm < target:
        tested += 1
        A, b, c, l = sample_economy(rng, n)
        rho = admissible(A, b, c)
        if rho is None:
            continue
        adm += 1
        ok_entry, ok_strict, ok_offdiag = True, True, True
        for i in range(n):
            B, _ = build_B_i(A, b, c, l, i, rho_star=rho)
            negB = -B
            if not np.all(negB >= 0):
                ok_entry = False
            if not np.any(negB > 1e-12):
                ok_strict = False
            for j in range(n):
                for k in range(n):
                    if j != i and k != i and negB[j, k] < 0:
                        ok_offdiag = False
        if not ok_entry:
            violations["entrywise"].append({"n": n, "adm_idx": adm, "A": A.tolist(),
                                            "b": b.tolist(), "c": c.tolist(), "l": l.tolist(),
                                            "rho": float(rho)})
        if not ok_strict:
            violations["strict_positive"].append({"n": n, "adm_idx": adm,
                                                  "rho": float(rho)})
        if not ok_offdiag:
            violations["scalar_offdiag"].append({"n": n, "adm_idx": adm,
                                                 "rho": float(rho)})
    return {"tested": tested, "admissible": adm, "violations": violations}


def main():
    rng = np.random.default_rng(SEED)
    results = {
        "protocol": (
            "A_HH ~ U(0.05,0.25) entrywise (primitive by construction); "
            "b_H ~ U(0.5,1.5); c ~ U(0.05,0.30); l_H = c*U(0.2,0.5); "
            "viability: rho* in (1.05, 1/rho(A_HH)-0.05); economy-level counts over all i"
        ),
        "seed": SEED,
        "target_per_stratum": TARGET_PER_STRATUM,
        "strata": {},
    }
    for n in (2, 3):
        r = run_stratum(rng, n, TARGET_PER_STRATUM)
        results["strata"][str(n)] = r
        print(f"n={n}: tested={r['tested']} admissible={r['admissible']} "
              f"violations={ {k: len(v) for k, v in r['violations'].items()} }")

    with open("B_i_verification_sweep_results.json", "w") as f:
        json.dump(results, f, indent=2)
    print("written B_i_verification_sweep_results.json")


if __name__ == "__main__":
    main()
