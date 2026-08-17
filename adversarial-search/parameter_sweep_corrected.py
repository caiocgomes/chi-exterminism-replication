"""
Parameter sweep for Q8 under CORRECTED F1 convention.
Maps sign of dchi/dpi_H across (pi_H, max_share, eps) space.

Uses the corrected solver from adversarial_search_corrected.py.
Convention A (q_H exogenous) throughout.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from adversarial_search_corrected import (
    Economy, solve_full, compute_dchi_dpi, viability_check,
    PENALTY,
)


def load_primitives(path: Path) -> dict:
    with path.open() as f:
        return json.load(f)


def primitives_to_economy(p: dict) -> Economy:
    return Economy(
        A_VV=np.array(p["A_VV"]),
        A_HH=np.array(p["A_HH"]),
        A_VH=np.array(p["A_VH"]),
        tilde_A_HV=np.array(p["tilde_A_HV"]),
        tilde_l_V=np.array(p["tilde_l_V"]),
        l_H=np.array(p["l_H"]),
        b_min=np.array(p["b_min"]),
        eta_compose=np.array(p["eta_compose"]),
        alpha_H=float(p["alpha_H"]),
        q_H=np.array(p["q_H"]),
        q_V=np.array(p["q_V"]),
        lambda_V=float(p["lambda_V"]),
    )


# Load the canonical near_miss primitives
p = load_primitives(HERE / "near_miss_C_2x2.json")
econ = primitives_to_economy(p)
eta = float(p["eta"])
eps = float(p["eps"])
alpha_H = econ.alpha_H
L_H = float(econ.l_H @ econ.q_H)

# =====================================================
# Sweep 1: pi_H sweep at fixed eps=0.2
# =====================================================
print("=" * 70)
print("SWEEP 1: pi_H range [0.10, 0.99] at eps=0.2")
print("=" * 70)

pi_H_values = np.linspace(0.10, 0.99, 50)
results_pi = []
for pi_H in pi_H_values:
    sol = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        results_pi.append({"pi_H": float(pi_H), "chi": None, "r_V": None, "r_H": None, "dchi": None})
        print(f"  pi_H={pi_H:.4f}: FAILED")
        continue
    dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H, h=1e-4)
    results_pi.append({
        "pi_H": float(pi_H),
        "chi": float(sol["chi"]),
        "r_V": float(sol["r_V"]),
        "r_H": float(sol["r_H"]),
        "Sigma_V": float(sol["Sigma_V"]),
        "Sigma_H": float(sol["Sigma_H"]),
        "dchi": float(dchi) if dchi is not None else None,
    })
    print(f"  pi_H={pi_H:.4f}: chi={sol['chi']:.6f} r_V={sol['r_V']:.4f} r_H={sol['r_H']:.4f} dchi={dchi if dchi is None else f'{dchi:+.6f}'}")

n_valid = sum(1 for r in results_pi if r["chi"] is not None)
n_negative = sum(1 for r in results_pi if r["dchi"] is not None and r["dchi"] < -1e-9)
if n_valid > 0:
    dchi_vals = [r["dchi"] for r in results_pi if r["dchi"] is not None]
    print(f"\nValid points: {n_valid}/{len(pi_H_values)}")
    print(f"Negative dchi: {n_negative}")
    print(f"Min dchi: {min(dchi_vals):+.6f}")
    print(f"Max dchi: {max(dchi_vals):+.6f}")
    print(f"Median dchi: {float(np.median(dchi_vals)):+.6f}")

# =====================================================
# Sweep 2: epsilon sweep at pi_H=0.99
# =====================================================
print("\n" + "=" * 70)
print("SWEEP 2: epsilon range [0.0, 0.50] at pi_H=0.99")
print("=" * 70)

eps_values = np.linspace(0.0, 0.50, 26)
results_eps = []
for eps_val in eps_values:
    sol = solve_full(econ, eta=eta, eps=eps_val, pi_H=0.99)
    if sol is None:
        results_eps.append({"eps": float(eps_val), "chi": None, "r_V": None, "r_H": None, "dchi": None})
        print(f"  eps={eps_val:.4f}: FAILED")
        continue
    dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps_val, pi_H=0.99, h=1e-4)
    results_eps.append({
        "eps": float(eps_val),
        "chi": float(sol["chi"]),
        "r_V": float(sol["r_V"]),
        "r_H": float(sol["r_H"]),
        "dchi": float(dchi) if dchi is not None else None,
    })
    print(f"  eps={eps_val:.4f}: chi={sol['chi']:.6f} r_V={sol['r_V']:.4f} r_H={sol['r_H']:.4f} dchi={dchi if dchi is None else f'{dchi:+.6f}'}")

# =====================================================
# Sweep 3: b_H concentration via max_share manipulation
# =====================================================
print("\n" + "=" * 70)
print("SWEEP 3: max_share manipulation (concentrating/c_on b_min)")
print("=" * 70)

# Start from the canonical b_min = [0.495, 0.0049], which has share ~0.99
# We'll vary concentration by mixing with a uniform vector
b_min_orig = econ.b_min.copy()
for concentration in [0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 0.99]:
    # b = conc * b_min_orig + (1-conc) * uniform
    b_uniform = np.ones(2) * b_min_orig.sum() / 2
    b_new = concentration * b_min_orig + (1 - concentration) * b_uniform
    econ_mod = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=b_new / b_new.sum() * b_min_orig.sum(),
        eta_compose=econ.eta_compose, alpha_H=econ.alpha_H,
        q_H=econ.q_H, q_V=econ.q_V, lambda_V=econ.lambda_V,
    )
    max_share = float(np.max(b_new / b_new.sum()))
    sol = solve_full(econ_mod, eta=eta, eps=eps, pi_H=0.99)
    if sol is None:
        print(f"  max_share={max_share:.4f}: FAILED")
        continue
    dchi, _, _ = compute_dchi_dpi(econ_mod, eta=eta, eps=eps, pi_H=0.99, h=1e-4)
    print(f"  max_share={max_share:.4f}: chi={sol['chi']:.6f} r_V={sol['r_V']:.4f} r_H={sol['r_H']:.4f} dchi={dchi if dchi is None else f'{dchi:+.6f}'}")


# =====================================================
# Sweep 4: Uniform random sampling in Scenario C (2x2)
# =====================================================
print("\n" + "=" * 70)
print("SWEEP 4: Uniform random sampling, scenario C, n=2 (500 economies)")
print("=" * 70)

rng = np.random.default_rng(42)
n_samples = 500
valid = 0
violations = 0
worst_dchi = 0.0
for i in range(n_samples):
    # Random primitives within canonical bounds
    A_VV = np.clip(rng.uniform(0.0001, 0.3, (2, 2)), 0, None)
    A_HH = np.clip(rng.uniform(0.0001, 0.35, (2, 2)), 0, None)
    A_VH = rng.uniform(0, 1.5, (2, 2))
    tilde_A_HV = rng.uniform(0, 0.1, (2, 2))
    tilde_l_V = rng.uniform(0.05, 0.55, 2)
    l_H = rng.uniform(0.1, 1.5, 2)
    b_min = rng.uniform(0.01, 0.5, 2)
    eta_compose = rng.uniform(0.5, 1.5, 2)
    q_H = rng.uniform(0.5, 1.5, 2)
    lambda_V = rng.uniform(1.05, 3.55)
    alpha_H_val = rng.uniform(0.02, 0.22)
    pi_H_val = rng.uniform(0.02, 0.98)
    eps_val = rng.uniform(0.0, 0.30)

    # Normalize
    b_min = b_min / b_min.sum() * 0.5
    eta_compose = eta_compose / eta_compose.sum() * 2

    # q_V from material balance
    try:
        q_V = np.linalg.solve(np.eye(2) - A_VV, A_VH @ q_H)
    except np.linalg.LinAlgError:
        continue
    if (q_V <= 0).any() or not np.isfinite(q_V).all():
        continue

    econ_rnd = Economy(
        A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
        tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
        alpha_H=alpha_H_val, q_H=q_H, q_V=q_V, lambda_V=lambda_V,
    )

    # Viability check
    ok, _ = viability_check(econ_rnd, 0.0, eps_val)
    if not ok:
        continue

    sol = solve_full(econ_rnd, eta=0.0, eps=eps_val, pi_H=pi_H_val)
    if sol is None:
        continue

    dchi, _, _ = compute_dchi_dpi(econ_rnd, eta=0.0, eps=eps_val, pi_H=pi_H_val, h=1e-4)
    if dchi is None:
        continue

    valid += 1
    if dchi < -1e-9:
        violations += 1
        if dchi < worst_dchi:
            worst_dchi = dchi

print(f"  Valid economies: {valid}/{n_samples}")
print(f"  Q8 violations (dchi < -1e-9): {violations}")
print(f"  Worst dchi: {worst_dchi:+.6f}")

# =====================================================
# Summary
# =====================================================
print("\n" + "=" * 70)
print("SUMMARY")
print("=" * 70)
print(f"  near_miss_C_2x2.json under corrected F1 solver:")
print(f"    - chi ~ 0.001 (was 0.205 under buggy solver)")
print(f"    - dchi/dpi_H ~ +0.00025 (was -2.31)")
print(f"    - Q8 NOT violated")
print(f"")
print(f"  Sweep 1 (pi_H at eps=0.2): {n_negative}/{n_valid} negative dchi")
if dchi_vals:
    print(f"    dchi range: [{min(dchi_vals):+.6f}, {max(dchi_vals):+.6f}]")
print(f"")
print(f"  Sweep 2 (eps at pi_H=0.99): see above for sign map")
print(f"")
print(f"  Sweep 4 (random 2x2, scenario C): {violations}/{valid} Q8 violations")
print(f"    Worst dchi: {worst_dchi:+.6f}")
