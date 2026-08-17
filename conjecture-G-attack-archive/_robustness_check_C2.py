"""Robustness check: how many Gaussian perturbations (sigma=0.05) of the
C=2.0 falsifier still produce min G_2 < 0 under K_composite + G_refined > 0?

Mirrors what Frente 06 did for the original near-miss contraex.
"""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(HERE))

from adversarial_search import Economy, solve_full

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH


with (HERE / "11-counterex-C2.0.json").open() as f:
    d = json.load(f)

econ_c = Economy(
    A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
    A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
    tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
    b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
    alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
    q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
)
eta_c = float(d["eta"]); eps_c = float(d["eps"]); pi_H_c = float(d["pi_H"])
C = float(d["C"])


def is_K_composite(econ, chi_0):
    ms = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    return ms <= 0.85 and chi_0 >= 0.40


def compute_G_refined(econ, b_H_eq, chi_0_static, pi_H, C):
    al = abs(align_bH_AVH(b_H_eq, econ.A_VH)["cos_dep"])
    ms = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    return (1 - ms) * chi_0_static - C * al * pi_H * ms


def evaluate_falsifier(econ, eta, eps, pi_H, C, h=1e-5):
    """Return dict with K_ok, G_refined, min_G2, falsified flag."""
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return {"valid": False, "reason": "solver_fail"}
    chi_0 = sol0["chi"]
    sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None:
        return {"valid": False, "reason": "static_fail"}
    chi_0_static = sol_static["chi"]
    b_H_eq = sol0["b_H"]
    K_ok = is_K_composite(econ, chi_0)
    G_refined = compute_G_refined(econ, b_H_eq, chi_0_static, pi_H, C)
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    G2 = np.full((nV, nH), float("nan"))
    for k in range(nV):
        for j in range(nH):
            A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
            A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
                q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
            except Exception:
                return {"valid": False, "reason": "qV_fail"}
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                return {"valid": False, "reason": "qV_neg"}
            econ_p = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
                             tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                             l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                             alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p,
                             lambda_V=econ.lambda_V)
            econ_m = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_m,
                             tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                             l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                             alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_m,
                             lambda_V=econ.lambda_V)
            sp = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
            sm = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
            if sp is None or sm is None:
                return {"valid": False, "reason": "perturb_solver_fail"}
            G2[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    min_G2 = float(G2.min())
    falsified = K_ok and G_refined > 0 and min_G2 < 0
    return {
        "valid": True, "K_ok": K_ok, "chi_0": float(chi_0),
        "G_refined": float(G_refined), "min_G2": min_G2,
        "falsified": bool(falsified),
    }


print("=" * 60)
print("ROBUSTNESS CHECK: C=2.0 falsifier, sigma=0.05 Gaussian perturbations")
print("=" * 60)

# Original
res0 = evaluate_falsifier(econ_c, eta_c, eps_c, pi_H_c, C)
print(f"Original: K_ok={res0['K_ok']} G_ref={res0['G_refined']:+.4f} "
      f"min_G2={res0['min_G2']:+.4f} falsified={res0['falsified']}")

# Perturbations
N_PERT = 30
sigma = 0.05
rng = np.random.default_rng(20260430)
results = []
for i in range(N_PERT):
    A_VV = econ_c.A_VV * np.exp(rng.normal(0, sigma, econ_c.A_VV.shape))
    A_HH = econ_c.A_HH * np.exp(rng.normal(0, sigma, econ_c.A_HH.shape))
    A_VH = econ_c.A_VH * np.exp(rng.normal(0, sigma, econ_c.A_VH.shape))
    tildeAHV = econ_c.tilde_A_HV * np.exp(rng.normal(0, sigma, econ_c.tilde_A_HV.shape))
    l_H = econ_c.l_H * np.exp(rng.normal(0, sigma, econ_c.l_H.shape))
    b_min = econ_c.b_min * np.exp(rng.normal(0, sigma, econ_c.b_min.shape))
    q_H = econ_c.q_H * np.exp(rng.normal(0, sigma, econ_c.q_H.shape))
    try:
        q_V = np.linalg.solve(np.eye(2) - A_VV, A_VH @ q_H)
    except Exception:
        results.append({"i": i, "valid": False, "reason": "qV_solve"})
        continue
    if (q_V <= 0).any():
        results.append({"i": i, "valid": False, "reason": "qV_neg"})
        continue
    econ_p = Economy(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tildeAHV,
                     tilde_l_V=econ_c.tilde_l_V, l_H=l_H, b_min=b_min,
                     eta_compose=econ_c.eta_compose, alpha_H=econ_c.alpha_H,
                     q_H=q_H, q_V=q_V, lambda_V=econ_c.lambda_V)
    res = evaluate_falsifier(econ_p, eta_c, eps_c, pi_H_c, C)
    res["i"] = i
    results.append(res)
    if i % 5 == 0:
        print(f"  perturb {i}: valid={res.get('valid')} "
              f"falsified={res.get('falsified', '-')} "
              f"min_G2={res.get('min_G2', float('nan')):+.4f}")

valid = [r for r in results if r.get("valid")]
falsified = [r for r in valid if r.get("falsified")]
K_ok_count = [r for r in valid if r.get("K_ok")]

print()
print(f"Total perturbations: {N_PERT}")
print(f"Valid (no solver/feasibility fail): {len(valid)}/{N_PERT}")
print(f"In K_composite: {len(K_ok_count)}/{len(valid)}")
print(f"Falsifies the implication (K + G_ref>0 + min_G2<0): {len(falsified)}/{len(valid)} "
      f"= {len(falsified)/max(len(valid),1)*100:.1f}%")

# Distribution of min_G2 in valid sample
if valid:
    min_G2_vals = [r["min_G2"] for r in valid]
    print(f"\nDistribution of min_G2 over valid perturbations:")
    print(f"  min: {min(min_G2_vals):+.4f}")
    print(f"  median: {np.median(min_G2_vals):+.4f}")
    print(f"  max: {max(min_G2_vals):+.4f}")
    print(f"  fraction < 0: {sum(1 for v in min_G2_vals if v < 0)/len(min_G2_vals)*100:.1f}%")

# Save results
with (HERE / "11-counterex-C2-robustness.json").open("w") as f:
    json.dump({
        "N_perturbations": N_PERT,
        "sigma": sigma,
        "valid": len(valid),
        "K_ok": len(K_ok_count),
        "falsified": len(falsified),
        "falsified_fraction_among_valid": len(falsified) / max(len(valid), 1),
        "results": results,
        "original": res0,
    }, f, indent=2)
print(f"\nSaved: 11-counterex-C2-robustness.json")
