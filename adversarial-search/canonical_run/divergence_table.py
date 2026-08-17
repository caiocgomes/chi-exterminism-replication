"""
Divergence table: canonical F1-F5 (Convention B) vs original adversarial_search.py
solver applied to the saved near_miss_C_2x2.json primitives.

Run: cd outputs/.drafts/adversarial-search && python canonical_run/divergence_table.py
"""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent.parent  # adversarial-search/
sys.path.insert(0, str(HERE))

from adversarial_search import solve_full as solve_original  # original (broken) solver
from adversarial_search import Economy as EconomyOrig
from adversarial_search_canonical import (
    solve_canonical, compute_dchi_dpi, Economy as EconomyCanon
)

with open(HERE / "near_miss_C_2x2.json") as f:
    data = json.load(f)

A_VV = np.array(data['A_VV']); A_HH = np.array(data['A_HH'])
A_VH = np.array(data['A_VH']); tilde_A_HV = np.array(data['tilde_A_HV'])
tilde_l_V = np.array(data['tilde_l_V']); l_H = np.array(data['l_H'])
b_min = np.array(data['b_min']); eta_compose = np.array(data['eta_compose'])
q_H = np.array(data['q_H']); q_V = np.array(data['q_V'])
alpha_H = data['alpha_H']; lambda_V = data['lambda_V']
eps = data['eps']; eta = data['eta']

econ_orig = EconomyOrig(
    A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
    tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
    alpha_H=alpha_H, q_H=q_H, q_V=q_V, lambda_V=lambda_V,
)
econ_canon = EconomyCanon(
    A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
    tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
    alpha_H=alpha_H, q_H_decoded=q_H, L_H_exog=float(l_H @ q_H),
    lambda_V=lambda_V,
)

print("=" * 72)
print("DIVERGENCE TABLE: original solver vs canonical F1-F5 solver")
print("at saved JSON primitives (near_miss_C_2x2.json), eps =", eps)
print("=" * 72)

print(f"\n{'pi_H':>6} | {'orig chi':>10} {'orig r_V':>10} {'orig r_H':>10} | "
      f"{'canon chi':>10} {'canon r_V':>10} {'canon r_H':>10} {'res':>9}")
print("-" * 90)

for pi_H in [0.30, 0.50, 0.70, 0.90, 0.97, 0.99]:
    sol_o = solve_original(econ_orig, eta=eta, eps=eps, pi_H=pi_H)
    sol_c = solve_canonical(econ_canon, eta=eta, eps=eps, pi_H=pi_H)
    o_str = (f"{sol_o['chi']:>10.4f} {sol_o['r_V']:>10.4f} {sol_o['r_H']:>10.4f}"
             if sol_o else f"{'FAIL':>32}")
    c_str = (f"{sol_c['chi']:>10.6f} {sol_c['r_V']:>10.4f} {sol_c['r_H']:>10.4f} {sol_c['residual_inf']:>9.1e}"
             if sol_c else f"{'FAIL':>42}")
    print(f"{pi_H:>6.2f} | {o_str} | {c_str}")

print("\n--- dchi/dpi at pi_H=0.99 ---")
# Note: original uses tighter h
from adversarial_search import compute_dchi_dpi as compute_dchi_orig
dchi_o, _, _ = compute_dchi_orig(econ_orig, eta=eta, eps=eps, pi_H=0.99, h=1e-3)
dchi_c, _, _ = compute_dchi_dpi(econ_canon, eta=eta, eps=eps, pi_H=0.99, h=1e-3)
print(f"  original: dchi/dpi_H = {dchi_o}")
print(f"  canonical: dchi/dpi_H = {dchi_c}")
print(f"  JSON best_obj reported: {data['best_obj']}")

print("\n--- F1 residual at original solver's reported equilibrium ---")
# If original solver returns chi=0.205, r_V=2.328, r_H=1.582 at pi_H=0.99,
# check residual against canonical F1 (no extra (1+r_V)).
sol_o99 = solve_original(econ_orig, eta=eta, eps=eps, pi_H=0.99)
if sol_o99 is not None:
    p_V_o = sol_o99['p_V']; p_H_o = sol_o99['p_H']
    r_V_o = sol_o99['r_V']
    M_VV = np.eye(2) - (1.0 + r_V_o) * A_VV
    F1_canonical_residual = p_V_o @ M_VV - eps * (p_H_o @ tilde_A_HV)
    print(f"  p_V_orig (sum={p_V_o.sum():.4f}): {p_V_o}")
    print(f"  ||F1_canonical(p_V_orig)||_inf = {np.abs(F1_canonical_residual).max():.4e}")
    print(f"  (canonical F1 has NO (1+r_V) factor on RHS; original DID compound.)")
