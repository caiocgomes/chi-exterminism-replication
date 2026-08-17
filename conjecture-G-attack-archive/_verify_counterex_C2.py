"""Independent verification of the C=2.0 falsifier."""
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

econ = Economy(
    A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
    A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
    tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
    b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
    alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
    q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
)
eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])
C = float(d["C"])

print("=" * 60)
print("INDEPENDENT VERIFICATION OF C=2.0 FALSIFIER")
print("=" * 60)
print(f"Loaded from 11-counterex-C2.0.json")
print(f"eta={eta:.4f} eps={eps:.4f} pi_H={pi_H:.4f}")
print(f"max_share(b_min) = {econ.b_min.max() / econ.b_min.sum():.4f}")

# Baseline equilibrium
sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
print(f"\nBaseline solve_full:")
print(f"  chi_0 = {sol0['chi']:.4f}")
print(f"  Sigma_V = {sol0['Sigma_V']:.4f}, Sigma_H = {sol0['Sigma_H']:.4f}")
print(f"  b_H_eq = {sol0['b_H']}")

# K_composite check
ms = float(econ.b_min.max() / econ.b_min.sum())
print(f"\nK_composite check:")
print(f"  max_share(b_min) = {ms:.4f} <= 0.85? {ms <= 0.85}")
print(f"  chi_0 = {sol0['chi']:.4f} >= 0.40? {sol0['chi'] >= 0.40}")
print(f"  K_composite holds: {ms <= 0.85 and sol0['chi'] >= 0.40}")

# G_refined^(2)
sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
chi_0_static = sol_static['chi']
b_H_eq = sol0['b_H']
al = abs(align_bH_AVH(b_H_eq, econ.A_VH)["cos_dep"])
ms_eq = float(b_H_eq.max() / b_H_eq.sum())
G_refined = (1 - ms_eq) * chi_0_static - C * al * pi_H * ms_eq
print(f"\nG_refined^(2)(C=2.0):")
print(f"  chi_0_static = {chi_0_static:.4f}")
print(f"  max_share(b_H_eq) = {ms_eq:.4f}")
print(f"  align(b_H_eq, A_VH) = {al:.4f}")
print(f"  pi_H = {pi_H:.4f}")
print(f"  G_refined = (1-{ms_eq:.3f}) * {chi_0_static:.3f} - {C} * {al:.3f} * {pi_H:.3f} * {ms_eq:.3f} = {G_refined:+.6f}")

# Per-entry G_2 via central FD
nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
print(f"\nG_2 per entry (central FD, h=1e-5):")
for h in [1e-3, 1e-4, 1e-5, 1e-6]:
    G2 = np.full((nV, nH), float("nan"))
    for k in range(nV):
        for j in range(nH):
            A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
            A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
                q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
            except Exception:
                continue
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                continue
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
                continue
            G2[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    print(f"  h={h:.0e}: G2 = {G2.flatten().tolist()}")
    print(f"           min(G2) = {G2.min():+.6f}")

# Final verdict
print(f"\n{'=' * 60}")
print("VERDICT:")
print(f"  G_refined^(2) > 0: {G_refined > 0}  (= {G_refined:+.4f})")
print(f"  K_composite holds: {ms <= 0.85 and sol0['chi'] >= 0.40}")
print(f"  min(G_2) < 0: {G2.min() < 0}  (= {G2.min():+.4f})")
print(f"  IMPLICATION FALSIFIED: {G_refined > 0 and G2.min() < 0 and (ms <= 0.85 and sol0['chi'] >= 0.40)}")
