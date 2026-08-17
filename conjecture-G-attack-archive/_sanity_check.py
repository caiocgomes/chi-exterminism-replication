"""Sanity check: Numerical N_j vs analytical N_j after fix.

Verifications:
1. At q_H = kappa b_H (proportional), N_j > 0 must hold for all j.
2. Numerical d chi/d c_j (perturb p_V or l_H) should agree with N_j/(Sigma_V+Sigma_H)^2
   to 3-4 digits.
3. Recompute contraex N_min with fixed formula.
"""
from __future__ import annotations

import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV_DIR = ROOT / "adversarial-search"
sys.path.insert(0, str(ADV_DIR))
sys.path.insert(0, str(HERE))

from adversarial_search import Economy, solve_full
import json

# ---- 1) Carrega contraexemplo ----
with (ADV_DIR / "near_miss_C_2x2.json").open() as f:
    d = json.load(f)
econ = Economy(
    A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
    A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
    tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
    b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
    alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
    q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
)
eta_c = float(d["eta"]); eps_c = float(d["eps"]); pi_c = float(d["pi_H_decoded"])
sol = solve_full(econ, eta=eta_c, eps=eps_c, pi_H=pi_c)
print(f"[sanity] Contraex sol: chi={sol['chi']:.6f} Sigma_V={sol['Sigma_V']:.6f} Sigma_H={sol['Sigma_H']:.6f} r_H={sol['r_H']:.6f}")


def compute_N_analytical(econ, sol):
    """Versao corrigida com partial_beta_tilde_q = Minv A_HH tilde_q."""
    A_HH = econ.A_HH; b_H = econ.b_min; q_H = econ.q_H; l_H = econ.l_H
    n_H = A_HH.shape[0]
    p_V = sol["p_V"]; r_H = sol["r_H"]
    Sigma_V = float(sol["Sigma_V"]); Sigma_H = float(sol["Sigma_H"])
    beta = 1.0 + r_H
    c = p_V @ econ.A_VH + l_H
    M = np.eye(n_H) - beta * A_HH
    Minv = np.linalg.inv(M)
    tilde_b = Minv @ b_H
    tilde_q = Minv @ q_H
    D = float(c @ (Minv @ tilde_b))
    partial_beta_j = -beta * tilde_b / D
    # FIXED
    partial_beta_tilde_q = Minv @ (A_HH @ tilde_q)
    c_tilde_q = float(c @ tilde_q)
    c_partial_beta_tilde_q = float(c @ partial_beta_tilde_q)
    direct_dSH = (beta - 1.0) * tilde_q
    indirect_factor = c_tilde_q + (beta - 1.0) * c_partial_beta_tilde_q
    indirect_dSH = indirect_factor * partial_beta_j
    dSH_dc = direct_dSH + indirect_dSH
    dSV_dc = q_H.copy()
    N = dSV_dc * Sigma_H - Sigma_V * dSH_dc
    return N, beta, c, tilde_b, tilde_q, partial_beta_j


N, beta, c, tilde_b, tilde_q, partial_beta_j = compute_N_analytical(econ, sol)
print(f"[sanity] CONTRAEX (FIXED formula): N = {N}")
print(f"[sanity] CONTRAEX: N_min = {N.min():.6f}, all_positive = {(N>0).all()}")


# ---- 2) Verificacao numerica: perturbar c via l_H (l_H entra direto em c) ----
# c = p_V A_VH + l_H. Para variar c_j, perturbamos l_H[j] em h.
# Cuidado: l_H entra em solve_full diretamente.
print("\n[sanity-2] Comparando d chi / d c_j numerico vs N_j/(SV+SH)^2 analitico")
denom2 = (sol["Sigma_V"] + sol["Sigma_H"]) ** 2
dchi_analytical = N / denom2
print(f"  d chi / d c_j analitico: {dchi_analytical}")

h = 1e-5
for j in range(econ.A_HH.shape[0]):
    l_H_p = econ.l_H.copy(); l_H_p[j] += h
    l_H_m = econ.l_H.copy(); l_H_m[j] -= h
    econ_p = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=l_H_p, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
        lambda_V=econ.lambda_V,
    )
    econ_m = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=l_H_m, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
        lambda_V=econ.lambda_V,
    )
    sol_p = solve_full(econ_p, eta=eta_c, eps=eps_c, pi_H=pi_c)
    sol_m = solve_full(econ_m, eta=eta_c, eps=eps_c, pi_H=pi_c)
    if sol_p is None or sol_m is None:
        print(f"  j={j}: solver fail (sol_p={sol_p is not None}, sol_m={sol_m is not None})")
        continue
    dchi_num = (sol_p["chi"] - sol_m["chi"]) / (2 * h)
    print(f"  j={j}: numerico={dchi_num:+.6e} analitico={dchi_analytical[j]:+.6e} "
          f"ratio={dchi_num/dchi_analytical[j]:.4f}" if abs(dchi_analytical[j]) > 1e-15
          else f"  j={j}: numerico={dchi_num:+.6e} analitico={dchi_analytical[j]:+.6e}")


# ---- 3) Caso proporcional puro: q_H = kappa b_H ----
print("\n[sanity-3] q_H proporcional: q_H = kappa b_H")
b_H = econ.b_min
kappa_test = 1.5  # arbitrario
q_prop = kappa_test * b_H
econ_prop = Economy(
    A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
    tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
    l_H=econ.l_H, b_min=b_H, eta_compose=econ.eta_compose,
    alpha_H=econ.alpha_H, q_H=q_prop,
    q_V=np.linalg.solve(np.eye(econ.A_VV.shape[0]) - econ.A_VV, econ.A_VH @ q_prop),
    lambda_V=econ.lambda_V,
)
sol_prop = solve_full(econ_prop, eta=eta_c, eps=eps_c, pi_H=pi_c)
if sol_prop is None:
    print("  solver failed em q_H proporcional. Procurando outra economia...")
    # Tenta com economia random — primeira do CSV in_K
    pass
else:
    N_prop, _, _, _, _, _ = compute_N_analytical(econ_prop, sol_prop)
    print(f"  N_prop = {N_prop}")
    print(f"  N_prop_min = {N_prop.min():.6f}, all_positive = {(N_prop>0).all()}")
    if not (N_prop > 0).all():
        print("  *** FALHA: q_H proporcional deveria ter N>0 (Theorem chi-vector-prop) ***")
    else:
        print("  OK: Theorem chi-vector-prop verificado numericamente")
