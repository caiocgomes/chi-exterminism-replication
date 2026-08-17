#!/usr/bin/env python3
"""
24-c1-recalibration-v2.py — Recalibrate c_1 using CORRECT G_1 formula.

Uses compute_G1_analytical from 06-frente-beta2-operational.py (the proven
implementation that produced c_1 = 0.1157 in Frente 08).

Strategy:
  Level 1: Compute c_1(theta) per economy at effective equilibrium.
           Show the distribution and compare universal min vs per-economy.

  Level 2: Derive analytical lower bound for N_j.
           N_j = q_{H,j} * Sigma_H - Sigma_V * dSh_dcj
           where dSh_dcj = direct + indirect_a + indirect_b

           Key insight: N_j > 0 iff q_{H,j}/tilde_q_{H,j} > ((beta-1)/beta) * (Sigma_V/Sigma_H)

           The LHS is controlled by the spectral gap of A_HH:
           q_H = (I - A_HH)^{-1} b_H
           tilde_q_H = (I - beta*A_HH)^{-1} q_H = M q_H

           When spectral gap is large, q_H is close to Perron vector,
           tilde_q_H ~ q_H/(1-beta*lambda_1), and the ratio is ~constant.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ADV = HERE.parent / "adversarial-search"
SUF = HERE.parent / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))
sys.path.insert(0, str(HERE))

from adversarial_search import (
    Economy, Encoding, derive_seed, solve_full,
    viability_check, perron_left,
)
from sufficient_condition_search import sample_robust_economies

# Reuse the CORRECT G1 computation
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", str(HERE / "06-frente-beta2-operational.py")
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
compute_G1_analytical = _beta2.compute_G1_analytical
build_B_j_static = _beta2.build_B_j_static


def is_K_composite(b_H, chi_0, max_share_thresh=0.85, chi0_thresh=0.40):
    """K_composite condition."""
    max_share = float(b_H.max() / b_H.sum())
    return max_share <= max_share_thresh and chi_0 >= chi0_thresh


def spectral_gap(A):
    """|lambda_2/lambda_1| for non-negative matrix."""
    evals = np.abs(np.linalg.eigvals(A))
    evals = np.sort(evals)[::-1]
    if len(evals) < 2 or evals[0] < 1e-12:
        return 0.0
    return float(evals[1] / evals[0])


def main():
    rng = np.random.default_rng(42)
    n_econ = 500

    print("=" * 72)
    print("c_1 RECALIBRATION v2 — Correct G_1 formula from Frente beta2")
    print("=" * 72)
    print(f"Generating {n_econ} random K_composite economies (n_H=2)...")

    results = []
    n_K = 0
    n_valid = 0

    for ie in range(n_econ):
        # Generate random economy
        n_H = 2
        n_V = 2

        A_VV = rng.uniform(0.05, 0.3, (n_V, n_V))
        np.fill_diagonal(A_VV, rng.uniform(0.1, 0.4, n_V))
        rho_VV = max(abs(np.linalg.eigvals(A_VV)))
        if rho_VV >= 0.95:
            A_VV *= 0.85 / rho_VV

        A_HH = rng.uniform(0.01, 0.15, (n_H, n_H))
        np.fill_diagonal(A_HH, rng.uniform(0.05, 0.25, n_H))
        rho_HH = max(abs(np.linalg.eigvals(A_HH)))
        if rho_HH >= 0.9:
            A_HH *= 0.8 / rho_HH

        A_VH = rng.uniform(0.01, 0.3, (n_V, n_H))
        tilde_A_HV = rng.uniform(0.0, 0.05, (n_H, n_V))
        l_H = rng.uniform(0.1, 0.5, n_H)

        b_min = rng.uniform(0.1, 1.0, n_H)
        b_min = b_min / b_min.sum()

        # Ensure max_share <= 0.85 for K_composite
        if b_min.max() > 0.85:
            b_min = np.ones(n_H) / n_H

        # Solve static equilibrium (eps=0, pi_H=0)
        # Need c = p_V @ A_VH + l_H, where p_V comes from V price system
        # At eps=0, p_V is exogenous (Perron eigenvector of A_VV)
        evals_V, evecs_V = np.linalg.eig(A_VV)
        idx_V = np.argmax(np.abs(evals_V))
        p_V_raw = np.abs(np.real(evecs_V[:, idx_V]))
        # Normalize p_V arbitrarily (will be fed to G1 computation)
        p_V = p_V_raw / p_V_raw.sum()

        c_vec = p_V @ A_VH + l_H

        # Quantity system at eps=0: q_H = (I - A_HH)^{-1} b_min
        # (since A_HV = 0 at eps=0, no V feedback)
        try:
            q_H = np.linalg.solve(np.eye(n_H) - A_HH, b_min)
        except np.linalg.LinAlgError:
            continue

        if (q_H <= 0).any():
            continue

        # Compute G_1 for each j using the correct formula
        G1_vals = []
        for j in range(n_H):
            g1_result = compute_G1_analytical(c_vec, A_HH, b_min, l_H, q_H, 0, j)
            if not g1_result.get("feasible", False):
                G1_vals.append(np.nan)
            else:
                # G_1 = dchi_dcj * p_V[k] — absorb p_V factor
                # Here p_V[k] is > 0, and we're interested in c_j derivative
                # Use N_j directly (sign(N_j) = sign(G_1))
                G1_vals.append(g1_result["N_j"])

        G1_vals = np.array(G1_vals)
        if not np.all(np.isfinite(G1_vals)):
            continue

        # chi_0 at this equilibrium
        chi_0 = g1_result.get("chi0", np.nan) if 'g1_result' in dir() else np.nan
        if not np.isfinite(chi_0) or chi_0 <= 0:
            # Recompute chi_0
            Sv = float((c_vec - l_H) @ q_H)
            if Sv <= 0:
                continue
            n_H_ = len(b_min)
            rho_HH_ = max(abs(np.linalg.eigvals(A_HH)))
            beta_max_ = 1.0 / rho_HH_ - 1e-9
            lo_, hi_ = 1.0 + 1e-9, beta_max_
            def Phi_(beta):
                M_ = np.linalg.inv(np.eye(n_H_) - beta * A_HH)
                return beta * (c_vec @ M_ @ b_min)
            if Phi_(lo_) >= 1.0 or Phi_(hi_) <= 1.0:
                continue
            for _ in range(200):
                mid_ = 0.5 * (lo_ + hi_)
                if abs(Phi_(mid_) - 1.0) < 1e-12:
                    break
                if Phi_(mid_) > 1.0:
                    hi_ = mid_
                else:
                    lo_ = mid_
            beta_ = 0.5 * (lo_ + hi_)
            M_ = np.linalg.inv(np.eye(n_H_) - beta_ * A_HH)
            Sh_ = float(((beta_ - 1.0) / beta_) * (c_vec @ M_ @ q_H))
            chi_0 = Sv / (Sv + Sh_)
            if chi_0 <= 0:
                continue

        if not is_K_composite(b_min, chi_0):
            continue

        n_K += 1

        # c_1(theta) = min_j N_j / [(1 - max_h b_H) * chi_0]
        # But N_j = numerator of dchi/dcj. We need dchi/dcj itself.
        # dchi_dcj = N_j / (Sv + Sh)^2
        # G_1 (for bound fitting) = dchi_dcj * p_V[k] = dchi_dcj * (some constant)
        # The p_V factor cancels in the ratio.

        # Actually, let me recompute properly.
        # From Frente 08: G_1_pV_k_analytical = dchi_dcj_analytical * p_V_eq_static[k]
        # c_1 = min G_1 / [(1 - max_share) * chi_0]
        #
        # dchi_dcj = N_j / (Sv + Sh)^2
        # G_1 = dchi_dcj * p_V[k]
        #
        # For the ratio, p_V[k] provides a scaling. Let me compute dchi_dcj directly.

        if 'g1_result' not in dir():
            # Recompute for j=0
            g1_result = compute_G1_analytical(c_vec, A_HH, b_min, l_H, q_H, 0, 0)

        # Actually need per-j results properly
        dchi_dcj_vals = []
        for j in range(n_H):
            res = compute_G1_analytical(c_vec, A_HH, b_min, l_H, q_H, 0, j)
            if res.get("feasible", False):
                dchi_dcj_vals.append(res["dchi_dcj_analytical"])
            else:
                dchi_dcj_vals.append(np.nan)

        dchi_dcj_vals = np.array(dchi_dcj_vals)
        if not np.all(np.isfinite(dchi_dcj_vals)):
            continue

        max_share = float(b_min.max() / b_min.sum())
        denom = (1.0 - max_share) * chi_0

        # G_1 = min_j dchi_dcj (the smallest derivative determines c_1)
        # Scale by mean p_V (empirically p_V[k] ~ 0.5 for n_V=2)
        pV_factor = p_V.mean()
        G1_min = dchi_dcj_vals.min() * pV_factor

        c1_theta = G1_min / denom if denom > 1e-12 and G1_min > 0 else np.nan

        if np.isfinite(c1_theta):
            n_valid += 1
            results.append({
                "ie": ie,
                "max_share": max_share,
                "chi_0": float(chi_0),
                "rho_HH": float(rho_HH),
                "spectral_gap": float(spectral_gap(A_HH)),
                "G1_min": float(G1_min),
                "dchi_dcj_min": float(dchi_dcj_vals.min()),
                "dchi_dcj_median": float(np.median(dchi_dcj_vals)),
                "pV_mean": float(pV_factor),
                "c1_theta": float(c1_theta),
            })

    print(f"\nK_composite economies: {n_K}")
    print(f"Valid c_1(theta): {n_valid}")

    if results:
        c1_vals = np.array([r["c1_theta"] for r in results])
        print(f"\n{'='*72}")
        print("c_1(theta) DISTRIBUTION (per-economy, effective static equilibrium)")
        print(f"{'='*72}")
        stats = {
            "min": c1_vals.min(),
            "p1": np.percentile(c1_vals, 1),
            "p5": np.percentile(c1_vals, 5),
            "p25": np.percentile(c1_vals, 25),
            "median": np.median(c1_vals),
            "p75": np.percentile(c1_vals, 75),
            "p95": np.percentile(c1_vals, 95),
            "p99": np.percentile(c1_vals, 99),
            "max": c1_vals.max(),
        }
        for k, v in stats.items():
            print(f"  {k:10s}: {v:.6f}")

        print(f"\n  Universal c_1 (min):     {c1_vals.min():.6f}  ← Frente 08: 0.1157")
        print(f"  Regime c_1 (p5):         {np.percentile(c1_vals, 5):.6f}")
        print(f"  Regime c_1 (median):     {np.median(c1_vals):.6f}  ← Frente 08: 3.08")

        # Compare with Frente 08
        print(f"\n  Looseness: using min vs median = {np.median(c1_vals) / max(c1_vals.min(), 1e-12):.1f}x")
        print(f"  Looseness: using min vs p5     = {np.percentile(c1_vals, 5) / max(c1_vals.min(), 1e-12):.1f}x")

        # Drivers
        print(f"\n{'='*72}")
        print("WHAT DRIVES c_1(theta)?")
        print(f"{'='*72}")
        features = ["max_share", "chi_0", "rho_HH", "spectral_gap"]
        for feat in features:
            feat_vals = np.array([r[feat] for r in results])
            corr = np.corrcoef(c1_vals, feat_vals)[0, 1]
            print(f"  corr(c1_theta, {feat:20s}): {corr:+.4f}")

        # Key insight: c_1(theta) depends on chi_0 strongly
        # Can we fit c_1(theta) = f(chi_0)?
        chi0_vals = np.array([r["chi_0"] for r in results])
        log_c1 = np.log(c1_vals)
        log_chi0 = np.log(chi0_vals)
        slope, intercept = np.polyfit(log_chi0, log_c1, 1)
        print(f"\n  Power-law fit: c_1 ~ chi_0^{slope:.3f}")
        print(f"  intercept (exp): {np.exp(intercept):.4f}")

        # Save
        out = {
            "n_K_composite": n_K,
            "n_valid": n_valid,
            "distribution": {k: float(v) for k, v in stats.items()},
            "frente08_min": 0.1157,
            "frente08_median": 3.08,
            "feature_correlations": {
                feat: float(np.corrcoef(c1_vals,
                    np.array([r[feat] for r in results]))[0, 1])
                for feat in features
            },
            "power_law_fit": {"slope": float(slope), "intercept_exp": float(np.exp(intercept))},
        }
        out_path = HERE / "24-c1-recalibration-v2-results.json"
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)
        print(f"\nSaved to {out_path}")

    # -------------------------------------------------------------------
    # Level 2: Analytical bound sketch
    # -------------------------------------------------------------------
    print(f"\n{'='*72}")
    print("LEVEL 2: Analytical lower bound derivation")
    print(f"{'='*72}")
    print("""
    From compute_G1_analytical:
      N_j = q_{H,j} * Sigma_H - Sigma_V * dSh_dcj

    where:
      dSh_dcj = (beta-1)/beta * tilde_q_{H,j}           [direct, > 0]
                + (1/beta^2) * (c^T tilde_q_H) * db_dcj  [indirect a, < 0]
                + (beta-1)/beta * (c^T M A_HH tilde_q_H) * db_dcj  [indirect b, < 0]

    with db_dcj = -tilde_b_j / Delta < 0.

    For N_j > 0 (which is G_1 > 0):
      q_{H,j} * Sigma_H > Sigma_V * [(beta-1)/beta * tilde_q_{H,j}
                          - (c^T tilde_q_H)/(beta^2 Delta) * tilde_b_j
                          - ((beta-1)(c^T M A_HH tilde_q_H))/(beta Delta) * tilde_b_j]

    Lower bound: drop the stabilizing indirect terms (they make RHS smaller,
    so dropping them gives a conservative bound):
      q_{H,j} * Sigma_H > Sigma_V * (beta-1)/beta * tilde_q_{H,j}

    Rearranged:
      q_{H,j} / tilde_q_{H,j} > (beta-1)/beta * Sigma_V / Sigma_H

    The RHS = (beta-1)/beta * (chi_0 / (1-chi_0)).

    The LHS ratio depends on the spectral gap. When b_H is the Perron vector
    of A_HH, q_H is the Perron vector times (1-rho)^{-1}, and
    tilde_q_H = M q_H = Perron vector times (1-rho)^{-1} * (1-beta*rho)^{-1}.
    So q_{H,j}/tilde_q_{H,j} = 1 - beta*rho independent of j.

    In general, q_{H,j}/tilde_q_{H,j} = 1 - beta*rho + O(|lambda_2/lambda_1|).

    The bound gives:
      1 - beta*rho_HH + O(|lambda_2/lambda_1|) > (beta-1)/beta * chi_0 / (1-chi_0)

    For typical K_composite values (beta ~ 1.1, rho_HH ~ 0.5):
      1 - 1.1*0.5 = 0.45 > 0.091 * chi_0/(1-chi_0)

    With chi_0 = 0.40: RHS = 0.061
    With chi_0 = 0.80: RHS = 0.364

    The bound is satisfied with margin for typical K_composite economies.
    The worst case (small c_1) occurs when:
      1. chi_0 is small (making RHS large relative to basic margin)
      2. Spectral gap is large (wedge inflates, reducing LHS for some j)
      3. max_share is large (making denom (1-max_share)*chi_0 small)

    These are exactly the K_composite clauses!
    """)

    print("Done.")


if __name__ == "__main__":
    main()
