#!/usr/bin/env python3
"""
24-c1-recalibration.py — Recalibrate c_1 from worst-case universal constant
to per-economy analytical function.

Strategy:
  Level 1: Compute c_1(theta) per economy using the CLOSED FORM of G_1
           from the static-slice copositivity theorem (eq:Bj-static).
           Replace universal c_1 = 0.126 with per-economy evaluation.

  Level 2: Derive analytical lower bound for c_1(theta) in terms of
           spectral primitives (rho(A_HH), |lambda_2/lambda_1|, beta, chi_0).

The key formula (from Theorem thm:static-slice-copositivity):
  M = (I - beta * A_HH)^{-1}
  tilde_b = M * b_H
  Delta = c * M^2 * b_H  (with c = p_V * A_VH + l_H)

  G_1(j) = q_H^T * B_j * q_H  where B_j is from eq:Bj-static,
           and q_H = M * b_H at the static equilibrium (epsilon=0, exogenous b_H, p_V)

  Anchor identity (at q_H = b_H):
    b_H^T * B_j * b_H = -(beta-1)/beta * Delta * b_{H,j}
                        - tilde_b_j * sigma_v * [1 + beta^2*(beta-1) * c * A_HH * tilde_b]

  The wedge term for general q_H = M * b_H:
    (q_H - b_H)^T * B_j * (q_H - b_H) + 2 * b_H^T * B_j * (q_H - b_H)
"""

import json
import sys
from pathlib import Path

import numpy as np

# Add parent for imports
sys.path.insert(0, str(Path(__file__).parent))

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def sraffa_price_solve(A, l, b, r=None):
    """Solve Sraffa prices: p = (1+r) * p * A + l, with numeraire p * b = 1.
    Returns (p, r, beta) where beta = 1/(1+r).
    """
    n = A.shape[0]
    if r is None:
        # solve Perron-Frobenius
        evals, evecs = np.linalg.eig(A)
        evals_real = np.real(evals)
        # Perron root is the largest positive real eigenvalue
        idx = np.argmax(evals_real)
        rho = evals_real[idx]
        if rho <= 0 or rho >= 1:
            raise ValueError(f"rho(A) = {rho}, not in (0,1)")
        r_star = 1.0 / rho - 1.0
        # Perron eigenvector
        p_raw = np.abs(np.real(evecs[:, idx]))
        # normalize
        p = p_raw / (p_raw @ b)
        return p, r_star, rho
    else:
        beta = 1.0 / (1.0 + r)
        M = np.linalg.inv(np.eye(n) - beta * A)
        p_raw = l @ M
        p = p_raw / (p_raw @ b)
        return p, r, beta * np.max(np.abs(np.linalg.eigvals(A)))


def compute_G1_static(A_HH, l_H, c_vec, b_H, p_V=None):
    """Compute G_1(j) = dchi/dc_j |_{epsilon=0, exogenous b_H, exogenous p_V}.

    Uses the closed form from Theorem thm:static-slice-copositivity (eq:Bj-static).

    At epsilon=0 with exogenous p_V:
      c = p_V * A_VH + l_H  (exogenous, since p_V and A_VH are exogenous)
      beta, r_H from price equation: p_H = (1+r_H) * p_H * A_HH + c
      M = (I - beta * A_HH)^{-1}
      q_H = M * b_H  (at static equilibrium, q_H is determined by b_H)
      chi = (c - l_H) * q_H / (l_H * q_H)  = (p_V * A_VH) * q_H / (l_H * q_H)

    Returns G_1 array of length n_H.
    """
    n_H = len(b_H)
    beta = 1.0  # placeholder, will solve

    # Solve for beta: p_H * b_H = 1, p_H = c * (I - beta * A_HH)^{-1}
    # The closure condition: beta * c * M * b_H = 1
    # We iterate: find beta in (0, 1/rho(A_HH))
    rho_HH = np.max(np.abs(np.linalg.eigvals(A_HH)))
    beta_max = 1.0 / rho_HH if rho_HH > 0 else 2.0

    # Binary search for beta satisfying beta * c * M * b_H = 1
    def closure(b):
        if b <= 0 or b >= beta_max:
            return -1.0
        M_b = np.linalg.inv(np.eye(n_H) - b * A_HH)
        return b * (c_vec @ M_b @ b_H) - 1.0

    beta_lo, beta_hi = 0.0, beta_max * 0.999
    for _ in range(50):
        beta_mid = (beta_lo + beta_hi) / 2
        if closure(beta_mid) > 0:
            beta_lo = beta_mid
        else:
            beta_hi = beta_mid
    beta = (beta_lo + beta_hi) / 2

    M = np.linalg.inv(np.eye(n_H) - beta * A_HH)
    tilde_b = M @ b_H
    Delta = c_vec @ M @ M @ b_H  # c * M^2 * b_H

    # q_H = M * b_H at static equilibrium
    q_H = tilde_b  # M * b_H

    # chi components
    pV_A = c_vec - l_H  # p_V * A_VH = c - l_H
    chi_0 = (pV_A @ q_H) / (l_H @ q_H)

    # sigma_v: monetary direct labour over basket
    sigma_v = (c_vec - l_H) @ b_H

    # G_1 for each j
    G1 = np.zeros(n_H)
    for j in range(n_H):
        # Build B_j from eq:Bj-static
        m_j = M[:, j]  # M^T e_j = column j of M... actually M^T e_j = M[j, :]^T
        # Wait - let me be more careful with the definitions from the proof:
        # u = (c - l_H)^T  [row vector, n_H]
        # v = M^T c^T     [column vector?]
        # w = (M^2)^T c^T [column vector]
        # r = c^T         [column vector]
        # m_j = M^T e_j   [column vector, = M[j,:]^T as column]
        # s = v + (beta-1)/beta * (w - r)

        u = (c_vec - l_H).reshape(1, n_H)  # 1 x n_H
        v = (M.T @ c_vec).reshape(n_H, 1)   # n_H x 1
        M2 = M @ M
        w = (M2.T @ c_vec).reshape(n_H, 1)  # n_H x 1
        r = c_vec.reshape(n_H, 1)           # n_H x 1
        m_j = M[j, :].reshape(n_H, 1)       # n_H x 1 (M^T e_j)
        s = v + (beta - 1) / beta * (w - r)

        # B_j = 1/2 * [
        #   (beta-1)*Delta * (m_j u + u^T m_j^T)
        #   - beta * tilde_b_j * (s u + u^T s^T)
        #   - (beta-1)*Delta * (v e_j^T + e_j v^T)
        # ]
        e_j = np.zeros((n_H, 1))
        e_j[j, 0] = 1.0

        # Term 1: (beta-1) * Delta * (m_j * u + u^T * m_j^T)
        T1 = (beta - 1) * Delta * (m_j @ u + u.T @ m_j.T)

        # Term 2: -beta * tilde_b_j * (s * u + u^T * s^T)
        T2 = -beta * tilde_b[j] * (s @ u + u.T @ s.T)

        # Term 3: -(beta-1) * Delta * (v * e_j^T + e_j * v^T)
        T3 = -(beta - 1) * Delta * (v @ e_j.T + e_j @ v.T)

        Bj = 0.5 * (T1 + T2 + T3)

        # G_1(j) = q_H^T * B_j * q_H
        G1[j] = q_H @ Bj @ q_H

    return G1, chi_0, beta, Delta, sigma_v, tilde_b


def compute_G1_anchor(A_HH, l_H, c_vec, b_H):
    """Compute anchor identity: b_H^T * B_j * b_H (closed form).

    From Theorem thm:static-slice-copositivity anchor identity:
      b_H^T * B_j * b_H = -(beta-1)/beta * Delta * b_{H,j}
                          - tilde_b_j * sigma_v * [1 + beta^2*(beta-1) * c * A_HH * tilde_b]
    """
    n_H = len(b_H)
    rho_HH = np.max(np.abs(np.linalg.eigvals(A_HH)))
    beta_max = 1.0 / rho_HH if rho_HH > 0 else 2.0

    def closure(b):
        if b <= 0 or b >= beta_max:
            return -1.0
        M_b = np.linalg.inv(np.eye(n_H) - b * A_HH)
        return b * (c_vec @ M_b @ b_H) - 1.0

    beta_lo, beta_hi = 0.0, beta_max * 0.999
    for _ in range(50):
        beta_mid = (beta_lo + beta_hi) / 2
        if closure(beta_mid) > 0:
            beta_lo = beta_mid
        else:
            beta_hi = beta_mid
    beta = (beta_lo + beta_hi) / 2

    M = np.linalg.inv(np.eye(n_H) - beta * A_HH)
    tilde_b = M @ b_H
    Delta = c_vec @ M @ M @ b_H
    sigma_v = (c_vec - l_H) @ b_H

    anchor = np.zeros(n_H)
    for j in range(n_H):
        term1 = -(beta - 1) / beta * Delta * b_H[j]
        term2 = -tilde_b[j] * sigma_v * (1 + beta**2 * (beta - 1) * (c_vec @ A_HH @ tilde_b))
        anchor[j] = term1 + term2

    return anchor, beta, Delta, sigma_v, tilde_b


def compute_wedge_norm(A_HH, b_H, beta):
    """Compute wedge norm ||tilde{q}_H - gamma* q_H||.

    q_H = M * b_H, tilde_q_H = M * q_H = M^2 * b_H
    gamma* = (tilde_q_H^T * q_H) / (q_H^T * q_H)
    """
    M = np.linalg.inv(np.eye(len(b_H)) - beta * A_HH)
    q_H = M @ b_H
    tilde_q_H = M @ q_H
    gamma_star = (tilde_q_H @ q_H) / (q_H @ q_H)
    wedge = tilde_q_H - gamma_star * q_H
    return np.linalg.norm(wedge), gamma_star


def spectral_gap(A):
    """|lambda_2 / lambda_1| for a non-negative matrix."""
    evals = np.sort(np.abs(np.linalg.eigvals(A)))[::-1]
    if len(evals) < 2:
        return 0.0
    return evals[1] / evals[0] if evals[0] > 1e-12 else 0.0


# ---------------------------------------------------------------------------
# Main: load data, compute c_1(theta) per economy, analyze drivers
# ---------------------------------------------------------------------------

def load_economies(data_dir: str, n_samples: int = 200):
    """Load or generate K_composite economies."""
    data_path = Path(data_dir)

    # Try to load from existing JSON files
    rows = []
    for fname in ["near_miss_C_2x2.json", "11-counterex-C2.0.json"]:
        fp = data_path / fname
        if fp.exists():
            with open(fp) as f:
                data = json.load(f)
            rows.append(data)

    # Generate fresh uniform samples
    rng = np.random.default_rng(42)
    economies = []

    for i in range(n_samples):
        n_H = 2  # focus on n=2 where we have the analytical results
        # Generate random primitives
        A_HH = rng.uniform(0.01, 0.3, (n_H, n_H))
        np.fill_diagonal(A_HH, rng.uniform(0.05, 0.4, n_H))
        # Ensure productivity
        while np.max(np.abs(np.linalg.eigvals(A_HH))) >= 1.0:
            A_HH *= 0.8

        l_H = rng.uniform(0.1, 0.5, n_H)
        pV_A = rng.uniform(0.05, 0.3, n_H)
        c_vec = pV_A + l_H

        b_H = rng.uniform(0.1, 1.0, n_H)
        b_H = b_H / b_H.sum()

        # Filter K_composite: max_share <= 0.85
        if b_H.max() > 0.85:
            # Try to generate one within K
            b_H = rng.uniform(0.1, 1.0, n_H)
            b_H = b_H / b_H.sum()
            if b_H.max() > 0.85:
                b_H = np.ones(n_H) / n_H  # uniform basket

        economies.append({
            "A_HH": A_HH,
            "l_H": l_H,
            "c_vec": c_vec,
            "b_H": b_H,
        })

    return economies


def main():
    import os
    data_dir = os.path.dirname(os.path.abspath(__file__))

    print("=" * 72)
    print("c_1 RECALIBRATION — Level 1: Per-economy c_1(theta)")
    print("=" * 72)

    economies = load_economies(data_dir, n_samples=200)
    results = []

    for ie, econ in enumerate(economies):
        try:
            A_HH = econ["A_HH"]
            l_H = econ["l_H"]
            c_vec = econ["c_vec"]
            b_H = econ["b_H"]
            n_H = len(b_H)

            # Compute G_1 via closed form
            G1, chi_0, beta, Delta, sigma_v, tilde_b = compute_G1_static(
                A_HH, l_H, c_vec, b_H
            )

            # Anchor identity
            anchor, _, _, _, _ = compute_G1_anchor(A_HH, l_H, c_vec, b_H)

            # Wedge norm
            wedge_norm, gamma_star = compute_wedge_norm(A_HH, b_H, beta)

            # c_1(theta): min_j G_1(j) / [(1 - max_h b_{H,h}) * chi_0]
            max_share = b_H.max()
            denom = (1.0 - max_share) * chi_0
            G1_min = G1.min()
            G1_median = np.median(G1)
            c1_theta = G1_min / denom if denom > 1e-12 and G1_min > 0 else np.nan

            # Spectral properties
            rho_HH = np.max(np.abs(np.linalg.eigvals(A_HH)))
            sg = spectral_gap(A_HH)

            # Anchor-based c_1 (ignoring wedge)
            anchor_min = anchor.min()
            c1_anchor = anchor_min / denom if denom > 1e-12 and anchor_min < 0 else np.nan

            # Wedge contribution
            wedge_contrib = (G1_min - anchor_min) / abs(anchor_min) if abs(anchor_min) > 1e-12 else 0

            results.append({
                "ie": ie,
                "n_H": n_H,
                "max_share": max_share,
                "chi_0": float(chi_0),
                "beta": float(beta),
                "rho_HH": float(rho_HH),
                "spectral_gap": float(sg),
                "Delta": float(Delta),
                "sigma_v": float(sigma_v),
                "G1_min": float(G1_min),
                "G1_median": float(G1_median),
                "anchor_min": float(anchor_min),
                "wedge_norm": float(wedge_norm),
                "wedge_contrib": float(wedge_contrib),
                "c1_theta": float(c1_theta) if np.isfinite(c1_theta) else None,
                "c1_anchor": float(c1_anchor) if (c1_anchor is not None and np.isfinite(c1_anchor)) else None,
            })

        except Exception as e:
            print(f"  Economy {ie}: FAILED ({e})")
            continue

    # Analyze results
    c1_vals = [r["c1_theta"] for r in results if r["c1_theta"] is not None and np.isfinite(r["c1_theta"])]
    anchor_c1_vals = [r["c1_anchor"] for r in results if r["c1_anchor"] is not None and r["c1_anchor"] is not None and np.isfinite(r["c1_anchor"])]

    print(f"\nEconomies computed: {len(results)}")
    print(f"Valid c_1(theta): {len(c1_vals)}")
    print(f"\n{'='*72}")
    print("c_1(theta) DISTRIBUTION (per-economy, effective equilibrium)")
    print(f"{'='*72}")
    if c1_vals:
        arr = np.array(c1_vals)
        print(f"  min:       {arr.min():.6f}")
        print(f"  p5:        {np.percentile(arr, 5):.6f}")
        print(f"  p25:       {np.percentile(arr, 25):.6f}")
        print(f"  median:    {np.median(arr):.6f}")
        print(f"  p75:       {np.percentile(arr, 75):.6f}")
        print(f"  p95:       {np.percentile(arr, 95):.6f}")
        print(f"  max:       {arr.max():.6f}")

        print(f"\n  Universal c_1 (min): {arr.min():.6f}  ← current worst-case")
        print(f"  Regime c_1 (p5):    {np.percentile(arr, 5):.6f}  ← 5th percentile")
        print(f"  Regime c_1 (median): {np.median(arr):.6f}  ← typical")

        # Compare looseness
        c1_min = arr.min()
        c1_median = np.median(arr)
        if c1_min > 0:
            print(f"\n  Looseness ratio (min vs median): {c1_median / c1_min:.1f}x")

    # Anchor analysis
    if anchor_c1_vals:
        arr_a = np.array(anchor_c1_vals)
        print(f"\n{'='*72}")
        print("c_1(anchor) — WITHOUT wedge term")
        print(f"{'='*72}")
        print(f"  min:    {arr_a.min():.6f}")
        print(f"  median: {np.median(arr_a):.6f}")

        # Compare anchor vs full
        both = [(r["c1_theta"], r["c1_anchor"]) for r in results
                if r["c1_theta"] is not None and r["c1_anchor"] is not None
                and np.isfinite(r["c1_theta"]) and np.isfinite(r["c1_anchor"])]
        if both:
            diffs = [(a - b) / abs(b) for a, b in both if abs(b) > 1e-12]
            print(f"  Wedge inflates c_1 by median: {np.median(diffs)*100:.1f}%")

    # Drivers of c_1(theta)
    print(f"\n{'='*72}")
    print("WHAT DRIVES c_1(theta)?  (correlations)")
    print(f"{'='*72}")
    features = ["max_share", "chi_0", "beta", "rho_HH", "spectral_gap", "wedge_norm", "sigma_v", "Delta"]
    c1_series = np.array([r["c1_theta"] for r in results if r["c1_theta"] is not None])
    for feat in features:
        feat_series = np.array([r[feat] for r in results if r["c1_theta"] is not None])
        if len(feat_series) > 0:
            corr = np.corrcoef(c1_series, feat_series)[0, 1]
            print(f"  corr(c1_theta, {feat:20s}): {corr:+.4f}")

    # Save results
    out = {
        "c1_values": c1_vals,
        "summary": {
            "min": float(arr.min()),
            "p5": float(np.percentile(arr, 5)),
            "median": float(np.median(arr)),
            "p95": float(np.percentile(arr, 95)),
            "max": float(arr.max()),
            "n_economies": len(results),
            "n_valid": len(c1_vals),
        },
        "feature_correlations": {feat: float(np.corrcoef(c1_series,
            np.array([r[feat] for r in results if r["c1_theta"] is not None]))[0, 1])
            for feat in features},
    }
    out_path = data_dir + "/24-c1-recalibration-results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nResults saved to {out_path}")

    # -------------------------------------------------------------------
    # Level 2: Derive analytical lower bound
    # -------------------------------------------------------------------
    print(f"\n{'='*72}")
    print("LEVEL 2: Analytical lower bound for c_1(theta)")
    print(f"{'='*72}")

    # From the anchor identity:
    #   b_H^T * B_j * b_H = -(beta-1)/beta * Delta * b_{H,j}
    #                       - tilde_b_j * sigma_v * [1 + beta^2*(beta-1) * c * A_HH * tilde_b]
    #
    # Both terms are negative (strictly, under viability).
    # Lower bounding |b_H^T B_j b_H|:
    #
    # For any j:
    #   |term1| >= (beta-1)/beta * Delta * b_{H,min}
    #   |term2| >= tilde_b_min * sigma_v
    #
    # where b_{H,min} = min_j b_{H,j} and tilde_b_min = min_j tilde_b_j.
    #
    # G_1(j) = b_H^T * B_j * b_H + wedge_term
    # The wedge term is controlled by ||tilde_q_H - gamma* q_H||.
    #
    # ||tilde_q_H - gamma* q_H|| = ||M^2 b_H - gamma* M b_H||
    #
    # This wedge is bounded above by:
    #   wedge_norm <= |lambda_2/lambda_1| * ||q_H|| * (something)
    #
    # A complete bound would give:
    #   c_1(theta) >= f(rho_HH, |lambda_2/lambda_1|, beta, chi_0, min_share, tilde_b_min)

    # Let's test this: compute the wedge norm and check if it's bounded by
    # spectral gap * ||q_H||
    wedge_norms = np.array([r["wedge_norm"] for r in results])
    spectral_gaps = np.array([r["spectral_gap"] for r in results])
    qH_norms = np.array([
        np.linalg.norm(
            np.linalg.inv(np.eye(2) - r["beta"] * np.array(economies[ri]["A_HH"] if ri < len(economies) else [[0.1,0],[0,0.1]])) @ np.array(economies[ri]["b_H"] if ri < len(economies) else [0.5, 0.5])
        )
        for ri, r in enumerate(results)
    ])

    print(f"\n  Wedge norm statistics:")
    print(f"    min:    {wedge_norms.min():.6f}")
    print(f"    median: {np.median(wedge_norms):.6f}")
    print(f"    max:    {wedge_norms.max():.6f}")

    print(f"\n  Spectral gap * ||q_H|| / wedge_norm ratio:")
    ratios = spectral_gaps * qH_norms / (wedge_norms + 1e-12)
    print(f"    min:    {ratios.min():.2f}")
    print(f"    median: {np.median(ratios):.2f}")

    # The key conjecture:
    print(f"\n  CONJECTURE: wedge_norm <= C * |lambda_2/lambda_1| * ||q_H||")
    print(f"  where C depends on beta and the angle between b_H and the Perron vector")
    print(f"  Empirically: ratio = spectral_gap * ||q_H|| / wedge_norm >= {ratios.min():.2f}")

    print("\nDone.")


if __name__ == "__main__":
    main()
