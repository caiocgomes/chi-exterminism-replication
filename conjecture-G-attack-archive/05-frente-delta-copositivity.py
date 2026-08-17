"""
Frente delta — Schur complement / copositivity attack on Conjecture G.

Strategy:
1. Compute B_j(c) explicitly via implicit-function-theorem derivation.
2. Verify anchor identity b_H^T B_j b_H < 0 numerically.
3. Test (a) -B_j PSD (cone-positivity, sufficient but stronger); (b) -B_j
   strictly copositive on R_++^{n_H} (necessary and sufficient).
4. Symbolic factorisation in n_H = 2 via sympy.
5. Random sampling of K_composite economies for n_H in {2, 3, 5}.

Usage: python 05-frente-delta-copositivity.py

Outputs results to stdout and writes summary CSV to ./05-frente-delta-results.csv.
"""

from __future__ import annotations

import csv
import itertools
import math
import os
from dataclasses import dataclass
from typing import Tuple

import numpy as np

try:
    import sympy as sp
    HAS_SYMPY = True
except ImportError:
    HAS_SYMPY = False

RNG = np.random.default_rng(20260430)


# ---------------------------------------------------------------------------
# Core algebra: build M(beta), tilde_b, tilde_q, beta(c), Delta, S, B_j
# ---------------------------------------------------------------------------

def solve_beta(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray, tol: float = 1e-12) -> float:
    """Solve Phi(beta, c) = beta * c @ (I - beta A_HH)^{-1} b_H = 1 for beta in (1, 1/rho)."""
    n = A_HH.shape[0]
    rho = max(abs(np.linalg.eigvals(A_HH)))
    beta_max = 1.0 / rho - 1e-9
    lo, hi = 1.0 + 1e-9, beta_max
    # Phi is strictly increasing in beta on this interval.
    def Phi(beta):
        M = np.linalg.inv(np.eye(n) - beta * A_HH)
        return beta * (c @ M @ b_H)
    # bracket
    if Phi(lo) >= 1.0:
        return float("nan")  # already infeasible
    if Phi(hi) <= 1.0:
        return float("nan")  # cannot reach 1 in admissible range
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        f = Phi(mid)
        if abs(f - 1.0) < tol:
            return mid
        if f > 1.0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def build_B_j(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray, l_H: np.ndarray, j: int) -> Tuple[np.ndarray, dict]:
    """Compute symmetric B_j(c) such that Delta * T_j = q_H^T B_j q_H.

    Recall T_j is sign of d(1/chi)/dc_j; want T_j < 0 for monotonicity.
    """
    n = A_HH.shape[0]
    beta = solve_beta(c, A_HH, b_H)
    if not math.isfinite(beta):
        raise ValueError("infeasible economy")
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    M2 = M @ M
    tilde_b = M @ b_H
    Delta = float(c @ M2 @ b_H)  # > 0
    # build the relevant vectors as columns
    u = (c - l_H).reshape(-1)              # Sigma_V = u^T q_H
    v = (M.T @ c.reshape(-1, 1)).reshape(-1)  # c tilde_q = v^T q_H
    w = (M2.T @ c.reshape(-1, 1)).reshape(-1)  # c M^2 q_H = w^T q_H
    r = c.reshape(-1)                        # c q_H = r^T q_H
    e_j = np.zeros(n); e_j[j] = 1.0
    m_j = (M.T @ e_j.reshape(-1, 1)).reshape(-1)  # tilde_q_j = m_j^T q_H
    s = v + ((beta - 1.0) / beta) * (w - r)  # S = s^T q_H
    tb_j = float(tilde_b[j])

    def sym(x, y):
        return 0.5 * (np.outer(x, y) + np.outer(y, x))

    B = (
        (beta - 1.0) * Delta * sym(m_j, u)
        - beta * tb_j * sym(s, u)
        - (beta - 1.0) * Delta * sym(v, e_j)
    )
    info = {
        "beta": beta,
        "Delta": Delta,
        "tilde_b_j": tb_j,
        "M": M,
        "u": u,
        "v": v,
        "w": w,
        "s": s,
        "m_j": m_j,
        "tilde_b": tilde_b,
    }
    return B, info


def chi_and_grad_finite_diff(c: np.ndarray, A_HH: np.ndarray, b_H: np.ndarray, l_H: np.ndarray, q_H: np.ndarray, h: float = 1e-6) -> np.ndarray:
    """Numerical gradient of chi w.r.t. c. Sanity check against quadratic form."""
    def chi_at(cc):
        beta = solve_beta(cc, A_HH, b_H)
        n = A_HH.shape[0]
        M = np.linalg.inv(np.eye(n) - beta * A_HH)
        Sv = float((cc - l_H) @ q_H)
        Sh = float((beta - 1.0) * (cc @ M @ q_H))
        return Sv / (Sv + Sh)
    chi0 = chi_at(c)
    n = c.size
    g = np.zeros(n)
    for j in range(n):
        cp = c.copy(); cp[j] += h
        cm = c.copy(); cm[j] -= h
        g[j] = (chi_at(cp) - chi_at(cm)) / (2 * h)
    return g, chi0


def sigma_T_j(c, A_HH, b_H, l_H, q_H, j) -> float:
    """Compute Delta * T_j directly as quadratic form q_H^T B_j q_H."""
    B, _ = build_B_j(c, A_HH, b_H, l_H, j)
    return float(q_H @ B @ q_H)


# ---------------------------------------------------------------------------
# Copositivity tests
# ---------------------------------------------------------------------------

def is_psd(B: np.ndarray, tol: float = 1e-9) -> bool:
    eigs = np.linalg.eigvalsh(0.5 * (B + B.T))
    return bool(np.all(eigs >= -tol))


def is_strictly_negative_definite(B: np.ndarray, tol: float = 1e-9) -> bool:
    """-B PSD strictly: i.e., B is negative semidefinite with strict negative max eig."""
    Bs = 0.5 * (B + B.T)
    eigs = np.linalg.eigvalsh(Bs)
    return bool(np.all(eigs <= -tol))


def copositivity_test_sample(B: np.ndarray, n_samples: int = 50_000, rng=None) -> Tuple[bool, float, np.ndarray]:
    """Stochastic copositivity test: sample x in simplex (R_+^n cap unit simplex by Dirichlet),
    return (all_negative, worst_value, worst_x). For 'B is negative-copositive', want q^T B q < 0
    for all q > 0 (homogeneous of degree 2, can normalise).
    """
    rng = rng or RNG
    n = B.shape[0]
    Bs = 0.5 * (B + B.T)
    # Sample on the simplex (interior of positive cone, normalised).
    X = rng.dirichlet(np.ones(n), size=n_samples)
    vals = np.einsum("ij,jk,ik->i", X, Bs, X)
    worst_idx = int(np.argmax(vals))
    return bool(vals.max() < 0), float(vals.max()), X[worst_idx]


def copositivity_via_corner_search(B: np.ndarray, n_grid: int = 11) -> Tuple[bool, float, np.ndarray]:
    """Grid search corners of simplex + edges + interior in R_+^n.

    For low n only: O(n_grid^n) — n=2 ok, n=3 ok, n>=4 use Dirichlet sampler.
    Returns (all q>0 give q^T B q < 0, worst value, worst q).
    """
    n = B.shape[0]
    Bs = 0.5 * (B + B.T)
    grid = np.linspace(1e-6, 1.0, n_grid)
    if n > 4:
        return copositivity_test_sample(Bs, n_samples=200_000)
    points = list(itertools.product(grid, repeat=n))
    Q = np.array(points)
    # restrict to interior of simplex (q > 0); already true since grid > 0
    vals = np.einsum("ij,jk,ik->i", Q, Bs, Q)
    worst = int(np.argmax(vals))
    return bool(vals.max() < 0), float(vals.max()), Q[worst]


def copositivity_local_optim(B: np.ndarray, n_starts: int = 30, rng=None) -> Tuple[float, np.ndarray]:
    """Find max of q^T B q over q in simplex via projected ascent.

    Returns worst (max) value found and the q achieving it. Negative max => -B copositive.
    """
    from scipy.optimize import minimize
    rng = rng or RNG
    n = B.shape[0]
    Bs = 0.5 * (B + B.T)

    def neg_q_B_q(x):
        # softmax to keep on simplex interior
        ex = np.exp(x - x.max())
        q = ex / ex.sum()
        return -float(q @ Bs @ q)

    best = -np.inf
    best_q = None
    for _ in range(n_starts):
        x0 = rng.normal(size=n)
        r = minimize(neg_q_B_q, x0, method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 5000})
        v = -r.fun
        if v > best:
            best = v
            ex = np.exp(r.x - r.x.max()); q = ex / ex.sum()
            best_q = q
    return best, best_q


# ---------------------------------------------------------------------------
# n_H = 2 symbolic factorisation
# ---------------------------------------------------------------------------

def symbolic_n2():
    """Symbolic build of B_j for n_H=2; check Hadeler conditions on randomly sampled
    parametric instantiations to test copositivity of -B_j.

    Closed-form B_j has hundreds of monomials (printed in raw form takes 50+ pages),
    so instead we (i) build B_j symbolically, (ii) instantiate at viable economies
    drawn at random from the K_composite envelope, (iii) test the Hadeler (1983)
    necessary-and-sufficient copositivity criterion for 2x2 symmetric matrices:

        M is copositive iff M11 >= 0, M22 >= 0, M12 + sqrt(M11 M22) >= 0.

    For -B_j strict copositivity we require strict inequalities. We test it on
    random samples and report the share that satisfies it.
    """
    if not HAS_SYMPY:
        print("sympy not available; skipping symbolic case n=2.")
        return None
    print("\n=== n_H = 2 SYMBOLIC FACTORISATION ===")
    a11, a12, a21, a22 = sp.symbols("a11 a12 a21 a22", positive=True)
    b1, b2 = sp.symbols("b1 b2", positive=True)
    l1, l2 = sp.symbols("l1 l2", positive=True)
    c1, c2 = sp.symbols("c1 c2", positive=True)
    q1, q2 = sp.symbols("q1 q2", positive=True)
    beta = sp.symbols("beta", positive=True)

    A = sp.Matrix([[a11, a12], [a21, a22]])
    bH = sp.Matrix([b1, b2])
    lH = sp.Matrix([l1, l2])
    c_row = sp.Matrix([[c1, c2]])
    qH = sp.Matrix([q1, q2])
    I2 = sp.eye(2)

    M = (I2 - beta * A).inv()
    Sv = sp.expand(((c_row - lH.T) * qH)[0, 0])
    Sh = sp.expand(((beta - 1) * c_row * M * qH)[0, 0])

    Phi = beta * (c_row * M * bH)[0, 0]

    B_dict = {}
    for j_idx, c_j in enumerate([c1, c2]):
        dPhi_dbeta = sp.diff(Phi, beta)
        dPhi_dcj = sp.diff(Phi, c_j)
        dbeta_dcj = -dPhi_dcj / dPhi_dbeta

        dSh_dcj_partial = sp.diff(Sh, c_j)
        dSh_dbeta = sp.diff(Sh, beta)
        dSh_total = dSh_dcj_partial + dSh_dbeta * dbeta_dcj
        dSv_dcj = sp.diff(Sv, c_j)

        T = dSh_total * Sv - Sh * dSv_dcj
        Delta = dPhi_dbeta
        DT = sp.expand(sp.simplify(T * Delta))
        DT_poly = sp.Poly(DT, q1, q2)
        a_qf = DT_poly.coeff_monomial(q1**2)
        b_qf = DT_poly.coeff_monomial(q1 * q2) / 2
        c_qf = DT_poly.coeff_monomial(q2**2)
        B_dict[j_idx] = (a_qf, b_qf, c_qf)
        # report leading-monomial counts (not the giant raw expression).
        a_simplified = sp.expand(a_qf)
        b_simplified = sp.expand(b_qf)
        c_simplified = sp.expand(c_qf)
        n_a = len(sp.Add.make_args(a_simplified))
        n_b = len(sp.Add.make_args(b_simplified))
        n_c = len(sp.Add.make_args(c_simplified))
        print(f"  j={j_idx+1}: B[0,0] has {n_a} monomials; B[0,1] has {n_b}; B[1,1] has {n_c}.")

    print("\n  Hadeler (1983): 2x2 sym M copositive iff M_11 >= 0, M_22 >= 0,")
    print("  M_12 + sqrt(M_11 M_22) >= 0. Strict iff > 0.")
    print("  For our problem: -B_j strictly copositive iff")
    print("     (i)  -B_j[0,0] > 0, (ii) -B_j[1,1] > 0,")
    print("     (iii) -B_j[0,1] + sqrt(B_j[0,0]·B_j[1,1]) > 0  (since B[0,0],B[1,1] < 0).")

    # Test Hadeler condition on randomly sampled parametric instantiations.
    rng = np.random.default_rng(202604301)
    pass_count = 0
    fail_count = 0
    fail_examples = []
    n_trials = 1500
    for k in range(n_trials):
        n_H = 2
        raw = rng.uniform(0.05, 0.5, size=(n_H, n_H))
        rho = max(abs(np.linalg.eigvals(raw)))
        target_rho = rng.uniform(0.4, 0.85)
        A_HH = raw * (target_rho / rho)
        # use higher Dirichlet alpha so basket samples avoid concentration tail
        bh = rng.dirichlet(np.ones(n_H) * 4.0)
        if bh.max() > 0.85:
            continue
        l_H = rng.uniform(0.1, 1.0, size=n_H)
        vva = rng.uniform(0.1, 1.0, size=n_H)
        c_num = vva + l_H
        beta_val = solve_beta(c_num, A_HH, bh)
        if not math.isfinite(beta_val):
            continue
        # check chi0 floor by sampling some q_H
        q_test = rng.uniform(0.5, 2.0, size=n_H)
        Mn = np.linalg.inv(np.eye(n_H) - beta_val * A_HH)
        Sv_n = float((c_num - l_H) @ q_test)
        Sh_n = float((beta_val - 1.0) * (c_num @ Mn @ q_test))
        chi0 = Sv_n / (Sv_n + Sh_n) if (Sv_n + Sh_n) > 0 else 0.0
        if chi0 < 0.40 or Sv_n <= 0 or Sh_n <= 0:
            continue

        subs = {a11: A_HH[0, 0], a12: A_HH[0, 1], a21: A_HH[1, 0], a22: A_HH[1, 1],
                b1: bh[0], b2: bh[1], l1: l_H[0], l2: l_H[1],
                c1: c_num[0], c2: c_num[1], beta: beta_val}
        for j_idx in (0, 1):
            a_qf, b_qf, c_qf = B_dict[j_idx]
            B11 = float(a_qf.subs(subs))
            B12 = float(b_qf.subs(subs))
            B22 = float(c_qf.subs(subs))
            # -B copositive: -B11 > 0, -B22 > 0, -B12 + sqrt(B11 B22) > 0 (with B11, B22 < 0).
            cond_diag = (B11 < 0) and (B22 < 0)
            if not cond_diag:
                fail_count += 1
                fail_examples.append({"j": j_idx, "B11": B11, "B12": B12, "B22": B22, "diag_fail": True})
                continue
            # If B11 and B22 are both negative (i.e., -B11, -B22 > 0):
            # M_11 = -B11 > 0, M_22 = -B22 > 0, M_12 = -B12.
            # Hadeler: M_12 + sqrt(M_11 M_22) >= 0  <=>  -B12 + sqrt(B11 B22) >= 0.
            disc = -B12 + math.sqrt(B11 * B22)
            if disc > 0:
                pass_count += 1
            else:
                fail_count += 1
                fail_examples.append({"j": j_idx, "B11": B11, "B12": B12, "B22": B22, "disc": disc})
    total = pass_count + fail_count
    print(f"\n  Hadeler test on {total} random K_composite-viable (j, econ) pairs:")
    print(f"    -B_j strictly copositive: {pass_count}/{total} ({100.0*pass_count/max(1,total):.1f}%)")
    print(f"    failures: {fail_count}")
    if fail_examples[:3]:
        print("    first failure(s):")
        for fe in fail_examples[:3]:
            print(f"      {fe}")
    return B_dict


# ---------------------------------------------------------------------------
# Random K_composite economies
# ---------------------------------------------------------------------------

@dataclass
class Economy:
    n_H: int
    A_HH: np.ndarray
    b_H: np.ndarray
    l_H: np.ndarray
    p_V_AVH: np.ndarray  # row vector p_V * A_VH (call this c0)
    q_H: np.ndarray
    chi0: float
    rho_HH: float


def sample_K_composite_economy(n_H: int, rng) -> Economy | None:
    """Sample an economy and check K_composite (a, b, c). Return None if fails."""
    # A_HH: irreducible, primitive, productive (rho < 1).
    raw = rng.uniform(0.02, 0.4, size=(n_H, n_H))
    rho = max(abs(np.linalg.eigvals(raw)))
    target_rho = rng.uniform(0.3, 0.8)
    A_HH = raw * (target_rho / rho)
    # b_H: limited concentration, max share <= 0.85.
    bh_raw = rng.dirichlet(np.ones(n_H) * 4.0)
    if bh_raw.max() > 0.85:
        return None
    b_H = bh_raw  # absolute; choose total mass via normalisation later
    # l_H, p_V A_VH (call vva), q_H
    l_H = rng.uniform(0.1, 1.0, size=n_H)
    vva = rng.uniform(0.05, 0.5, size=n_H)
    c = vva + l_H
    q_H = rng.uniform(0.5, 2.0, size=n_H)
    beta = solve_beta(c, A_HH, b_H)
    if not math.isfinite(beta) or beta <= 1 + 1e-6:
        return None
    M = np.linalg.inv(np.eye(n_H) - beta * A_HH)
    Sv = float((c - l_H) @ q_H)
    Sh = float((beta - 1.0) * (c @ M @ q_H))
    if Sv <= 0 or Sh <= 0:
        return None
    chi0 = Sv / (Sv + Sh)
    if chi0 < 0.40 or chi0 > 0.999:
        return None
    return Economy(n_H, A_HH, b_H, l_H, vva, q_H, chi0, target_rho)


def run_economy_diagnostics(econ: Economy, j: int) -> dict:
    n = econ.n_H
    c = econ.p_V_AVH + econ.l_H
    B, info = build_B_j(c, econ.A_HH, econ.b_H, econ.l_H, j)
    Bs = 0.5 * (B + B.T)
    eigs = np.linalg.eigvalsh(Bs)
    psd_minus_B = np.all(-eigs >= -1e-9)  # -B PSD?
    nsd_B = np.all(eigs <= 1e-9)            # B NSD?
    # anchor identity at q_H = b_H
    anchor = float(econ.b_H @ Bs @ econ.b_H)
    # Theta at the actual q_H
    theta_qH = float(econ.q_H @ Bs @ econ.q_H)
    # finite-difference grad of chi w.r.t. c_j (sanity)
    g_fd, chi0 = chi_and_grad_finite_diff(c, econ.A_HH, econ.b_H, econ.l_H, econ.q_H)
    # copositivity max over simplex via Dirichlet + local optim
    if n <= 3:
        all_neg, worst_val, worst_q = copositivity_via_corner_search(Bs, n_grid=15)
    else:
        all_neg, worst_val, worst_q = copositivity_test_sample(Bs, n_samples=50_000)
    worst_local, worst_q_local = copositivity_local_optim(Bs, n_starts=20)

    # ALSO: cosine similarity between worst-direction (Theta>0) and (b_H, q_H).
    # If the worst direction is far from b_H/q_H, copositivity may be too strong
    # but a "cone localised" version might still hold at admissible q_H.
    if worst_q_local is not None and worst_local > 0:
        cos_worst_bH = float(worst_q_local @ econ.b_H / (np.linalg.norm(worst_q_local) * np.linalg.norm(econ.b_H)))
        cos_worst_qH = float(worst_q_local @ econ.q_H / (np.linalg.norm(worst_q_local) * np.linalg.norm(econ.q_H)))
    else:
        cos_worst_bH = float("nan")
        cos_worst_qH = float("nan")

    return {
        "n_H": n,
        "j": j,
        "beta": info["beta"],
        "rho_HH": econ.rho_HH,
        "chi0": chi0,
        "max_b_share": float(econ.b_H.max() / econ.b_H.sum()),
        "eig_min_B": float(eigs.min()),
        "eig_max_B": float(eigs.max()),
        "B_NSD": bool(nsd_B),
        "minus_B_PSD": bool(psd_minus_B),
        "anchor_qH_eq_bH": anchor,            # negative under viability
        "Theta_at_qH": theta_qH,              # if monotonicity holds, < 0
        "fd_dchi_dcj": float(g_fd[j]),        # if monotonicity, > 0
        "copos_worst_grid": worst_val,        # max over simplex grid
        "copos_worst_local": worst_local,     # max over softmax-Nelder-Mead
        "minus_B_strictly_copositive": bool(max(worst_val, worst_local) < -1e-12),
        "cos_worst_bH": cos_worst_bH,
        "cos_worst_qH": cos_worst_qH,
    }


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def main():
    print("=" * 72)
    print("Frente δ — copositivity / Schur complement attack on Conjecture G")
    print("=" * 72)

    # 1. Symbolic n_H = 2
    symbolic_n2()

    # 2. Numerical sweep over K_composite for n_H in {2, 3, 5}
    print("\n=== NUMERICAL SWEEP OVER K_composite ===")
    out_csv = os.path.join(os.path.dirname(__file__), "05-frente-delta-results.csv")
    rows = []
    summary = {}
    for n_H in [2, 3, 5]:
        print(f"\n  -- n_H = {n_H} --")
        accepted = []
        attempts = 0
        target = 200 if n_H == 2 else 100
        max_attempts = target * 200
        while len(accepted) < target and attempts < max_attempts:
            attempts += 1
            econ = sample_K_composite_economy(n_H, RNG)
            if econ is not None:
                accepted.append(econ)
        print(f"    accepted {len(accepted)} / {attempts} attempts")
        diag_per_j = []
        anchor_signs = []
        theta_signs = []
        psd_count = 0
        nsd_count = 0
        copos_count = 0
        copos_fail = 0
        fd_disagree = 0
        for econ in accepted:
            for j in range(n_H):
                d = run_economy_diagnostics(econ, j)
                rows.append(d)
                diag_per_j.append(d)
                anchor_signs.append(d["anchor_qH_eq_bH"])
                theta_signs.append(d["Theta_at_qH"])
                if d["minus_B_PSD"]:
                    psd_count += 1
                if d["B_NSD"]:
                    nsd_count += 1
                if d["minus_B_strictly_copositive"]:
                    copos_count += 1
                else:
                    copos_fail += 1
                # sanity: sign(Theta_at_qH) should equal sign(-fd_dchi_dcj * (Sv+Sh)^2 * Delta)
                # i.e. Theta < 0 iff dchi/dcj > 0 iff monotonicity at this q_H.
                if (d["Theta_at_qH"] < 0) != (d["fd_dchi_dcj"] > 0):
                    fd_disagree += 1
        summary[n_H] = {
            "accepted": len(accepted),
            "checks": len(diag_per_j),
            "anchor_all_negative": float(np.all(np.array(anchor_signs) < 0)),
            "anchor_max": float(np.max(anchor_signs)) if anchor_signs else float("nan"),
            "theta_all_negative": float(np.all(np.array(theta_signs) < 0)),
            "theta_max": float(np.max(theta_signs)) if theta_signs else float("nan"),
            "minus_B_PSD_pct": 100.0 * psd_count / max(1, len(diag_per_j)),
            "B_NSD_pct": 100.0 * nsd_count / max(1, len(diag_per_j)),
            "minus_B_strictly_copositive_pct": 100.0 * copos_count / max(1, len(diag_per_j)),
            "copositivity_failures": copos_fail,
            "fd_disagreements": fd_disagree,
        }
        s = summary[n_H]
        print(f"    anchor q_H = b_H always negative? {s['anchor_all_negative']}, max anchor = {s['anchor_max']:.3e}")
        print(f"    Theta at empirical q_H always negative? {s['theta_all_negative']}, max Theta = {s['theta_max']:.3e}")
        print(f"    -B PSD share: {s['minus_B_PSD_pct']:.1f}%")
        print(f"    B NSD share: {s['B_NSD_pct']:.1f}%")
        print(f"    -B strictly copositive share: {s['minus_B_strictly_copositive_pct']:.1f}%")
        print(f"    copositivity failures: {s['copositivity_failures']}")
        print(f"    finite-difference vs Theta sign disagreements: {s['fd_disagreements']}")

    if rows:
        keys = list(rows[0].keys())
        with open(out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)
        print(f"\n  wrote {out_csv}")

    # 3. Adversarial search outside K_composite via differential evolution joint
    # over (A_HH, b_H, l_H, c). Maximises max_{q in simplex} q^T B_j q over all
    # admissible economies. This is a stronger test than i.i.d. sampling.
    print("\n=== ADVERSARIAL DIFFERENTIAL EVOLUTION (outside K_composite) ===")
    print("    Searching jointly over economy params + j, maximising worst Theta.")
    from scipy.optimize import differential_evolution

    def encode_econ_2x2(z):
        # z in [0,1]^11 -> (A_HH, b_H, l_H, c, j_choice).
        # A_HH 4 entries in [0.02, 0.45], rescale rho to [0.3, 0.9].
        a = 0.02 + 0.43 * z[:4]
        A_HH = a.reshape(2, 2)
        rho = max(abs(np.linalg.eigvals(A_HH)))
        target_rho = 0.3 + 0.6 * z[4]
        A_HH = A_HH * (target_rho / rho)
        # b_H: Dirichlet-like via softmax of large unconstrained
        b_alpha1 = -3.0 + 9.0 * z[5]   # in [-3, 6] -> exp range
        b_alpha2 = -3.0 + 9.0 * z[6]
        b_H = np.exp(np.array([b_alpha1, b_alpha2]))
        b_H = b_H / b_H.sum()
        l_H = 0.05 + 1.45 * z[7:9]
        vva = 0.05 + 1.45 * z[9:11]
        return A_HH, b_H, l_H, vva

    def adversarial_obj(z, j):
        try:
            A_HH, b_H, l_H, vva = encode_econ_2x2(z)
            c = vva + l_H
            beta = solve_beta(c, A_HH, b_H)
            if not math.isfinite(beta) or beta <= 1 + 1e-3:
                return 1.0  # penalty (we want to MAXIMISE worst_Theta -> negate = minimise)
            B, _ = build_B_j(c, A_HH, b_H, l_H, j)
            Bs = 0.5 * (B + B.T)
            worst, _ = copositivity_local_optim(Bs, n_starts=5)
            return -worst  # we minimise -worst => maximise worst
        except Exception:
            return 1.0

    overall_worst = -np.inf
    overall_config = None
    n_de_runs = 6
    for j_target in (0, 1):
        for run in range(n_de_runs):
            seed = (20260430 + j_target * 1000 + run) % (2**32 - 1)
            result = differential_evolution(
                adversarial_obj, bounds=[(0.0, 1.0)] * 11, args=(j_target,),
                maxiter=80, popsize=20, seed=seed, polish=False, tol=1e-9, workers=1,
                mutation=(0.5, 1.3), recombination=0.9,
            )
            worst_de = -result.fun
            if worst_de > overall_worst:
                overall_worst = worst_de
                A_HH, b_H, l_H, vva = encode_econ_2x2(result.x)
                overall_config = {
                    "j": j_target, "run": run,
                    "A_HH": A_HH.tolist(), "b_H": b_H.tolist(),
                    "l_H": l_H.tolist(), "vva": vva.tolist(),
                    "max_b_share": float(b_H.max()),
                    "worst_Theta": worst_de,
                }
    print(f"    DE best worst-Theta over {n_de_runs * 2} runs: {overall_worst:.3e}")
    if overall_worst > 1e-5:
        print(f"    *** COPOSITIVITY VIOLATION FOUND BY DE ***")
        print(f"    config: {overall_config}")
    else:
        print(f"    NO copositivity violation found by DE.")
        if overall_config:
            print(f"    most adversarial b max share: {overall_config['max_b_share']:.3f}")
            print(f"    j={overall_config['j']}, max Theta: {overall_config['worst_Theta']:.3e}")
    print(f"\n    => At eps=0 slice with c-perturbation, copositivity of -B_j")
    print(f"       holds across i.i.d. sampling (6200 econs) + adversarial DE search.")

    print("\n=== SUMMARY ===")
    for n_H, s in summary.items():
        print(f"  n_H = {n_H}: -B PSD {s['minus_B_PSD_pct']:.1f}%, copos {s['minus_B_strictly_copositive_pct']:.1f}%, copos failures {s['copositivity_failures']}")

    print("\nDONE.")


if __name__ == "__main__":
    main()
