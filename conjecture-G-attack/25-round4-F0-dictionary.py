r"""
Round 4, F0: wage-advanced Convention-B reference solver + effective-economy
dictionary validation on the band eps in {0.10, 0.15, 0.20}.

Canonical system (decision doc: 25-round4-F0-conventions.md):
  F1: p_V (I - (1+r_V) A_VV) = eta*tilde_l_V + eps * p_H tilde_A_HV   [no (1+r_V) on RHS]
  F2 (WAGE-ADVANCED): p_H (I - (1+r_H) A_HH) = (1+r_H)(p_V A_VH + w l_H)
  F3: w = p_H b_H = 1, operational basket b_H = b_min + pi_H alpha_H (Sigma_H/L_H) eta_compose
  F4: e^T p_V = 1
  F5 (Convention B): q_H = (I - A_HH)^{-1} [eps tilde_A_HV q_V + b_H L_H]
  F6: q_V = (I - A_VV)^{-1} A_VH q_H
Accounting:
  Sigma_V = p_V A_VH q_H - eta tilde_l_V q_V - eps p_H tilde_A_HV q_V   (net)
  Sigma_H = (r_H/(1+r_H)) p_H q_H   [dual identity; checked against direct accounting, D7]

Dictionary identities checked at equilibrium (eta = 0), with
  R_V  = (I-(1+r_V)A_VV)^{-1},  W_V = (I-A_VV)^{-1},
  Bhat = A_HH + eps tilde_A_HV R_V A_VH,
  Btil = A_HH + eps tilde_A_HV W_V A_VH,  Wdg = Bhat - Btil:
  D1: p_V = eps p_H tilde_A_HV R_V
  D2: p_H (I - (1+r_H) Bhat) = (1+r_H) w l_H
  D3: (I - Btil) q_H = b_H L_H
  D4: Wdg = eps r_V tilde_A_HV R_V A_VV W_V A_VH, entrywise >= 0
  D5: p_V A_VH q_H = p_H (Bhat - A_HH) q_H        (gross V revenue)
  D6: Sigma_V(net) = p_H Wdg q_H                  (net V surplus = wedge bilinear form)
  D7: p_H(I-A_HH)q_H - p_V A_VH q_H - w l_H q_H = (r_H/(1+r_H)) p_H q_H

Gate: max residual (relative, see _rel) <= 1e-10 over >= 500 viable economies,
eps in {0.10, 0.15, 0.20}, n in {2, 3}.

Run:  python3 25-round4-F0-dictionary.py [--n-econ 500] [--seed 12345]
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

EPS_BAND = (0.10, 0.15, 0.20)
RES_TOL = 1e-10          # solver residual gate
MAX_BISECT = 200
MAX_FIXED_POINT = 400


# ---------------------------------------------------------------------------
# Reference solver: wage-advanced, Convention B, operational basket
# ---------------------------------------------------------------------------

def spectral_radius(A: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def solve_wa_convB(A_VV, A_HH, A_VH, tilde_A_HV, l_H, b_min, eta_compose,
                   alpha_H, pi_H, L_H, eps, eta=0.0, tilde_l_V=None,
                   basket="operational",
                   tol=1e-13, max_outer=MAX_FIXED_POINT):
    """
    Solve the WA Convention-B system F1-F6 with operational basket.

    Structure: for given b_H, the system splits:
      (i)  (p_V, r_V, p_H, r_H): F1+F4 give p_V(r_V) given p_H; F2 WA gives p_H(r_H)
           given p_V; F3 pins r_H. Solved by nested bisections with an outer
           p_V <-> p_H fixed point.
      (ii) q-side: q_H = (I - Btil)^{-1} b_H L_H  (F5+F6 consolidated), q_V by F6.
      (iii) operational basket: b_H = b_min + pi_H alpha_H (Sigma_H/L_H) eta_compose,
           outer fixed point.
    Returns dict or None.
    """
    n_V = A_VV.shape[0]
    n_H = A_HH.shape[0]
    if tilde_l_V is None:
        tilde_l_V = np.zeros(n_V)

    rho_VV = spectral_radius(A_VV)
    rho_HH = spectral_radius(A_HH)
    if not (0.0 < rho_VV < 1.0 and 0.0 < rho_HH < 1.0):
        return None
    r_V_min = 1.0 / rho_VV - 1.0
    r_H_max = 1.0 / rho_HH - 1.0
    I_V = np.eye(n_V)
    I_H = np.eye(n_H)
    W_V = np.linalg.solve(I_V - A_VV, I_V)          # (I-A_VV)^{-1}

    def p_V_of(r_V, p_H):
        """F1: p_V (I-(1+r_V)A_VV) = eta tilde_l_V + eps p_H tilde_A_HV."""
        M = I_V - (1.0 + r_V) * A_VV
        rhs = eta * tilde_l_V + eps * (p_H @ tilde_A_HV)
        try:
            p_V = np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None
        if (p_V < -1e-12).any():
            return None
        return p_V

    def solve_V_block(p_H):
        """Find (p_V, r_V) with sum(p_V) = 1 (F4), given p_H."""
        if eps == 0.0 and eta == 0.0:
            eigvals, eigvecs = np.linalg.eig(A_VV.T)
            idx = int(np.argmax(np.abs(eigvals)))
            v = np.real(eigvecs[:, idx])
            v = np.abs(v)
            s = v.sum()
            if s <= 0:
                return None, None
            return v / s, r_V_min

        def f(r_V):
            p_V = p_V_of(r_V, p_H)
            if p_V is None:
                return np.nan
            return float(p_V.sum()) - 1.0

        lo, hi = 0.0, r_V_min * (1.0 - 1e-9)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_V = 0.5 * (lo + hi)
        return p_V_of(r_V, p_H), r_V

    def solve_H_block(p_V, b_H):
        """WA F2 + F3: p_H (I-(1+r_H)A_HH) = (1+r_H)(p_V A_VH + l_H), p_H b_H = 1."""
        rhs0 = p_V @ A_VH + l_H

        def p_H_of(r_H):
            M = I_H - (1.0 + r_H) * A_HH
            try:
                p_H = np.linalg.solve(M.T, (1.0 + r_H) * rhs0)
            except np.linalg.LinAlgError:
                return None
            if (p_H < 0).any():
                return None
            return p_H

        def f(r_H):
            p_H = p_H_of(r_H)
            if p_H is None:
                return np.nan
            return float(p_H @ b_H) - 1.0

        lo, hi = 1e-9, r_H_max * (1.0 - 1e-6)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(MAX_BISECT):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_H = 0.5 * (lo + hi)
        return p_H_of(r_H), r_H

    # outer fixed point: b_H and p_V <-> p_H
    b_H = b_min.copy()
    p_H = np.ones(n_H)
    p_V = r_V = r_H = None
    for _ in range(max_outer):
        p_V_new, r_V_new = solve_V_block(p_H)
        if p_V_new is None:
            return None
        p_H_new, r_H_new = solve_H_block(p_V_new, b_H)
        if p_H_new is None:
            return None
        # q-side, consolidated: (I - Btil) q_H = b_H L_H
        Btil = A_HH + eps * tilde_A_HV @ W_V @ A_VH
        if spectral_radius(Btil) >= 1.0:
            return None
        try:
            q_H = np.linalg.solve(I_H - Btil, b_H * L_H)
        except np.linalg.LinAlgError:
            return None
        if (q_H < 0).any():
            return None
        Sigma_H = (r_H_new / (1.0 + r_H_new)) * float(p_H_new @ q_H)
        if basket == "linear":
            b_H_next = b_min + pi_H * alpha_H * eta_compose
        else:
            b_H_next = b_min + pi_H * alpha_H * (Sigma_H / L_H) * eta_compose

        dp = (np.linalg.norm(p_V_new - p_V) if p_V is not None else np.inf) \
            + (np.linalg.norm(p_H_new - p_H) if p_H is not None else np.inf) \
            + np.linalg.norm(b_H_next - b_H)
        p_V, r_V, p_H, r_H = p_V_new, r_V_new, p_H_new, r_H_new
        b_H = b_H_next
        if dp < tol:
            break
    else:
        return None

    q_V = W_V @ (A_VH @ q_H)
    revenue_V = float(p_V @ A_VH @ q_H)
    cost_V = eps * float(p_H @ tilde_A_HV @ q_V) + eta * float(tilde_l_V @ q_V)
    Sigma_V = revenue_V - cost_V
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if Sigma_V + Sigma_H <= 0:
        return None
    chi = Sigma_V / (Sigma_V + Sigma_H)

    # hard residual gate on the full system
    res = []
    M_V = I_V - (1.0 + r_V) * A_VV
    res.append(np.max(np.abs(p_V @ M_V - eta * tilde_l_V - eps * (p_H @ tilde_A_HV))))
    M_H = I_H - (1.0 + r_H) * A_HH
    res.append(np.max(np.abs(p_H @ M_H - (1.0 + r_H) * (p_V @ A_VH + l_H))))
    res.append(abs(float(p_H @ b_H) - 1.0))
    res.append(abs(float(p_V.sum()) - 1.0))
    res.append(np.max(np.abs((I_H - A_HH) @ q_H - eps * tilde_A_HV @ q_V - b_H * L_H)))
    res.append(np.max(np.abs((I_V - A_VV) @ q_V - A_VH @ q_H)))
    if max(res) > RES_TOL * 100:  # absolute; prices/quantities are O(1)
        return None

    return dict(p_V=p_V, p_H=p_H, r_V=r_V, r_H=r_H, q_H=q_H, q_V=q_V,
                b_H=b_H, Sigma_V=Sigma_V, Sigma_H=Sigma_H, chi=chi,
                system_residual=float(max(res)))


# ---------------------------------------------------------------------------
# Dictionary checks
# ---------------------------------------------------------------------------

def _rel(num: float, scale: float) -> float:
    return abs(num) / max(scale, 1e-12)


def dictionary_residuals(sol, A_VV, A_HH, A_VH, tilde_A_HV, l_H, L_H, eps):
    n_V = A_VV.shape[0]
    n_H = A_HH.shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    p_V, p_H, r_V, r_H = sol["p_V"], sol["p_H"], sol["r_V"], sol["r_H"]
    q_H, b_H = sol["q_H"], sol["b_H"]

    R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    Bhat = A_HH + eps * tilde_A_HV @ R_V @ A_VH
    Btil = A_HH + eps * tilde_A_HV @ W_V @ A_VH
    Wdg = Bhat - Btil

    out = {}
    # D1: p_V = eps p_H tilde_A_HV R_V
    d1 = p_V - eps * (p_H @ tilde_A_HV @ R_V)
    out["D1"] = _rel(np.max(np.abs(d1)), np.max(np.abs(p_V)))
    # D2: p_H (I - (1+r_H) Bhat) = (1+r_H) l_H   (w = 1)
    d2 = p_H @ (I_H - (1.0 + r_H) * Bhat) - (1.0 + r_H) * l_H
    out["D2"] = _rel(np.max(np.abs(d2)), np.max(np.abs(p_H)))
    # D3: (I - Btil) q_H = b_H L_H
    d3 = (I_H - Btil) @ q_H - b_H * L_H
    out["D3"] = _rel(np.max(np.abs(d3)), np.max(np.abs(q_H)))
    # D4: wedge closed form + nonnegativity
    Wdg2 = eps * r_V * tilde_A_HV @ R_V @ A_VV @ W_V @ A_VH
    out["D4"] = _rel(np.max(np.abs(Wdg - Wdg2)), max(np.max(np.abs(Wdg)), 1e-12))
    out["W_min_entry"] = float(Wdg.min())
    # D5: gross V revenue
    d5 = float(p_V @ A_VH @ q_H) - float(p_H @ (Bhat - A_HH) @ q_H)
    out["D5"] = _rel(d5, abs(float(p_V @ A_VH @ q_H)))
    # D6: net Sigma_V = p_H Wdg q_H
    d6 = sol["Sigma_V"] - float(p_H @ Wdg @ q_H)
    out["D6"] = _rel(d6, abs(sol["Sigma_V"]))
    # D7: WA dual identity for Sigma_H
    direct = float(p_H @ (I_H - A_HH) @ q_H) - float(p_V @ A_VH @ q_H) - float(l_H @ q_H)
    out["D7"] = _rel(direct - sol["Sigma_H"], abs(sol["Sigma_H"]))
    return out


# ---------------------------------------------------------------------------
# Economy sampler (seeded, viability-filtered)
# ---------------------------------------------------------------------------

def sample_economy(rng: np.random.Generator, n: int):
    def pos_matrix(nr, nc, lo, hi):
        return rng.uniform(lo, hi, size=(nr, nc))

    A_VV = pos_matrix(n, n, 0.05, 1.0)
    A_VV *= rng.uniform(0.05, 0.6) / spectral_radius(A_VV)
    A_HH = pos_matrix(n, n, 0.05, 1.0)
    A_HH *= rng.uniform(0.2, 0.7) / spectral_radius(A_HH)
    A_VH = pos_matrix(n, n, 0.05, 0.5)
    tilde_A_HV = pos_matrix(n, n, 0.05, 0.5)
    l_H = rng.uniform(0.2, 1.0, size=n)
    b_min = rng.uniform(0.05, 0.5, size=n)
    eta_compose = rng.uniform(0.1, 1.0, size=n)
    eta_compose /= eta_compose.sum()
    alpha_H = float(rng.uniform(0.2, 1.5))
    pi_H = float(rng.uniform(0.05, 0.9))
    L_H = 1.0
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_compose,
                alpha_H=alpha_H, pi_H=pi_H, L_H=L_H)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=500)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    accepted = 0
    attempts = 0
    worst = {k: 0.0 for k in ["D1", "D2", "D3", "D4", "D5", "D6", "D7"]}
    worst_sysres = 0.0
    min_W_entry = np.inf
    per_eps_counts = {e: 0 for e in EPS_BAND}
    chi_range = [np.inf, -np.inf]

    while accepted < args.n_econ and attempts < args.n_econ * 60:
        attempts += 1
        n = 2 if (attempts % 3) else 3   # ~1/3 of economies at n=3
        econ = sample_economy(rng, n)
        sols = {}
        ok = True
        for eps in EPS_BAND:
            sol = solve_wa_convB(eps=eps, eta=0.0, **econ)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                ok = False
                break
            sols[eps] = sol
        if not ok:
            continue
        accepted += 1
        for eps, sol in sols.items():
            per_eps_counts[eps] += 1
            res = dictionary_residuals(
                sol, econ["A_VV"], econ["A_HH"], econ["A_VH"],
                econ["tilde_A_HV"], econ["l_H"], econ["L_H"], eps)
            for k in worst:
                worst[k] = max(worst[k], res[k])
            min_W_entry = min(min_W_entry, res["W_min_entry"])
            worst_sysres = max(worst_sysres, sol["system_residual"])
            chi_range[0] = min(chi_range[0], sol["chi"])
            chi_range[1] = max(chi_range[1], sol["chi"])

    gate_pass = (accepted >= args.n_econ
                 and max(worst.values()) <= 1e-10
                 and min_W_entry >= -1e-14)
    summary = dict(
        accepted=accepted, attempts=attempts,
        per_eps_counts={str(k): v for k, v in per_eps_counts.items()},
        worst_dictionary_residuals=worst,
        worst_system_residual=worst_sysres,
        min_wedge_entry=float(min_W_entry),
        chi_range=chi_range,
        gate_tolerance=1e-10,
        GATE_PASS=bool(gate_pass),
        seed=args.seed,
    )
    out_path = HERE / "25-round4-F0-dictionary-results.json"
    out_path.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    print(f"\nGATE {'PASS' if gate_pass else 'FAIL'} -> {out_path}")


if __name__ == "__main__":
    main()
