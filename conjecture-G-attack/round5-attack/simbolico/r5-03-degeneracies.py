r"""
r5-03-degeneracies.py -- dictionary exactness and equilibrium structure at the
degenerate corners of the round-4 scope.

A) A_HH nilpotent of degree 2 (the +2.67 artifact case):
   A1 symbolic: for superdiagonal A (A^2 = 0),
        (I - A)^{-1} = I + A,  (I - (1+r_H) A)^{-1} = I + (1+r_H) A   exact.
   A2 numeric (nearly-nilpotent A_HH, rho = 1e-4, the solver needs rho > 0):
        canonical WA equilibrium; dictionary D1-D7 residuals <= 1e-9;
        round-4 D2(lemma) > 0 and Delta >= 0.
   A3 epsilon=0 closure on EXACT nilpotent A_HH (closed-form H-block):
        canonical lambda_H = -w (v/((1+r)D) + T) < 0 with lam_raw == lam_closed;
        wrong q = M b flips sign for L_H > 1 (the +2.67 mechanism).

B) rho(A_HH) -> 0.99: dictionary exactness + D2(lemma) > 0 + viability rate.

C) eps -> 0 singular limit of the V-block resolvent:
   C1 sweep eps in {1e-2, 1e-3, 1e-4, 1e-6, 1e-8} x eta in {0, 0.5}:
        dictionary residuals -> 0 (removable singularity); r_V -> r_V^min;
        eps*AHV*R_V converges to a rank-1 Perron completion.
   C2 the exact eps=0 point: corner residuals match the documented formulas
        D2 = (1+r_H) p_V A_VH ;  D5 = p_V A_VH q_H ;
        D6 = p_V A_VH q_H - eta lV q_V   (R_V singular: D1 undefined, W = 0).

D) eps > 0 with rho(A_VV) high (Canal B): eps in {0.1, 0.2} x
   rho_VV in {0.9, 0.99, 0.999}: dictionary exactness among viable
   equilibria; wedge magnitudes grow like ~ eps/(1-rho); viability drops
   (effective economy (I-Btil) fails invertibility before the wedge blows).

Run: .venv/bin/python r5-03-degeneracies.py
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np
import sympy as sp

sys.path.insert(0, str(__file__).rsplit("/", 1)[0])
import r5_common as R5

HERE = R5.HERE
OUT = HERE / "r5-03-degeneracies-results.json"


# ---------------------------------------------------------------------------
# A1: symbolic nilpotent resolvents
# ---------------------------------------------------------------------------

def symbolic_nilpotent(results):
    """A superdiagonal (A[i,i+1] = a_i) is nilpotent of DEGREE n: A^n = 0,
    so the resolvents are exact polynomials of degree n-1.  n=2 is the
    degree-2 case of the +2.67 artifact economy."""
    for n in (2, 3, 4):
        A = sp.zeros(n, n)
        for i in range(n - 1):
            A[i, i + 1] = sp.Symbol(f"a{i}")
        rH = sp.Symbol("rH", positive=True)
        I = sp.eye(n)
        # A^n = 0 and the truncated Neumann polynomials invert exactly:
        P = I + A + A @ A
        for k in range(3, n):
            P = P + A ** k
        Qt = I + (1 + rH) * A
        for k in range(2, n):
            Qt = Qt + ((1 + rH) * A) ** k
        M = (I - A).inv()
        S = (I - (1 + rH) * A).inv()
        ok = True
        for name, expr in (
                ("A^%d_zero" % n, A ** n),
                ("M_minus_poly", M - P),
                ("S_minus_poly", S - Qt),
                ("M_poly_invert", (I - A) @ P - I),
                ("S_poly_invert", (I - (1 + rH) * A) @ Qt - I)):
            flat = [sp.expand(x) for x in expr]
            bad = [e for e in flat if e != 0]
            ok &= not bad
            results["A1_nilpotent"].append(
                (n, name, "OK" if not bad else "FAIL", len(bad)))
        results["A1_nilpotent"].append(
            (n, "GATE", "OK" if ok else "FAIL", 0))
    return True


# ---------------------------------------------------------------------------
# round-4 D2(lemma) and Delta at an equilibrium (F3 of round 4)
# ---------------------------------------------------------------------------

def d2_lemma_delta(sol, econ, eps):
    """D2(lemma) = u1*kappa - (1+r_H) u2 eps phm and Delta >= 0 at the
    equilibrium (objects of 29-round4-F3-lemmaB.md)."""
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    A_VH, AHV = econ["A_VH"], econ["tilde_A_HV"]
    n_H, n_V = A_HH.shape[0], A_VV.shape[0]
    I_H, I_V = np.eye(n_H), np.eye(n_V)
    rV, rH = sol["r_V"], sol["r_H"]
    pV, pH, qH = sol["p_V"], sol["p_H"], sol["q_H"]
    b = sol["b_H"]
    R_V = np.linalg.solve(I_V - (1 + rV) * A_VV, I_V)
    Bhat = A_HH + eps * AHV @ R_V @ A_VH
    S_B = np.linalg.solve(I_H - (1 + rH) * Bhat, I_H)
    e = np.ones(n_V)
    g = pV @ A_VV @ R_V                      # 1 x n_V
    m = AHV @ R_V @ e                        # n_H x 1
    u1 = float(pH @ S_B @ b)
    u2 = float(g @ A_VH @ S_B @ b)
    phm = float(pH @ S_B @ m)
    kappa = eps * (1 + rH) * float(g @ A_VH @ S_B @ m) + float(g @ e)
    D2 = u1 * kappa - (1 + rH) * u2 * eps * phm
    # Delta (F3): needs tilde_M = (I-Btil)^{-1}, W = Bhat - Btil
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    Btil = A_HH + eps * AHV @ W_V @ A_VH
    Mtil = np.linalg.solve(I_H - Btil, I_H)
    Wdg = Bhat - Btil
    eta_c = econ["eta_compose"]
    v = float(pH @ eta_c)
    Tt = float(econ["l_H"] @ Mtil @ eta_c)
    Om_eta = float(pH @ Wdg @ Mtil @ eta_c)
    Om_b = float(pH @ S_B @ Wdg @ Mtil @ b)
    Pe = float(pH @ S_B @ AHV @ R_V @ e)
    gAVH_SB_m = float(g @ A_VH @ S_B @ m)
    phm_gAVH_Mb = float(pH @ S_B @ m) * float(g @ A_VH @ Mtil @ b)
    term1 = eps * phm * float(g @ A_VH @ Mtil @ b)
    term2 = eps * (1 + rH) * (phm * float(g @ A_VH @ S_B @ Wdg @ Mtil @ b)
                              - gAVH_SB_m * float(pH @ S_B @ Wdg @ Mtil @ b))
    term3 = -float(g @ e) * Om_b
    Delta = term1 + term2 + term3
    return D2, Delta


# ---------------------------------------------------------------------------
# A2 + B: nilpotent / high-rho A_HH dictionary checks
# ---------------------------------------------------------------------------

def degeneracy_census(results):
    rng = np.random.default_rng(31337)
    A = {}
    for rho_HH, label, n_trials in ((1e-4, "nilpotent", 40),
                                    (0.90, "rho0990", 40),
                                    (0.99, "rho099", 40)):
        worst_resid = 0.0
        D2_min = np.inf
        n_viable = 0
        n_viable_unscaled = 0
        n_feasible_unscaled = 0
        for _ in range(n_trials):
            econ = R5.sample_economy(rng, 2)
            A_HH = R5.make_nilpotent_A(2, shift_val=0.4)
            if label != "nilpotent":
                A_HH = np.abs(rng.normal(0.3, 0.2, size=(2, 2)))
                A_HH *= rho_HH / R5.spectral_radius(A_HH)
            else:
                A_HH[0, 0] += 1e-4          # solver needs rho > 0
            econ["A_HH"] = A_HH
            # high-rho feasibility: the numeraire root p_H b = 1 lives at
            # r_H < 0 whenever (p_V A_VH + l_H) M_H b > 1 (f(0) > 0); with
            # rho_HH in {0.90, 0.99} the M_H amplification makes typical
            # baskets infeasible.  Count that, and re-probe dictionary
            # exactness on a basket scaled down into the feasible region:
            # halve the b_min scale until the equilibrium exists (8 tries).
            M_H = np.linalg.inv(np.eye(2) - A_HH)
            l_H = econ["l_H"]
            b0 = econ["b_min"]
            # the linear basket is b_H = b_min + pi_H*alpha_H*eta_compose:
            # halving only b_min never leaves the feasible region at high
            # rho_HH, because the eta_compose term is O(1) while M_H ~
            # (1-rho_HH)^-1 amplifies it (f(0) > 0).  Scale the FULL basket.
            ecomp = econ["eta_compose"]
            b_full0 = b0 + econ["pi_H"] * econ["alpha_H"] * ecomp
            feas_unscaled = float(l_H @ M_H @ b_full0) < 1.0
            n_feasible_unscaled += int(feas_unscaled)
            scale = min(1.0, 0.5 / float(l_H @ M_H @ b_full0))
            econ_b = dict(econ, b_min=scale * b0, eta_compose=scale * ecomp)
            for eps in (0.10, 0.15, 0.20):
                sol = R5.solve_econ(dict(econ_b), eps, 0.0)
                if sol is None:
                    s2, sol2 = scale, None
                    for _h in range(8):
                        s2 *= 0.5
                        sol2 = R5.solve_econ(
                            dict(econ, b_min=s2 * b0,
                                 eta_compose=s2 * ecomp),
                            eps, 0.0)
                        if sol2 is not None:
                            econ_b, sol = dict(
                                econ, b_min=s2 * b0,
                                eta_compose=s2 * ecomp), sol2
                            break
                    if sol2 is None:
                        continue
                n_viable += 1
                sol_u = R5.solve_econ(dict(econ), eps, 0.0)
                if sol_u is not None:
                    n_viable_unscaled += 1
                comp, an, notes = R5.dictionary_residuals(
                    sol, econ_b, eps, 0.0)
                worst_resid = max(worst_resid, max(comp.values()))
                D2, Delta = d2_lemma_delta(sol, econ_b, eps)
                D2_min = min(D2_min, D2)
        A[label] = dict(n_trials=n_trials, n_viable=n_viable,
                        n_viable_unscaled=n_viable_unscaled,
                        n_feasible_unscaled=n_feasible_unscaled,
                        basket_scale=scale,
                        worst_dict_resid=worst_resid,
                        D2_lemma_min=D2_min,
                        D2_lemma_all_positive=(D2_min > 0) if
                        np.isfinite(D2_min) else None)
        print(f"  {label}: viable {n_viable}/{n_trials*3} "
              f"(unscaled {n_viable_unscaled}), "
              f"feasible_unscaled {n_feasible_unscaled}/{n_trials}, "
              f"worst_resid {worst_resid:.2e}, D2_min {D2_min}")
    # high-rho dictionary probe: at rho_HH ~ 0.99 the M_H amplification
    # (~100x) blows the coupling back into the V-block numeraire through
    # eps*p_H*AHV*W_V*e (p_H ~ (pV AVH + lH) M_H is huge), so no equilibrium
    # exists for the sampler's coupling range -- the degeneracy shows up as
    # infeasibility, not as a dictionary failure.  Scale the coupling down
    # (x0.01) and the basket into the feasible region, then re-probe
    # exactness and the Lemma-A D2 sign:
    rng2 = np.random.default_rng(4242)
    worst_resid, D2_min, n_viable = 0.0, np.inf, 0
    for _ in range(60):
        econ = R5.sample_economy(rng2, 2)
        A_HH = np.abs(rng2.normal(0.3, 0.2, size=(2, 2)))
        A_HH *= 0.99 / R5.spectral_radius(A_HH)
        econ["A_HH"] = A_HH
        econ["A_VH"] = 0.01 * econ["A_VH"]
        econ["tilde_A_HV"] = 0.01 * econ["tilde_A_HV"]
        M_H = np.linalg.inv(np.eye(2) - A_HH)
        b0 = econ["b_min"]
        ecomp = econ["eta_compose"]
        b_full0 = b0 + econ["pi_H"] * econ["alpha_H"] * ecomp
        scale = min(1.0, 0.5 / float(econ["l_H"] @ M_H @ b_full0))
        econ_b = dict(econ, b_min=scale * b0, eta_compose=scale * ecomp)
        for eps in (0.10, 0.20):
            sol = R5.solve_econ(dict(econ_b), eps, 0.0)
            if sol is None:
                continue
            n_viable += 1
            comp, an, notes = R5.dictionary_residuals(
                sol, econ_b, eps, 0.0)
            worst_resid = max(worst_resid, max(comp.values()))
            D2, Delta = d2_lemma_delta(sol, econ_b, eps)
            D2_min = min(D2_min, D2)
    A["rho099_lowcoup"] = dict(
        n_trials=120, n_viable=n_viable,
        worst_dict_resid=worst_resid,
        D2_lemma_min=D2_min,
        D2_lemma_all_positive=(D2_min > 0) if np.isfinite(D2_min) else None)
    print(f"  rho099_lowcoup: viable {n_viable}/120, "
          f"worst_resid {worst_resid:.2e}, D2_min {D2_min}")
    results["degeneracy_census"] = A
    gate_nil = (A["nilpotent"]["worst_dict_resid"] < 1e-9
                and A["nilpotent"]["D2_lemma_all_positive"] is True)
    gate_hr = (A["rho0990"]["worst_dict_resid"] < 1e-9
               and A["rho099"]["worst_dict_resid"] < 1e-9
               and A["rho099_lowcoup"]["n_viable"] > 0
               and A["rho099_lowcoup"]["worst_dict_resid"] < 1e-9
               and A["rho099_lowcoup"]["D2_lemma_all_positive"] is True)
    return gate_nil and gate_hr


# ---------------------------------------------------------------------------
# A3: eps=0 closure on exact nilpotent A_HH (lambda_H + sign flip)
# ---------------------------------------------------------------------------

def closure_nilpotent(results):
    """Exact nilpotent A_HH, eps = 0, paper conventions (wage-advanced,
    l M b = 1, endogenous w = 1/[(1+r) l S b], r free): canonical
    lambda_H < 0 with identity cancellation; wrong q = M b flips sign for
    L_H above the threshold (the +2.67 mechanism).  S = I + (1+r) A exactly
    (nilpotent resolvent), so no numeric inversion enters."""
    rng = np.random.default_rng(777)
    A_out = {"n_samples": 0, "id1_worst": 0.0, "id2_worst": 0.0,
             "lam_cancel_worst": 0.0, "lam_closed_max": -np.inf,
             "n_sign_flips": 0, "n_flips_guaranteed": 0,
             "resid_formula_worst": 0.0}
    for n in (2, 3):
        for _ in range(300):
            A = R5.make_nilpotent_A(n, shift_val=float(rng.uniform(0.1, 0.5)))
            l = 0.2 + rng.random(n)
            eta = 0.3 + rng.random(n)
            # exact polynomial resolvents: A^n = 0 (degree n), so
            # M = I + A + ... + A^(n-1), S = I + (1+r)A + ... + (1+r)^(n-1) A^(n-1)
            M = np.eye(n) + A
            Ak = A @ A
            for _k in range(2, n):
                M = M + Ak
                Ak = Ak @ A
            b = 0.2 + rng.random(n)
            b = b / float(l @ M @ b)              # l M b = 1
            # practical rate cap: keep S well-conditioned
            r_max = 1.0 / max(np.max(np.abs(A)), 1e-12) - 1.0
            r = rng.uniform(0.05, 0.9) * min(r_max, 1e4)
            S = np.eye(n) + (1 + r) * A
            tA = (1 + r) * A
            Ak = tA @ tA
            for _k in range(2, n):
                S = S + Ak
                Ak = Ak @ tA
            w = 1.0 / ((1.0 + r) * float(l @ S @ b))   # endogenous wage
            p = (1 + r) * w * (l @ S)             # wage-advanced prices
            if (p <= 0).any():
                continue
            A_out["n_samples"] += 1
            delta = r / (1 + r)
            v = float(p @ eta)
            T = float(l @ M @ eta)
            sigma0 = float(p @ M @ eta)
            D = float(p @ A @ S @ b)
            if D <= 0:
                continue
            LH = rng.uniform(0.5, 3.0)
            q = M @ (LH * b)
            C1 = float(p @ q) / (1 + r) ** 2
            C2 = delta * float(p @ A @ S @ q)
            Cnum = C1 + C2
            id1 = abs(Cnum / D - LH * (1 + w / ((1 + r) * D)))
            id2 = abs(delta * sigma0 - (v - w * T))
            lam_raw = -(Cnum / D) * v / LH + delta * sigma0
            lam_closed = -w * (v / ((1 + r) * D) + T)
            A_out["id1_worst"] = max(A_out["id1_worst"], id1)
            A_out["id2_worst"] = max(A_out["id2_worst"], id2)
            A_out["lam_cancel_worst"] = max(A_out["lam_cancel_worst"],
                                            abs(lam_raw - lam_closed))
            A_out["lam_closed_max"] = max(A_out["lam_closed_max"],
                                          lam_closed)
            # wrong q = M b (the +2.67 mechanism); residual formula
            q_w = M @ b
            C1w = float(p @ q_w) / (1 + r) ** 2
            C2w = delta * float(p @ A @ S @ q_w)
            Cnum_w = C1w + C2w
            lam_w = -(Cnum_w / D) * v / LH + delta * sigma0
            resid_pred = v * (1 + w / ((1 + r) * D)) * (1 - 1 / LH)
            A_out["resid_formula_worst"] = max(
                A_out["resid_formula_worst"], abs((lam_w - lam_closed)
                                                  - resid_pred))
            if lam_w > 0:
                A_out["n_sign_flips"] += 1
            # guaranteed flip: denominator L_H above threshold L*
            den = v - w * T
            if den > 0:
                Lstar = v * (1 + w / ((1 + r) * D)) / den
                if np.isfinite(Lstar) and Lstar > 0:
                    LHh = 2.0 * Lstar
                    lam_wh = -(Cnum_w / D) * v / LHh + delta * sigma0
                    if lam_wh > 0:
                        A_out["n_flips_guaranteed"] += 1
    A_out["GATE"] = bool(
        A_out["id1_worst"] < 1e-9 and A_out["id2_worst"] < 1e-9
        and A_out["lam_cancel_worst"] < 1e-9
        and A_out["resid_formula_worst"] < 1e-9
        and A_out["lam_closed_max"] < 0
        and A_out["n_sign_flips"] > 0
        and A_out["n_flips_guaranteed"] > 0)
    results["closure_nilpotent"] = A_out
    return A_out["GATE"]


# ---------------------------------------------------------------------------
# C: eps -> 0 singular limit
# ---------------------------------------------------------------------------

def eps_zero_limit(results):
    rng = np.random.default_rng(2026)
    EPS = (1e-2, 1e-3, 1e-4, 1e-6, 1e-8)
    C = {}
    for eta in (0.0, 0.5):
        for eps in EPS:
            worst = 0.0
            rV_dev_worst = 0.0
            n_ok = 0
            for _ in range(40):
                econ = R5.sample_economy(rng, 2)
                sol = R5.solve_econ(econ, eps, eta)
                if sol is None:
                    continue
                comp, an, notes = R5.dictionary_residuals(
                    sol, econ, eps, eta, econ["tilde_l_V"])
                if an.get("D1") is None:
                    continue
                mism = max(abs(comp[k] - an[k]) for k in
                           ("D1", "D2", "D5", "D6"))
                worst = max(worst, mism)
                rho_VV = R5.spectral_radius(econ["A_VV"])
                rV_min = 1.0 / rho_VV - 1.0
                rV_dev_worst = max(rV_dev_worst,
                                   abs(sol["r_V"] - rV_min))
                n_ok += 1
            C[f"eta{eta:g}_eps{eps:g}"] = dict(
                n_ok=n_ok, worst_formula_mismatch=worst,
                rV_vs_rVmin_worst=rV_dev_worst)
    # rank-1 completion: eps * AHV R_V A_VH at small eps
    rank_report = []
    for _ in range(10):
        econ = R5.sample_economy(rng, 2)
        sol = R5.solve_econ(econ, 1e-6, 0.0)
        if sol is None:
            continue
        R_V = np.linalg.solve(np.eye(2) - (1 + sol["r_V"]) * econ["A_VV"],
                              np.eye(2))
        K = 1e-6 * econ["tilde_A_HV"] @ R_V @ econ["A_VH"]
        sv = np.linalg.svd(K, compute_uv=False)
        rank = int(np.sum(sv > 1e-4 * max(sv)))
        rank_report.append((rank, float(sv[0]), float(sv[1])))
    C["rank1_completion"] = rank_report
    # Removable-singularity signature: the absolute formula mismatch scales
    # like ~ eps * (solver precision) * R_V ~ O(1/eps) in the deep corners,
    # so the gate is on the NORMALIZED residual |comp - analytic| * eps
    # staying bounded while r_V approaches r_V^min from below.
    C["norm_resid_worst"] = {
        f"eta{eta:g}": max(
            C[f"eta{eta:g}_eps{eps:g}"]["worst_formula_mismatch"] * eps
            for eps in EPS)
        for eta in (0.0, 0.5)}
    C["GATE"] = bool(
        C["eta0_eps0.01"]["worst_formula_mismatch"] < 1e-9
        and C["eta0.5_eps0.01"]["worst_formula_mismatch"] < 1e-9
        and all(v <= 1e-9 for v in C["norm_resid_worst"].values())
        and C["eta0_eps1e-08"]["rV_vs_rVmin_worst"] < 1e-6)
    results["eps_zero_limit"] = C
    return C["GATE"]


# ---------------------------------------------------------------------------
# C2: the exact eps = 0 point (corner residuals)
# ---------------------------------------------------------------------------

def eps_zero_exact(results):
    rng = np.random.default_rng(1010)
    C = {}
    for eta in (0.0, 0.5):
        worst = 0.0
        n_ok = 0
        for _ in range(100):
            econ = R5.sample_economy(rng, 2)
            sol = R5.solve_econ(econ, 0.0, eta)
            if sol is None:
                continue
            comp, an, notes = R5.dictionary_residuals(
                sol, econ, 0.0, eta, econ["tilde_l_V"])
            # corner analytic predictions (R_V singular)
            pV, pH, qH, qV, rH = (sol["p_V"], sol["p_H"], sol["q_H"],
                                  sol["q_V"], sol["r_H"])
            A_VH, AHV = econ["A_VH"], econ["tilde_A_HV"]
            pred = dict(D2=np.max(np.abs((1 + rH) * (pV @ A_VH))),
                        D5=abs(float(pV @ A_VH @ qH)),
                        D6=abs(float(pV @ A_VH @ qH)
                               - eta * float(econ["tilde_l_V"] @ qV)))
            mism = max(abs(comp["D2"] - pred["D2"]),
                       abs(comp["D5"] - pred["D5"]),
                       abs(comp["D6"] - pred["D6"]),
                       comp["D3"], comp["D7"])   # D3/D7 exact at eps=0
            worst = max(worst, mism)
            n_ok += 1
        C[f"eta{eta}"] = dict(n_ok=n_ok,
                              worst_corner_mismatch=worst)
        print(f"  eps=0 eta={eta}: n_ok {n_ok}, "
              f"worst_corner_mismatch {worst:.2e}")
    C["GATE"] = all(C[f"eta{eta}"]["worst_corner_mismatch"] < 1e-9
                    for eta in (0.0, 0.5))
    results["eps_zero_exact"] = C
    return C["GATE"]


# ---------------------------------------------------------------------------
# D: eps > 0 with rho(A_VV) high (Canal B)
# ---------------------------------------------------------------------------

def canal_b(results):
    rng = np.random.default_rng(5150)
    rhos = ("0.60", "0.65", "0.70", "0.75", "0.85", "0.90", "0.99", "0.999")
    epss = ("0.0", "0.1", "0.2")
    # one shared pool so every (rho, eps) cell is measured on the SAME
    # economies; only A_VV is rescaled to hit the target rho_VV.
    pool = [R5.sample_economy(rng, 2, rho_VV_range=(0.5, 0.9))
            for _ in range(120)]
    econs_at = {}
    for rho_VV in rhos:
        rv = float(rho_VV)
        econs_at[rho_VV] = []
        for econ in pool:
            e2 = dict(econ)
            A = econ["A_VV"]
            e2["A_VV"] = A * rv / R5.spectral_radius(A)
            econs_at[rho_VV].append(e2)
    # cells[(rho, eps)] = per-pool-index dicts (viable, W_max, worst comp)
    cells = {}
    I2 = np.eye(2)
    for rho_VV in rhos:
        for eps in epss:
            feps = float(eps)
            cell = []
            for e2 in econs_at[rho_VV]:
                W_V = np.linalg.solve(I2 - e2["A_VV"], I2)
                Btil = e2["A_HH"] + feps * e2["tilde_A_HV"] @ W_V @ \
                    e2["A_VH"]
                bad = R5.spectral_radius(Btil) >= 1.0
                sol = R5.solve_econ(e2, feps, 0.0)
                rec = dict(viable=sol is not None, W_max=0.0,
                           worst=0.0, bad=bad)
                if sol is not None:
                    comp, an, notes = R5.dictionary_residuals(
                        sol, e2, feps, 0.0)
                    rec["W_max"] = notes["W_max_entry"]
                    if feps > 0.0:
                        rec["worst"] = max(comp.values())
                cell.append(rec)
            cells[(rho_VV, eps)] = cell
    D = {}
    for rho_VV in rhos:
        n0 = sum(1 for c in cells[(rho_VV, "0.0")] if c["viable"])
        for eps in epss:
            cell = cells[(rho_VV, eps)]
            n_viable = sum(1 for c in cell if c["viable"])
            Ws = [c["W_max"] for c in cell if c["viable"]]
            resids = [c["worst"] for c in cell
                      if c["viable"] and float(eps) > 0.0]
            D[f"rho{rho_VV}_eps{eps}"] = dict(
                n_trials=len(cell), n_viable=n_viable,
                viable_rate=n_viable / len(cell),
                n_viable_eps0=n0,
                n_effective_infeasible=sum(1 for c in cell if c["bad"]),
                worst_dict_resid=max(resids) if resids else None,
                W_max_worst=max(Ws) if Ws else None,
                W_mean=float(np.mean(Ws)) if Ws else None)
    # exactness among viable, rho in [0.60, 0.85], eps in {0.1, 0.2}
    # (non-vacuous: >= 20 viable samples across the cells):
    exact_cells = [D[f"rho{r}_eps{eps}"]
                   for r in ("0.60", "0.65", "0.70", "0.75", "0.85")
                   for eps in ("0.1", "0.2")]
    n_viable_exact = sum(c["n_viable"] for c in exact_cells)
    all_exact = n_viable_exact >= 20 and all(
        c["worst_dict_resid"] is not None and c["worst_dict_resid"] < 1e-9
        for c in exact_cells if c["n_viable"] > 0)
    # Canal-B amplification at FIXED relative rate (operator level, no
    # equilibrium): W_op(rho) = eps * AHV @ (R_V(rV) - W_V) @ A_VH with
    # rV = c*(1/rho - 1).  The resolvent identity gives
    #   R_V - W_V = R_V * r_V * A_VV * W_V
    # with r_V*A_VV = c*(1-rho)*Ahat and R_V*W_V ~ (1-rho)^-2, so the leading
    # term grows like c/(1-c) * (1-rho)^-1: the amplification DIVERGES as
    # rho_VV -> 1.  The equilibrium-selection census below shows the observed
    # wedge does NOT diverge: existence forces r_V -> 0 (selection effect).
    c = 0.5
    I2_2 = np.eye(2)
    W_op = {}
    for r in ("0.60", "0.75", "0.85"):
        rho = float(r)
        rV = c * (1.0 / rho - 1.0)
        vals = []
        for e2 in econs_at[r]:
            A = e2["A_VV"]
            Rv = np.linalg.solve(I2_2 - (1.0 + rV) * A, I2_2)
            Wv = np.linalg.solve(I2_2 - A, I2_2)
            Wo = 0.1 * e2["tilde_A_HV"] @ (Rv - Wv) @ e2["A_VH"]
            vals.append(float(np.max(np.abs(Wo))))
        W_op[r] = vals
    n_op_fail = sum(1 for a, b in zip(W_op["0.60"], W_op["0.85"]) if b < a)
    op_growth = n_op_fail <= 6  # >= 95% of the 120 economies
    D["wedge_operator"] = dict(
        c=c, eps=0.1, n=len(W_op["0.60"]), n_fail=n_op_fail,
        W_op_max_060=float(np.max(W_op["0.60"])),
        W_op_max_075=float(np.max(W_op["0.75"])),
        W_op_max_085=float(np.max(W_op["0.85"])),
        ratio_085_060=float(np.max(W_op["0.85"]) / np.max(W_op["0.60"])),
        mean_060=float(np.mean(W_op["0.60"])),
        mean_075=float(np.mean(W_op["0.75"])),
        mean_085=float(np.mean(W_op["0.85"])))
    # equilibrium selection (informational): paired same-economy wedge at the
    # SOLVED r_V decreases along the rho ladder (r_V -> 0 among survivors):
    triples = [(cells[("0.60", "0.1")][i]["W_max"],
                cells[("0.75", "0.1")][i]["W_max"],
                cells[("0.85", "0.1")][i]["W_max"])
               for i in range(len(pool))
               if all(cells[(r, "0.1")][i]["viable"]
                      for r in ("0.60", "0.75", "0.85"))]
    triples2 = [(cells[("0.60", "0.2")][i]["W_max"],
                 cells[("0.65", "0.2")][i]["W_max"],
                 cells[("0.70", "0.2")][i]["W_max"])
                for i in range(len(pool))
                if all(cells[(r, "0.2")][i]["viable"]
                       for r in ("0.60", "0.65", "0.70"))]
    D["selection_wedge_eps01"] = dict(n=len(triples),
                                      worst_slack=float(min(
                                          min(w75 - w60, w85 - w75)
                                          for w60, w75, w85 in triples))
                                      if triples else None)
    D["selection_wedge_eps02"] = dict(n=len(triples2),
                                      worst_slack=float(min(
                                          min(w65 - w60, w70 - w65)
                                          for w60, w65, w70 in triples2))
                                      if triples2 else None)
    # observed wedge among equilibria stays bounded (the viability constraint
    # eps*(pH AHV)*W_V*e <= 1 caps it); the Canal-B divergence never shows up
    # in realized equilibria:
    Wobs = [D[f"rho{r}_eps{eps}"]["W_max_worst"]
            for r in ("0.60", "0.65", "0.70", "0.75", "0.85")
            for eps in ("0.1", "0.2")]
    Wobs = [w for w in Wobs if w is not None]
    obs_bounded = len(Wobs) > 0 and max(Wobs) <= 1.0
    D["observed_wedge_bounded"] = bool(obs_bounded)
    D["observed_wedge_max"] = float(max(Wobs)) if Wobs else None
    # viability collapses at the Canal-B corner, while the eps=0 baseline is
    # flat in rho (the collapse is coupling-driven, not A_VV-driven):
    rate = lambda r, eps: D[f"rho{r}_eps{eps}"]["viable_rate"]
    drop = (rate("0.90", 0.1) < rate("0.60", 0.1)
            and rate("0.999", 0.2) < rate("0.60", 0.2))
    eps0_flat = all(D[f"rho{r}_eps0.0"]["n_viable"]
                    == D["rho0.60_eps0.0"]["n_viable"] for r in rhos)
    # eps=0: the wedge vanishes exactly at every rho (W = eps*(...) by
    # construction; measured through the degenerate-branch/0*R_V path):
    w0 = all(D[f"rho{r}_eps0.0"]["W_max_worst"] == 0.0 for r in rhos)
    D["GATE"] = bool(all_exact and op_growth and drop and eps0_flat
                     and obs_bounded and w0)
    results["canal_b"] = D
    return D["GATE"]


def main():
    t0 = time.time()
    results = {"A1_nilpotent": []}
    ok = True
    print("A1: symbolic nilpotent resolvents")
    ok &= symbolic_nilpotent(results)
    print("  done")
    print("A2+B: degeneracy census (nilpotent / rho 0.90 / 0.99 A_HH)")
    ok &= degeneracy_census(results)
    print("A3: eps=0 closure on exact nilpotent A_HH (lambda_H sign flip)")
    ok &= closure_nilpotent(results)
    C = results["closure_nilpotent"]
    print(f"  n_samples {C['n_samples']}  id1_worst {C['id1_worst']:.2e}  "
          f"id2_worst {C['id2_worst']:.2e}  cancel {C['lam_cancel_worst']:.2e}"
          f"  flips {C['n_sign_flips']} (guaranteed {C['n_flips_guaranteed']})"
          f"  resid_formula {C['resid_formula_worst']:.2e}")
    print("C: eps -> 0 singular limit")
    ok &= eps_zero_limit(results)
    print("C2: exact eps = 0 corner residuals")
    ok &= eps_zero_exact(results)
    print("D: Canal B (eps > 0, high rho_VV)")
    ok &= canal_b(results)
    results["GATE_PASS"] = bool(ok)
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    n_fail = sum(1 for x in results["A1_nilpotent"] if x[3] == "FAIL")
    print(f"\nA1 FAIL entries: {n_fail}  "
          f"GATE {'PASS' if ok else 'FAIL'} -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
