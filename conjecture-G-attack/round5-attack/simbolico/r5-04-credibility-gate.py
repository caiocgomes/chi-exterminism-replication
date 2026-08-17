r"""
r5-04-credibility-gate.py -- reproduce the historical artifacts and show they
DISAPPEAR in the canonical system.  Certifies that the pipeline DETECTS wrong
conventions (the residuals of the effective dictionary D1-D7 flag them).

Test A -- the -2.31 artifact (F1 with extra (1+r_V) + lambda_V normalization,
Convention A exogenous q_H; economy near_miss_C_2x2.json, best_obj=-2.308):
  A1  ORIGINAL buggy solver (git HEAD b2b6937, frozen as
      adversarial_search_original_b2b6937.py):  dchi/dpi_H = -2.308110...
      (reproduces the recorded best_obj to 1e-12).
  A2  CORRECTED solver (working tree adversarial_search.py, F1 fixed):
      dchi/dpi_H ~ +0.00026 > 0  -- the artifact is GONE.
  A3  canonical WA Convention-B solver (r5_common): dchi/dpi_H ~ +0.0007 > 0,
      dictionary D1-D7 residuals <= 1e-9.
  A4  detection fingerprints: the original-solver equilibrium violates the
      canonical dictionary at O(1) (D1/D2/D5/D6); a wrong_qH WA equilibrium
      violates D3 at (1-L_H) b_H.  A wrong_F1 WA equilibrium violates D1-D6.
      Canonical equilibrium satisfies all seven.

Test B -- the +2.67 artifact (epsilon=0 closure, q = M b without the L_H
factor; the +2.67 sign flip).  Canonical q = M L_H b cancels exactly under
the CORRECTED paper conventions (eps0-lambdaH-proof.md: wage-advanced price
equation p = (1+r) w l S, basket l M b = 1, endogenous wage
w = 1/[(1+r) l S b], rate r free in (0.05 r_max, 0.9 r_max)):
  B1  Identity 1: C/D = L_H [1 + w/((1+r_H) D)]           (exact)
  B2  Identity 2: delta * sigma_0 = v - w T                (exact)
  B3  lambda_H closed form: lam_raw == lam_closed < 0      (exact)
  B4  wrong q = M b: exact residual v (1 + w/((1+r_H)D)) (1 - 1/L_H)
      (derived from C_w = D + w/(1+r)); the sign flips for
      L_H > v(1 + w/((1+r)D))/(v - wT)  -- the +2.67 mechanism; count flips
      over samples and over guaranteed-above-threshold probes.
  B5  symbolic n=2 re-derivation of B1-B4.

Run: .venv/bin/python r5-04-credibility-gate.py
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
OUT = HERE / "r5-04-credibility-gate-results.json"


# ---------------------------------------------------------------------------
# Test A: the -2.31 artifact
# ---------------------------------------------------------------------------

def _near_miss_original_econ():
    """Original-solver Economy from near_miss_C_2x2.json (fields of
    adversarial_search_original_b2b6937.py)."""
    import adversarial_search_original_b2b6937 as orig
    econ, data = R5.load_near_miss()
    E = orig.Economy(
        A_VV=econ["A_VV"], A_HH=econ["A_HH"], A_VH=econ["A_VH"],
        tilde_A_HV=econ["tilde_A_HV"], tilde_l_V=econ["tilde_l_V"],
        l_H=econ["l_H"], b_min=econ["b_min"],
        eta_compose=econ["eta_compose"], q_H=econ["q_H"],
        q_V=np.array(data["q_V"]), lambda_V=float(data["lambda_V"]),
        alpha_H=econ["alpha_H"])
    return orig, E, data


def test_A(results):
    orig, E, data = _near_miss_original_econ()
    pi0 = float(data["pi_H_decoded"])
    eps0 = float(data["eps"])
    A = {"pi_H": pi0, "eps": eps0}

    # A1: original (buggy) solver
    d_orig, sp_, sm_ = orig.compute_dchi_dpi(E, 0.0, eps0, pi0)
    sol_o = orig.solve_full(E, 0.0, eps0, pi0)
    A["A1_orig_dchi"] = d_orig
    A["A1_orig_chi"] = sol_o["chi"]
    A["A1_orig_rV"] = sol_o["r_V"]
    A["A1_orig_rH"] = sol_o["r_H"]
    A["A1_reproduces_best_obj"] = (
        d_orig is not None
        and abs(d_orig - float(data["best_obj"])) < 1e-6)

    # A2: corrected solver (working tree) -- same economy
    try:
        sys.path.insert(0, str(HERE.parents[2] / "adversarial-search"))
        import adversarial_search as corr
        d_corr, _, _ = corr.compute_dchi_dpi(E, 0.0, eps0, pi0)
        A["A2_corrected_dchi"] = d_corr
        A["A2_positive"] = d_corr is not None and d_corr > 0
    except Exception as exc:
        A["A2_exc"] = str(exc)
        A["A2_positive"] = False

    # A3: canonical WA Convention-B solver
    e0 = _near_miss_econ_dict()
    e0["pi_H"] = pi0
    sol_c = R5.solve_econ(dict(e0), eps0, 0.0)
    A["A3_canonical_solved"] = sol_c is not None
    if sol_c is not None:
        h = 1e-4
        s_p = R5.solve_econ({**e0, "pi_H": pi0 + h}, eps0, 0.0)
        s_m = R5.solve_econ({**e0, "pi_H": pi0 - h}, eps0, 0.0)
        if s_p is not None and s_m is not None:
            A["A3_canonical_dchi"] = (s_p["chi"] - s_m["chi"]) / (2 * h)
            A["A3_positive"] = A["A3_canonical_dchi"] > 0
        comp, an, notes = R5.dictionary_residuals(sol_c, e0, eps0, 0.0)
        A["A3_dict_resid_max"] = max(comp.values())
        A["A3_dict_all_leq_1e-9"] = all(v <= 1e-9 for v in comp.values())

    # A4: detection fingerprints (WA solver under wrong conventions)
    e0 = _near_miss_econ_dict()
    e0["pi_H"] = pi0
    sol_wf = R5.solve_econ({**e0}, eps0, 0.0, conv="wrong_F1")
    A["A4_wrongF1_solved"] = sol_wf is not None
    if sol_wf is not None:
        comp, an, notes = R5.dictionary_residuals(
            sol_wf, e0, eps0, 0.0, conv="wrong_F1")
        A["A4_wrongF1_fails_D1D2D5D6"] = (
            comp["D1"] > 1e-9 and comp["D2"] > 1e-9
            and comp["D5"] > 1e-9 and comp["D6"] > 1e-9)
        A["A4_wrongF1_resid"] = {k: float(v) for k, v in comp.items()}
    sol_wq = R5.solve_econ({**e0}, eps0, 0.0, conv="wrong_qH")
    A["A4_wrongQH_solved"] = sol_wq is not None
    if sol_wq is not None:
        comp, an, notes = R5.dictionary_residuals(
            sol_wq, e0, eps0, 0.0, conv="wrong_qH")
        A["A4_wrongQH_fails_D3_only"] = (
            comp["D3"] > 1e-9 and comp["D1"] <= 1e-9 and comp["D2"] <= 1e-9
            and comp["D4"] <= 1e-9 and comp["D5"] <= 1e-9
            and comp["D6"] <= 1e-9 and comp["D7"] <= 1e-9)
        A["A4_wrongQH_resid"] = {k: float(v) for k, v in comp.items()}
        LH = float(R5.load_near_miss()[0]["l_H"]
                   @ R5.load_near_miss()[0]["q_H"])
        A["A4_wrongQH_D3_formula"] = float(
            np.max(np.abs((1 - LH) * e0["b_min"])))

    # detection on the ORIGINAL solver's own equilibrium (canonical dict)
    e_orig = _near_miss_econ_dict()
    e_orig["pi_H"] = pi0
    try:
        sol_orig = dict(p_V=sol_o["p_V"], p_H=sol_o["p_H"],
                        r_V=sol_o["r_V"], r_H=sol_o["r_H"],
                        q_H=E.q_H, q_V=E.q_V, b_H=sol_o["b_H"],
                        Sigma_V=sol_o["Sigma_V"], Sigma_H=sol_o["Sigma_H"])
        comp, an, notes = R5.dictionary_residuals(sol_orig, e_orig, eps0, 0.0)
        A["A4_orig_solver_violates_dict"] = max(comp.values()) > 1e-9
        A["A4_orig_solver_resid"] = {k: float(v) for k, v in comp.items()}
    except Exception as exc:
        A["A4_orig_solver_exc"] = str(exc)

    A["GATE_A"] = bool(
        A.get("A1_reproduces_best_obj")
        and A.get("A2_positive")
        and A.get("A3_positive", False)
        and A.get("A3_dict_all_leq_1e-9", False)
        and A.get("A4_wrongF1_fails_D1D2D5D6", False)
        and A.get("A4_wrongQH_fails_D3_only", False)
        and A.get("A4_orig_solver_violates_dict", False))
    results["test_A"] = A
    return A["GATE_A"]


def _near_miss_econ_dict():
    econ, _ = R5.load_near_miss()
    e = {k: v for k, v in econ.items() if k not in ("lambda_V", "q_H")}
    e["L_H"] = float(econ["l_H"] @ econ["q_H"])
    return e


# ---------------------------------------------------------------------------
# Test B: the +2.67 artifact (epsilon = 0 closure)
# ---------------------------------------------------------------------------

def _closure_sample(rng, n):
    """Random eps=0 closure economy under the paper's conventions
    (eps0-lambdaH-proof.md, corrected 2026-05-04):
      price eq.  p = (1+r) w l S            (wage-advanced)
      basket     l M b = 1                  (L_H = l q consistency)
      wage       w = 1 / [(1+r) l S b]      (endogenous, Remark 1.1)
      rate       r uniform in (0.05 r_max, 0.9 r_max)   [free parameter]
    Returns primitives + the Sraffa objects (S, p, w)."""
    for _ in range(200):
        A_raw = 0.05 + rng.random((n, n))
        rho = float(np.max(np.abs(np.linalg.eigvals(A_raw))).real)
        if not (0 < rho < 1):
            continue
        A = A_raw * (rng.uniform(0.15, 0.85) / rho)
        rho = float(np.max(np.abs(np.linalg.eigvals(A))).real)
        if not (0 < rho < 1):
            continue
        r_max = 1.0 / rho - 1.0
        r = rng.uniform(0.05, 0.9) * r_max
        l = 0.2 + rng.random(n)
        eta = 0.3 + rng.random(n)
        M = np.linalg.inv(np.eye(n) - A)
        b = 0.2 + rng.random(n)
        b = b / float(l @ M @ b)              # l M b = 1
        S = np.linalg.inv(np.eye(n) - (1 + r) * A)
        w = 1.0 / ((1.0 + r) * float(l @ S @ b))   # endogenous wage
        p = (1 + r) * w * (l @ S)
        if (p <= 0).any():
            continue
        return dict(A=A, l=l, eta=eta, M=M, b=b, r=r, w=w, S=S, p=p)
    return None


def test_B(results):
    rng = np.random.default_rng(424242)
    B = {"n_samples": 0, "n_solved": 0,
         "id1_worst": 0.0, "id2_worst": 0.0,
         "lam_cancel_worst": 0.0, "lam_closed_max": -np.inf,
         "wrong_residual_formula_worst": 0.0, "n_sign_flips": 0,
         "n_flips_guaranteed": 0, "flip_example": None}
    for n in (2, 3):
        for _ in range(400):
            B["n_samples"] += 1
            s = _closure_sample(rng, n)
            if s is None:
                continue
            A, l, eta, M, b, r, w, S, p = (s["A"], s["l"], s["eta"], s["M"],
                                           s["b"], s["r"], s["w"], s["S"],
                                           s["p"])
            delta = r / (1 + r)
            v = float(p @ eta)
            T = float(l @ M @ eta)
            sigma0 = float(p @ M @ eta)
            D = float(p @ A @ S @ b)
            if D <= 0:
                continue
            LH = rng.uniform(0.5, 3.0)
            q = M @ (LH * b)                    # canonical: L_H present
            C1 = float(p @ q) / (1 + r) ** 2
            C2 = delta * float(p @ A @ S @ q)
            Cnum = C1 + C2
            id1 = abs(Cnum / D - LH * (1 + w / ((1 + r) * D)))
            id2 = abs(delta * sigma0 - (v - w * T))
            lam_raw = -(Cnum / D) * v / LH + delta * sigma0
            lam_closed = -w * (v / ((1 + r) * D) + T)
            B["id1_worst"] = max(B["id1_worst"], id1)
            B["id2_worst"] = max(B["id2_worst"], id2)
            B["lam_cancel_worst"] = max(B["lam_cancel_worst"],
                                        abs(lam_raw - lam_closed))
            B["lam_closed_max"] = max(B["lam_closed_max"], lam_closed)
            B["n_solved"] += 1
            # wrong q = M b: the +2.67 mechanism.  With C_w = D + w/(1+r)
            # (steps 3+5 of eps0-lambdaH-proof.md), the exact residual is
            #   lam_w - lam_closed = v (1 + w/((1+r)D)) (1 - 1/L_H)
            # (the +v*x term in -lam_closed must be kept).  The flip
            # condition is lam_w > 0  <=>  L_H > v(1+x)/(v - wT), and
            # v - wT = delta*sigma_0 > 0 for r > 0.
            q_w = M @ b
            C1w = float(p @ q_w) / (1 + r) ** 2
            C2w = delta * float(p @ A @ S @ q_w)
            Cnum_w = C1w + C2w
            lam_w = -(Cnum_w / D) * v / LH + delta * sigma0
            resid_pred = v * (1 + w / ((1 + r) * D)) * (1 - 1 / LH)
            B["wrong_residual_formula_worst"] = max(
                B["wrong_residual_formula_worst"], abs((lam_w - lam_closed)
                                                       - resid_pred))
            if lam_w > 0:
                B["n_sign_flips"] += 1
                if B["flip_example"] is None:
                    B["flip_example"] = dict(n=n, LH=LH, lam_w=lam_w,
                                             lam_closed=lam_closed,
                                             resid_pred=resid_pred, v=v,
                                             w=w, r=r, D=D)
            # guaranteed-flip probe: SAME wrong q (scale-1 M b), denominator
            # L_H set above the threshold L* = v(1+x)/(v-wT); then
            # lam_w(L*) = (v - wT)/2 > 0 by construction.
            den = v - w * T
            if den > 0:
                Lstar = v * (1 + w / ((1 + r) * D)) / den
                if np.isfinite(Lstar) and Lstar > 0:
                    LHh = 2.0 * Lstar
                    lam_wh = -(Cnum_w / D) * v / LHh + delta * sigma0
                    if lam_wh > 0:
                        B["n_flips_guaranteed"] += 1
    B["GATE_B1_identities"] = (B["id1_worst"] < 1e-9
                               and B["id2_worst"] < 1e-9)
    B["GATE_B2_cancellation"] = (B["lam_cancel_worst"] < 1e-9
                                 and B["lam_closed_max"] < 0)
    B["GATE_B3_wrong_residual"] = B["wrong_residual_formula_worst"] < 1e-9
    B["GATE_B4_artifact_flips"] = (B["n_sign_flips"] > 0
                                   and B["n_flips_guaranteed"] > 0)
    B["GATE_B"] = bool(B["GATE_B1_identities"] and B["GATE_B2_cancellation"]
                       and B["GATE_B3_wrong_residual"]
                       and B["GATE_B4_artifact_flips"])
    results["test_B"] = B
    return B["GATE_B"]


# ---------------------------------------------------------------------------
# B5: symbolic n=2 re-derivation of the identities + wrong residual formula
# ---------------------------------------------------------------------------

def test_B_symbolic(results):
    """n=2 symbolic: Id1, Id2, closed form, and the wrong-qH residual
    formula v (1 + w/((1+r)D)) (1 - 1/L_H)."""
    n = 2
    A = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"c{i}{j}"))
    lH = sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"l{i}"))
    bH = sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"b{i}"))
    eta = sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"e{i}"))
    rH, w = sp.symbols("rH w", positive=True)
    LH = sp.Symbol("LH", positive=True)
    I = sp.eye(n)
    S = (I - (1 + rH) * A).inv()
    M = (I - A).inv()
    pH = (1 + rH) * w * lH.T * S
    delta = rH / (1 + rH)
    # basket constraints (linear in b): l M b = 1 and p b = w
    con1 = (lH.T * M * bH)[0] - 1
    con2 = (pH * bH)[0] - w
    bsol = sp.linsolve([con1, con2], [bH[0], bH[1]])
    b0, b1 = list(bsol)[0]
    bH = bH.subs({bH[0]: b0, bH[1]: b1})
    v = (pH * eta)[0]
    T = (lH.T * M * eta)[0]
    sigma0 = (pH * M * eta)[0]
    D = (pH * A * S * bH)[0]
    q = M * LH * bH
    C1 = (pH * q)[0] / (1 + rH) ** 2
    C2 = delta * (pH * A * S * q)[0]
    Cnum = C1 + C2

    def zero(name, expr):
        e = sp.together(expr)
        flat = [sp.cancel(x) for x in (list(e) if isinstance(
            e, sp.MatrixBase) else [e])]
        bad = [x for x in flat if x != 0]
        results["test_B_symbolic"].append(
            (name, "OK" if not bad else "FAIL", len(bad)))
        return not bad

    ok = True
    ok &= zero("Id1_C_over_D", Cnum / D - LH * (1 + w / ((1 + rH) * D)))
    ok &= zero("Id2_delta_sigma0", delta * sigma0 - (v - w * T))
    lam_raw = -(Cnum / D) * v / LH + delta * sigma0
    lam_closed = -w * (v / ((1 + rH) * D) + T)
    ok &= zero("closed_form", sp.together(lam_raw - lam_closed))
    # wrong q = M b (no LH): residual formula
    q_w = M * bH
    C1w = (pH * q_w)[0] / (1 + rH) ** 2
    C2w = delta * (pH * A * S * q_w)[0]
    Cnum_w = C1w + C2w
    lam_w = -(Cnum_w / D) * v / LH + delta * sigma0
    resid = lam_w - lam_closed
    pred = v * (1 + w / ((1 + rH) * D)) * (1 - 1 / LH)
    ok &= zero("wrong_qH_residual_formula", sp.together(resid - pred))
    results["test_B_symbolic_GATE"] = ok
    return ok


def main():
    t0 = time.time()
    results = {"test_B_symbolic": []}
    ok = True
    print("Test A: the -2.31 artifact (original vs corrected vs canonical)")
    try:
        ok &= test_A(results)
        print(f"  GATE_A = {results['test_A'].get('GATE_A')}")
        for k in ("A1_orig_dchi", "A2_corrected_dchi", "A3_canonical_dchi",
                  "A4_wrongF1_fails_D1D2D5D6", "A4_wrongQH_fails_D3_only"):
            if k in results["test_A"]:
                print(f"    {k} = {results['test_A'][k]}")
    except Exception as e:
        ok = False
        results["test_A_exc"] = str(e)
        print(f"  EXCEPTION {e}")
    print("Test B: the +2.67 artifact (eps=0 closure, q = M b vs M L_H b)")
    try:
        ok &= test_B(results)
        B = results["test_B"]
        print(f"  GATE_B = {B.get('GATE_B')}  "
              f"n_solved = {B['n_solved']}  sign_flips = {B['n_sign_flips']}"
              f"  flips_guaranteed = {B['n_flips_guaranteed']}")
        print(f"    id1_worst = {B['id1_worst']:.2e}  "
              f"id2_worst = {B['id2_worst']:.2e}  "
              f"lam_cancel_worst = {B['lam_cancel_worst']:.2e}")
        print(f"    wrong_resid_formula_worst = "
              f"{B['wrong_residual_formula_worst']:.2e}")
    except Exception as e:
        ok = False
        results["test_B_exc"] = str(e)
        print(f"  EXCEPTION {e}")
    print("Test B5: symbolic n=2 re-derivation")
    try:
        ok &= test_B_symbolic(results)
        print(f"  GATE_B5 = {results['test_B_symbolic_GATE']}")
    except Exception as e:
        ok = False
        results["test_B_symbolic_exc"] = str(e)
        print(f"  EXCEPTION {e}")
    results["GATE_PASS"] = bool(ok)
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    print(f"\nGATE {'PASS' if ok else 'FAIL'} -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
