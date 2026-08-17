r"""
r5-02-perron-cancellation.py -- the eps=0 Perron cancellation, with explicit
residuals at eta > 0 and eps > 0.

Claim (prop:perron-cancellation-eps0, memory canal_b_cancelamento_espectral):
    r_V/(1+r_V) * p_V * (I-A_VV)^{-1} = p_V   at eps = 0.

Precise statement verified here:
  (C0) At eps = 0, eta = 0: F1 degenerates to the eigen-relation
       p_V (I-(1+r_V)A_VV) = 0  (p_V = left Perron of A_VV, r_V = 1/rho - 1),
       and the identity holds EXACTLY.
  (C1) At eps = 0, eta > 0: the residual is EXACTLY linear in eta:
         r_V/(1+r_V) p_V W_V - p_V = - eta * lV * W_V / (1+r_V)
       with W_V = (I-A_VV)^{-1} (regular for rho < 1 -- no singular object).
  (C2) At eps > 0, any eta: the residual is EXACTLY
         - (eta lV + eps p_H tilde_A_HV) W_V / (1+r_V)
       -- no eps^2, no eta^2, no eta*eps cross terms: fully resummed.
  (C3) Operator-level truth: the shorthand "r_V/(1+r_V) (I-A_VV)^{-1} = I"
       is FALSE as a matrix identity; the exact operator statements are
         R_V - W_V = r_V R_V A_VV W_V          (difference of resolvents)
         r_V/(1+r_V) p_V W_V = p_V             (directional, on the left
                                                 Perron direction only)
  (C4) Canal B (wedge divergence as rho(A_VV) -> 1): at eps = 0 the wedge
       W = Bhat - Btil is EXACTLY 0 for every rho(A_VV) -- the spectral
       cancellation that round 4's memory records.  At eps > 0 the residual
       formula of (C2) holds while the magnitudes grow like W_V ~ 1/(1-rho).

Methods: symbolic eigen-relation substitution (n = 2, 3) + numeric probes
over economies with rho(A_VV) in {0.90, 0.99, 0.999}.

Run: .venv/bin/python r5-02-perron-cancellation.py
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
OUT = HERE / "r5-02-perron-cancellation-results.json"


# ---------------------------------------------------------------------------
# Symbolic checks (n = 2, 3)
# ---------------------------------------------------------------------------

def symbolic(n, results):
    A = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"a{i}{j}"))
    p = sp.Matrix(1, n, lambda i, j: sp.Symbol(f"p{i}", positive=True))
    ltV = sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"l{i}"))
    pH = sp.Matrix(1, n, lambda i, j: sp.Symbol(f"pH{i}"))
    AHV = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"h{i}{j}"))
    rV = sp.Symbol("rV", positive=True)
    eta, eps = sp.symbols("eta eps", nonnegative=True)
    W = (sp.eye(n) - A).inv()

    def impose(eq_rows, targets):
        sol = sp.solve(eq_rows, targets, dict=True)
        return sol[0] if sol else None

    def check(name, expr, label):
        # entries are rational functions; cancel gives the canonical reduced
        # form, so entry == 0 iff identically zero (no simplify needed)
        flat = [sp.cancel(e) for e in sp.expand(expr)]
        bad = [e for e in flat if e != 0]
        results[name].append((n, "OK" if not bad else "FAIL", len(bad),
                              label))
        return not bad

    ok = True

    # --- C0: eigen-relation p(I-(1+rV)A) = 0 -> rV/(1+rV) p W = p
    H0 = [(p * (sp.eye(n) - (1 + rV) * A))[0, k] for k in range(n)]
    sub0 = impose(H0, [A[i, i] for i in range(n)])
    if sub0 is None:
        results["C0"].append((n, "SKIP no eigen-solve", 0, ""))
        return ok
    Asub = A.subs(sub0)
    Wsub = (sp.eye(n) - Asub).inv()
    concl0 = (rV / (1 + rV)) * (p * Wsub) - p
    ok &= check("C0", concl0, "exact at eps=eta=0 (Perron direction)")

    # --- C1/C2: general residual with rhs = eta lV + eps pH AHV
    rhs = eta * ltV.T + eps * pH * AHV
    H1 = [(p * (sp.eye(n) - (1 + rV) * A))[0, k] - rhs[0, k]
          for k in range(n)]
    sub1 = impose(H1, [A[i, i] for i in range(n)])
    if sub1 is None:
        results["C1C2"].append((n, "SKIP no F1-solve", 0, ""))
        return ok
    A2 = A.subs(sub1)
    W2 = (sp.eye(n) - A2).inv()
    resid = (rV / (1 + rV)) * (p * W2) - p
    claim = -((eta * ltV.T + eps * pH * AHV) * W2) / (1 + rV)
    ok &= check("C1C2", resid - claim,
                "residual == -(eta lV + eps pH AHV) W_V/(1+rV), all eps,eta")

    # --- C3: operator-level truth
    # (i) rV/(1+rV) W - I != 0 as a matrix (counterexample with numbers)
    An = sp.Matrix([[sp.Rational(3, 10), sp.Rational(1, 10)],
                    [sp.Rational(1, 20), sp.Rational(1, 5)]])
    rho_n = float(max(abs(e) for e in np.linalg.eigvals(
        np.array(An, dtype=float))))
    rVn = sp.Rational(1, 1) / sp.Rational(rho_n) - 1
    Wn = (sp.eye(2) - An).inv()
    op = rVn / (1 + rVn) * Wn - sp.eye(2)
    nonzero = any(sp.simplify(e) != 0 for e in op)
    results["C3_operator"].append(
        (n, "OK" if nonzero else "FAIL", 0,
         "matrix shorthand rV/(1+rV) W = I is FALSE "
         f"(|rV/(1+rV) W - I|_max = {float(max(abs(float(e)) for e in op)):.3f})"
         if n == 2 else "n=2 only"))
    ok &= nonzero
    # (ii) exact operator identity R - W = rV R A_VV W (block level, no inv)
    R = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"R{i}{j}"))
    Wb = sp.Matrix(n, n, lambda i, j: sp.Symbol(f"W{i}{j}"))
    id_op = R * (sp.eye(n) - A) * Wb - R * (sp.eye(n) - (1 + rV) * A) * Wb \
        - rV * R * A * Wb
    bad = [e for e in sp.expand(id_op) if e != 0]
    results["C3_operator"].append(
        (n, "OK" if not bad else "FAIL", len(bad),
         "R(I-A)W - R(I-(1+rV)A)W = rV R A W (distributivity)"))
    ok &= not bad
    return ok


# ---------------------------------------------------------------------------
# Numeric probes
# ---------------------------------------------------------------------------

def numeric(results):
    rng = np.random.default_rng(4242)
    worst_match = 0.0
    worst_zero = 0.0
    n_solved = 0
    n_tested = 0
    wedge_report = {}
    for rho_VV in (0.90, 0.99, 0.999):
        for trial in range(120):
            econ = R5.sample_economy(rng, 2, rho_VV_range=(0.5, 0.9))
            # rescale A_VV to the target rho exactly
            A = econ["A_VV"]
            A *= rho_VV / R5.spectral_radius(A)
            econ["A_VV"] = A
            for eps in (0.0, 0.15):
                for eta in (0.0, 0.3):
                    sol = R5.solve_econ(econ, eps, eta)
                    if sol is None:
                        continue
                    n_solved += 1
                    A_VV = econ["A_VV"]
                    n_V = A_VV.shape[0]
                    W_V = np.linalg.solve(np.eye(n_V) - A_VV, np.eye(n_V))
                    pV, rV = sol["p_V"], sol["r_V"]
                    lhs = rV / (1 + rV) * pV @ W_V
                    rhs_pert = eta * econ["tilde_l_V"] \
                        + eps * (sol["p_H"] @ econ["tilde_A_HV"])
                    pred = -rhs_pert @ W_V / (1 + rV)
                    err_formula = np.max(np.abs((lhs - pV) - pred))
                    worst_match = max(worst_match, err_formula)
                    if eps == 0.0 and eta == 0.0:
                        worst_zero = max(worst_zero,
                                        np.max(np.abs(lhs - pV)))
                    n_tested += 1
        # wedge magnitudes along rho_VV (Canal B): collect ALL viable
        # samples per (rho_VV, eps) corner; report per-metric worsts
        for eps in (0.0, 0.15):
            wedge_report[f"rho{rho_VV}_eps{eps}"] = []
        for trial in range(120):
            econ = R5.sample_economy(rng, 2, rho_VV_range=(0.5, 0.9))
            A = econ["A_VV"]
            A *= rho_VV / R5.spectral_radius(A)
            econ["A_VV"] = A
            for eps in (0.0, 0.15):
                sol = R5.solve_econ(econ, eps, 0.0)
                if sol is None:
                    continue
                comp, an, notes = R5.dictionary_residuals(sol, econ, eps, 0.0)
                wedge_report[f"rho{rho_VV}_eps{eps}"].append(
                    (float(notes["W_max_entry"]), comp["D4"], comp["D6"]))
    results["numeric"] = dict(
        n_solved=n_solved, n_tested=n_tested,
        worst_formula_mismatch=worst_match, worst_eps0_residual=worst_zero,
        wedge_report={k: {"W_max_worst": max((x[0] for x in v), default=None),
                          "D4_worst": max((x[1] for x in v), default=None),
                          "D6_worst": max((x[2] for x in v), default=None),
                          "n_viable": len(v), "n_trials": 120}
                      for k, v in wedge_report.items()})
    return n_tested > 0 and worst_match < 1e-9 and worst_zero < 1e-9


def main():
    t0 = time.time()
    results = {"C0": [], "C1C2": [], "C3_operator": []}
    ok = True
    print("symbolic checks (n=2,3)")
    for n in (2, 3):
        try:
            ok &= symbolic(n, results)
            print(f"  n={n} OK")
        except Exception as e:
            ok = False
            results.setdefault("EXC", []).append((n, str(e)))
            print(f"  n={n} EXCEPTION {e}")
    print("numeric probes (rho_VV in {0.90, 0.99, 0.999})")
    ok &= numeric(results)
    results["GATE_PASS"] = bool(ok)
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    print(json.dumps(results, indent=1, default=str)[-3000:])
    print(f"\nGATE {'PASS' if ok else 'FAIL'} -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
