r"""
Round 4, F1: exact identities L1-L4 on the effective economy, verified
symbolically (sympy, n=2) and numerically (n in {2,3}, against the F0
wage-advanced Convention-B reference solver).

Notation at an equilibrium of the canonical WA system (eta = 0, eps fixed):
  R_V = (I-(1+r_V)A_VV)^{-1},  W_V = (I-A_VV)^{-1}
  Bhat = A_HH + eps tilde_A_HV R_V A_VH       (price-side effective matrix)
  Btil = A_HH + eps tilde_A_HV W_V A_VH       (quantity-side)
  Wdg  = Bhat - Btil                          (monopoly wedge, >= 0)
  S_B  = (I-(1+r_H)Bhat)^{-1},  Mtil = (I-Btil)^{-1}
  g    = p_V A_VV R_V   (row),  m = tilde_A_HV R_V e  (column)

L1 (structural inheritance): Bhat >= Btil >= A_HH entrywise;
    rho((1+r_H)Bhat) < 1 and rho(Btil) < 1 at equilibrium (Hawkins-Simon,
    certified by positive solutions); S_B, Mtil entrywise > 0 under
    primitivity of A_HH.

L2/L3 (master resolvent identity, exact for any r_H, any matrices):
    S_B - Mtil = S_B [ (1+r_H) Bhat - Btil ] Mtil
               = r_H S_B Bhat Mtil + S_B Wdg Mtil
    (the epsilon=0 C/D and delta-sigma identities are corollaries of this
    pattern with Bhat = Btil = A_HH; the W-weighted correction terms are the
    new mixed content.)

L4 (rank-one response, linear basket b_H = b_min + pi_H alpha_H nu, nu =
    eta_compose): differentiating F1-F4 in pi_H gives
      pdot_V = eps pdot_H tilde_A_HV R_V + rdot_V g
      pdot_H = (rdot_H/(1+r_H)) p_H S_B + (1+r_H) rdot_V (g A_VH) S_B
    and the 2x2 system from F3-dot (pdot_H b_H = -alpha_H v, v = p_H nu) and
    F4-dot (pdot_V e = 0):
      [ u1                (1+r_H) u2  ] [ rdot_H/(1+r_H) ]   [ -alpha_H v ]
      [ eps phm           kappa       ] [ rdot_V         ] = [  0         ]
    with u1 = p_H S_B b_H, u2 = g A_VH S_B b_H, phm = p_H S_B m,
    kappa = eps (1+r_H) g A_VH S_B m + g e,  D2 = u1*kappa - (1+r_H)u2*eps*phm.
    Solution: rdot_V = alpha_H v eps phm / D2,
              rdot_H = -(1+r_H) alpha_H v kappa / D2.
    Sign: all of u1, u2, phm, kappa, g, m are >= 0 (and u1, phm, kappa > 0),
    so D2 > 0  =>  rdot_V > 0 and rdot_H < 0.

Checks:
  C-L1   entrywise/spectral inheritance         (numeric, 200 economies x 3 eps)
  C-L2   master identity residual               (numeric <= 1e-12 + sympy n=2)
  C-L4a  closed-form (rdot_H, rdot_V, pdot_H, pdot_V) vs central finite
         differences of the F0 solver, linear basket (agreement, h-sweep)
  C-L4b  sign census: D2 > 0 and the implied signs
  C-SYM  sympy: master identity + the WA cancellation
         p_H A_HH + p_H M_H/(1+r_H) = p_H/(1+r_H) used in the pdot_H derivation

Run: python3 26-round4-F1-identities.py [--n-econ 200] [--seed 777] [--skip-sympy]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

spec = importlib.util.spec_from_file_location(
    "f0dict", HERE / "25-round4-F0-dictionary.py")
f0 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f0)

EPS_BAND = (0.10, 0.15, 0.20)


# ---------------------------------------------------------------------------
# Equilibrium-level objects
# ---------------------------------------------------------------------------

def effective_objects(sol, econ, eps):
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    A_VH, tilde_A_HV = econ["A_VH"], econ["tilde_A_HV"]
    n_V, n_H = A_VV.shape[0], A_HH.shape[0]
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    r_V, r_H = sol["r_V"], sol["r_H"]
    R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    Bhat = A_HH + eps * tilde_A_HV @ R_V @ A_VH
    Btil = A_HH + eps * tilde_A_HV @ W_V @ A_VH
    Wdg = Bhat - Btil
    S_B = np.linalg.solve(I_H - (1.0 + r_H) * Bhat, I_H)
    Mtil = np.linalg.solve(I_H - Btil, I_H)
    g = sol["p_V"] @ A_VV @ R_V
    m = tilde_A_HV @ R_V @ np.ones(n_V)
    return dict(R_V=R_V, W_V=W_V, Bhat=Bhat, Btil=Btil, Wdg=Wdg,
                S_B=S_B, Mtil=Mtil, g=g, m=m, I_H=I_H, I_V=I_V)


def l4_closed_form(sol, econ, eps):
    """Closed-form (rdot_H, rdot_V, pdot_H, pdot_V) for the linear basket."""
    obj = effective_objects(sol, econ, eps)
    p_V, p_H, r_H = sol["p_V"], sol["p_H"], sol["r_H"]
    b_H = sol["b_H"]
    A_VH, tilde_A_HV = econ["A_VH"], econ["tilde_A_HV"]
    alpha_H = econ["alpha_H"]
    nu = econ["eta_compose"]
    S_B, g, m, R_V = obj["S_B"], obj["g"], obj["m"], obj["R_V"]

    v = float(p_H @ nu)
    u1 = float(p_H @ S_B @ b_H)
    u2 = float(g @ A_VH @ S_B @ b_H)
    phm = float(p_H @ S_B @ m)
    kappa = eps * (1.0 + r_H) * float(g @ A_VH @ S_B @ m) + float(g.sum())
    D2 = u1 * kappa - (1.0 + r_H) * u2 * eps * phm

    rdot_V = alpha_H * v * eps * phm / D2
    rdot_H_over = -alpha_H * v * kappa / D2          # = rdot_H/(1+r_H)
    rdot_H = (1.0 + r_H) * rdot_H_over
    pdot_H = rdot_H_over * (p_H @ S_B) + (1.0 + r_H) * rdot_V * (g @ A_VH @ S_B)
    pdot_V = eps * (pdot_H @ tilde_A_HV @ R_V) + rdot_V * g
    return dict(rdot_H=rdot_H, rdot_V=rdot_V, pdot_H=pdot_H, pdot_V=pdot_V,
                D2=D2, scalars=dict(v=v, u1=u1, u2=u2, phm=phm, kappa=kappa))


def finite_diff(econ, eps, h=1e-6):
    """Central finite differences of the F0 solver, linear basket."""
    kw = dict(eps=eps, eta=0.0, basket="linear")
    pi = econ["pi_H"]
    ep = {**econ, "pi_H": pi + h}
    em = {**econ, "pi_H": pi - h}
    sp = f0.solve_wa_convB(**{k: v for k, v in ep.items()}, **kw)
    sm = f0.solve_wa_convB(**{k: v for k, v in em.items()}, **kw)
    if sp is None or sm is None:
        return None
    return dict(
        rdot_H=(sp["r_H"] - sm["r_H"]) / (2 * h),
        rdot_V=(sp["r_V"] - sm["r_V"]) / (2 * h),
        pdot_H=(sp["p_H"] - sm["p_H"]) / (2 * h),
        pdot_V=(sp["p_V"] - sm["p_V"]) / (2 * h),
    )


def relerr(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return float(np.max(np.abs(a - b)) / max(np.max(np.abs(b)), 1e-10))


# ---------------------------------------------------------------------------
# Sympy block
# ---------------------------------------------------------------------------

def sympy_checks():
    import sympy as sp

    n = 2
    def msym(name):
        return sp.Matrix(n, n, lambda i, j: sp.Symbol(f"{name}{i}{j}", positive=True))

    r_H = sp.Symbol("r_H", positive=True)
    Bhat = msym("bh")
    Btil = msym("bt")
    I = sp.eye(n)
    S_B = (I - (1 + r_H) * Bhat).inv()
    Mtil = (I - Btil).inv()
    Wdg = Bhat - Btil
    lhs = S_B - Mtil
    rhs = r_H * S_B * Bhat * Mtil + S_B * Wdg * Mtil
    master_ok = sp.simplify(lhs - rhs) == sp.zeros(n, n)

    # WA cancellation used in the pdot_H derivation:
    # p_H A_HH + p_H (I-(1+r_H)A_HH)/(1+r_H) = p_H/(1+r_H)
    A = msym("a")
    p = sp.Matrix(1, n, lambda i, j: sp.Symbol(f"p{j}", positive=True))
    lhs2 = p * A + p * (I - (1 + r_H) * A) / (1 + r_H)
    rhs2 = p / (1 + r_H)
    cancel_ok = sp.simplify(lhs2 - rhs2) == sp.zeros(1, n)

    return dict(master_identity=bool(master_ok), wa_cancellation=bool(cancel_ok))


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=200)
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--skip-sympy", action="store_true")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    accepted, attempts = 0, 0
    worst = dict(L1_order=0.0, L1_spectral=0.0, L2_master=0.0,
                 L4_rdotH=0.0, L4_rdotV=0.0, L4_pdotH=0.0, L4_pdotV=0.0)
    D2_signs = {"pos": 0, "neg": 0}
    sign_implications_ok = 0
    sign_checked = 0
    l1_entrywise_violations = 0
    resolvent_positivity_violations = 0

    while accepted < args.n_econ and attempts < args.n_econ * 80:
        attempts += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        all_eps_ok = True
        per_eps = {}
        for eps in EPS_BAND:
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                all_eps_ok = False
                break
            per_eps[eps] = sol
        if not all_eps_ok:
            continue
        accepted += 1

        for eps, sol in per_eps.items():
            obj = effective_objects(sol, econ, eps)
            # --- L1
            if (obj["Bhat"] - obj["Btil"]).min() < -1e-14 or \
               (obj["Btil"] - econ["A_HH"]).min() < -1e-14:
                l1_entrywise_violations += 1
            sr1 = f0.spectral_radius((1.0 + sol["r_H"]) * obj["Bhat"])
            sr2 = f0.spectral_radius(obj["Btil"])
            worst["L1_spectral"] = max(worst["L1_spectral"], sr1, sr2)
            if obj["S_B"].min() <= 0 or obj["Mtil"].min() <= 0:
                resolvent_positivity_violations += 1
            # --- L2 master identity
            lhs = obj["S_B"] - obj["Mtil"]
            rhs = sol["r_H"] * obj["S_B"] @ obj["Bhat"] @ obj["Mtil"] \
                + obj["S_B"] @ obj["Wdg"] @ obj["Mtil"]
            worst["L2_master"] = max(worst["L2_master"],
                                     relerr(lhs, rhs))
            # --- L4 closed form vs finite differences
            cf = l4_closed_form(sol, econ, eps)
            fd = finite_diff(econ, eps)
            if fd is not None:
                worst["L4_rdotH"] = max(worst["L4_rdotH"],
                                        relerr(cf["rdot_H"], fd["rdot_H"]))
                worst["L4_rdotV"] = max(worst["L4_rdotV"],
                                        relerr(cf["rdot_V"], fd["rdot_V"]))
                worst["L4_pdotH"] = max(worst["L4_pdotH"],
                                        relerr(cf["pdot_H"], fd["pdot_H"]))
                worst["L4_pdotV"] = max(worst["L4_pdotV"],
                                        relerr(cf["pdot_V"], fd["pdot_V"]))
            # --- L4 sign census
            D2_signs["pos" if cf["D2"] > 0 else "neg"] += 1
            sign_checked += 1
            if cf["D2"] > 0 and cf["rdot_V"] > 0 and cf["rdot_H"] < 0:
                sign_implications_ok += 1

    out = dict(
        accepted=accepted, attempts=attempts,
        worst=worst,
        l1_entrywise_violations=l1_entrywise_violations,
        resolvent_positivity_violations=resolvent_positivity_violations,
        D2_signs=D2_signs,
        sign_implications_ok=f"{sign_implications_ok}/{sign_checked}",
        seed=args.seed,
    )
    if not args.skip_sympy:
        out["sympy"] = sympy_checks()

    gate = (accepted >= args.n_econ
            and worst["L2_master"] <= 1e-12
            and l1_entrywise_violations == 0
            and resolvent_positivity_violations == 0
            and worst["L1_spectral"] < 1.0
            and worst["L4_rdotH"] <= 5e-4   # finite-diff limited
            and worst["L4_rdotV"] <= 5e-4
            and worst["L4_pdotH"] <= 5e-4
            and worst["L4_pdotV"] <= 5e-4
            and D2_signs["neg"] == 0
            and out.get("sympy", {"master_identity": True,
                                  "wa_cancellation": True})["master_identity"]
            )
    out["GATE_PASS"] = bool(gate)
    path = HERE / "26-round4-F1-results.json"
    path.write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    print(f"\nGATE {'PASS' if gate else 'FAIL'} -> {path}")


if __name__ == "__main__":
    main()
