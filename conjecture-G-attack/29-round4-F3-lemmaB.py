r"""
Round 4, F3: Lemma B(eps) reduction on the effective economy — numerical
verification of the identity chain and census of the residual term Delta.

Derivation (transfer of thm:lambdaH-b-eigenvalue to the band, see
29-round4-F3-lemmaB.md). Per-unit-c derivative along b = b_min + c eta_c,
at an equilibrium of the canonical WA Convention-B system (eta = 0,
eps fixed in the band):

  d(Sigma_H/L_H)/dc  =  -(Ttil + Omega_eta)  -  v * Delta / D2          (*)

with (all evaluated at equilibrium):
  v       = p_H nu                  (nu = eta_compose direction)
  Ttil    = l_H Mtil nu             > 0
  Omega_eta = p_H W Mtil nu         >= 0
  Omega_b = p_H S_B W Mtil b_H      >= 0
  u1      = p_H S_B b_H             > 0
  u2      = g A_VH S_B b_H          >= 0      g = p_V A_VV R_V
  phm     = p_H S_B m               > 0       m = tilde_A_HV R_V e
  kappa   = eps (1+r_H) g A_VH S_B m + g.e
  D2      = u1 kappa - (1+r_H) u2 eps phm     (> 0, F1 census)
  Delta   = eps phm (g A_VH Mtil b_H)
            + eps (1+r_H) [ phm (g A_VH S_B W Mtil b_H)
                            - (g A_VH S_B m)(p_H S_B W Mtil b_H) ]
            - (g.e) Omega_b

Identity chain checked:
  I-1 (mixed series): r_H S_B Mtil = (1+r_H) S_B - Mtil - (1+r_H) S_B W Mtil
  I-2 (mixed delta-sigma): delta p_H Mtil nu = v - Ttil - Omega_eta
  I-3 (bracket collapse): p_H Mtil b/(1+r_H) + delta p_H S_B Mtil b
                          = u1 - Omega_b
  (*) full reduction vs closed_dots Sdot_H from F2 (relation:
      Sdot_H per-unit-pi = alpha_H L_H * d(Sigma_H/L_H)/dc)

Census of Delta: sign, decomposition (positive term, exchange term,
negative term), and the dominance margin
  Mrg := (Ttil + Omega_eta) + v Delta / D2   ( > 0 <=> Lemma B ).

Run: python3 29-round4-F3-lemmaB.py [--n-econ 800] [--seed 555] [--adversarial]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f2b = _load("f2sharp", "28-round4-F2b-sharpness.py")

EPS_BAND = (0.10, 0.15, 0.20)


def lemmaB_objects(sol, econ, eps):
    obj = f1.effective_objects(sol, econ, eps)
    p_V, p_H, r_H = sol["p_V"], sol["p_H"], sol["r_H"]
    b_H = sol["b_H"]
    A_VV, A_VH, tilde_A_HV = econ["A_VV"], econ["A_VH"], econ["tilde_A_HV"]
    l_H = econ["l_H"]
    nu = econ["eta_compose"]
    S_B, Mtil, W, R_V = obj["S_B"], obj["Mtil"], obj["Wdg"], obj["R_V"]
    g = p_V @ A_VV @ R_V
    m = tilde_A_HV @ R_V @ np.ones(A_VV.shape[0])
    delta = r_H / (1.0 + r_H)

    v = float(p_H @ nu)
    Ttil = float(l_H @ Mtil @ nu)
    Om_eta = float(p_H @ W @ Mtil @ nu)
    Om_b = float(p_H @ S_B @ W @ Mtil @ b_H)
    u1 = float(p_H @ S_B @ b_H)
    u2 = float(g @ A_VH @ S_B @ b_H)
    phm = float(p_H @ S_B @ m)
    ge = float(g.sum())
    kappa = eps * (1.0 + r_H) * float(g @ A_VH @ S_B @ m) + ge
    D2 = u1 * kappa - (1.0 + r_H) * u2 * eps * phm

    term_pos = eps * phm * float(g @ A_VH @ Mtil @ b_H)
    exch = eps * (1.0 + r_H) * (
        phm * float(g @ A_VH @ S_B @ W @ Mtil @ b_H)
        - float(g @ A_VH @ S_B @ m) * Om_b)
    term_neg = -ge * Om_b
    Delta = term_pos + exch + term_neg

    dSHLH_dc = -(Ttil + Om_eta) - v * Delta / D2
    margin = (Ttil + Om_eta) + v * Delta / D2

    return dict(v=v, Ttil=Ttil, Om_eta=Om_eta, Om_b=Om_b, u1=u1, u2=u2,
                phm=phm, ge=ge, kappa=kappa, D2=D2,
                term_pos=term_pos, exch=exch, term_neg=term_neg, Delta=Delta,
                dSHLH_dc=dSHLH_dc, margin=margin,
                S_B=S_B, Mtil=Mtil, W=W, delta=delta)


def identity_checks(sol, econ, eps):
    ob = lemmaB_objects(sol, econ, eps)
    obj = f1.effective_objects(sol, econ, eps)
    p_H, r_H, b_H = sol["p_H"], sol["r_H"], sol["b_H"]
    nu = econ["eta_compose"]
    S_B, Mtil, W = obj["S_B"], obj["Mtil"], obj["Wdg"]
    n_H = econ["A_HH"].shape[0]
    I = np.eye(n_H)
    delta = r_H / (1.0 + r_H)

    res = {}
    # I-1 mixed series (matrix identity)
    lhs = r_H * S_B @ Mtil
    rhs = (1.0 + r_H) * S_B - Mtil - (1.0 + r_H) * S_B @ W @ Mtil
    res["I1"] = f1.relerr(lhs, rhs)
    # I-2 mixed delta-sigma
    lhs2 = delta * float(p_H @ Mtil @ nu)
    rhs2 = ob["v"] - ob["Ttil"] - ob["Om_eta"]
    res["I2"] = abs(lhs2 - rhs2) / max(abs(rhs2), 1e-12)
    # I-3 bracket collapse
    lhs3 = float(p_H @ Mtil @ b_H) / (1.0 + r_H) \
        + delta * float(p_H @ S_B @ Mtil @ b_H)
    rhs3 = ob["u1"] - ob["Om_b"]
    res["I3"] = abs(lhs3 - rhs3) / max(abs(rhs3), 1e-12)
    # (*) full reduction vs F2 closed form
    cd = f2.closed_dots(sol, econ, eps)
    pred_Sdot_H = econ["alpha_H"] * econ["L_H"] * ob["dSHLH_dc"]
    res["full"] = abs(pred_Sdot_H - cd["Sdot_H"]) / max(abs(cd["Sdot_H"]), 1e-12)
    return res, ob


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=800)
    ap.add_argument("--seed", type=int, default=555)
    ap.add_argument("--adversarial", action="store_true",
                    help="use the F2b adversarial corner sampler")
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    worst_id = dict(I1=0.0, I2=0.0, I3=0.0, full=0.0)
    n_eq = 0
    delta_neg = 0
    margin_min = np.inf
    margin_min_info = None
    ratio_negpart = []   # |negative part of vDelta/D2| / (Ttil+Om_eta)
    exch_signs = {"pos": 0, "neg": 0}
    accepted, attempts = 0, 0

    while accepted < args.n_econ and attempts < args.n_econ * 100:
        attempts += 1
        if args.adversarial:
            econ = f2b.sample_adversarial(rng)
        else:
            n = 2 if (attempts % 3) else 3
            econ = f0.sample_economy(rng, n)
        got = False
        for eps in EPS_BAND:
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0 < sol["chi"] < 1):
                continue
            got = True
            n_eq += 1
            res, ob = identity_checks(sol, econ, eps)
            for k in worst_id:
                worst_id[k] = max(worst_id[k], res[k])
            if ob["Delta"] < 0:
                delta_neg += 1
            exch_signs["pos" if ob["exch"] >= 0 else "neg"] += 1
            if ob["margin"] < margin_min:
                margin_min = ob["margin"]
                margin_min_info = dict(
                    eps=eps, chi0=sol["chi"], margin=ob["margin"],
                    Ttil=ob["Ttil"], Om_eta=ob["Om_eta"],
                    vDelta_over_D2=ob["v"] * ob["Delta"] / ob["D2"])
            negpart = ob["v"] * min(ob["Delta"], 0.0) / ob["D2"]
            ratio_negpart.append(abs(negpart) / (ob["Ttil"] + ob["Om_eta"]))
        if got:
            accepted += 1

    arr = np.array(ratio_negpart) if ratio_negpart else np.array([0.0])
    out = dict(
        n_equilibria=n_eq, accepted_econ=accepted,
        worst_identity_residuals=worst_id,
        Delta_negative_count=delta_neg,
        exchange_term_signs=exch_signs,
        margin_min=float(margin_min),
        margin_min_info=margin_min_info,
        negpart_over_Ttil=dict(median=float(np.median(arr)),
                               p95=float(np.percentile(arr, 95)),
                               max=float(arr.max())),
        adversarial=bool(args.adversarial),
        seed=args.seed,
    )
    suffix = "-adversarial" if args.adversarial else ""
    (HERE / f"29-round4-F3-lemmaB-results{suffix}.json").write_text(
        json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
    gate = (worst_id["I1"] <= 1e-12 and worst_id["I2"] <= 1e-10
            and worst_id["I3"] <= 1e-10 and worst_id["full"] <= 1e-8
            and margin_min > 0)
    print(f"\nGATE {'PASS' if gate else 'FAIL'}")


if __name__ == "__main__":
    main()
