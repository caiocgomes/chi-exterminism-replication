r"""
Round 5, atk-prova: directed search for Delta < 0 in n_V = 2 (target 3).

Lemma B(eps) for n_V >= 2 needs Delta >= 0 (F3 residual, target of F5).
Mission: construct a VIABLE economy with Delta < 0, or refute the
optimization. Delta is computed EXACTLY from equilibrium objects via the F3
module (29-round4-F3-lemmaB.py), which verified the reduction identity to
3.9e-15. All conventions canonical (WA, Convention B, eta=0, linear basket).

Structure of Delta (n_V=2):
  Delta = eps^2 { (Pe)(pH G y') + (1+r_H)[(Pe)(Qz') - (Qe)(Pz')] - (pH G e)(Pz') }
with P = pH S_B tilde_A_HV R_V, Q = (g A_VH S_B tilde_A_HV R_V)/eps,
G = tilde_A_HV R_V A_VV R_V, y' = A_VH Mtil b, z' = r_V A_VV W_V y'.
Only the Gram term can be negative; pushes: A_VV diagonal with very unequal
a1 >> a2 (z' asymmetry), off-diagonal A_VV / A_HH / S_B mixing to decouple
the (h,q) ordering from the z' direction, near-boundary a1 (T3/T1 ~ 1+r_V),
concentrated baskets, all eta_compose alignments.

Viability: solver gates + mission filters (r_H, r_V > 1e-6, no ghost sectors
Sigma_V/Sigma_H ratio > 1e-3).

Run: .venv/bin/python 33-round5-Delta-search.py [--n-samples 40000] [--seed 7]
     [--n-refine 12] [--refine-steps 150]
Output: 33-round5-Delta-results.json (+ worst economy if Delta < 0 found).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, ATTACK / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f3 = _load("f3lemma", "29-round4-F3-lemmaB.py")

EPS_BAND = (0.10, 0.15, 0.20)
GHOST_RATIO = 1e-3
R_MIN = 1e-6


def sample_delta_family(rng):
    """Structured sampler for n_V=2, n_H=2 pushing toward Gram < 0."""
    n = 2
    fam = rng.integers(0, 5)
    # ---- A_VV
    if fam == 0:      # diagonal, very unequal a1 >> a2
        a1 = rng.uniform(0.35, 0.75)
        a2 = rng.uniform(0.02, 0.2)
        A_VV = np.diag([a1, a2]) + rng.uniform(0.0, 0.05, size=(n, n)) \
            * (1 - np.eye(n))
    elif fam == 1:    # off-diagonal A_VV (mixing resolvents)
        A_VV = rng.uniform(0.0, 0.5, size=(n, n))
        np.fill_diagonal(A_VV, rng.uniform(0.05, 0.55, size=n))
    elif fam == 2:    # Canal-B corner: near-boundary rho
        A_VV = rng.uniform(0.0, 0.2, size=(n, n))
        np.fill_diagonal(A_VV, [rng.uniform(0.75, 0.92), rng.uniform(0.02, 0.15)])
    else:             # generic scaled
        A_VV = rng.uniform(0.02, 1.0, size=(n, n))
        A_VV *= rng.uniform(0.3, 0.85) / f0.spectral_radius(A_VV)
    # ---- A_HH
    A_HH = rng.uniform(0.0, 0.5, size=(n, n))
    np.fill_diagonal(A_HH, rng.uniform(0.1, 0.55, size=n))
    # ---- V-H coupling: asymmetric, crossed
    alpha = rng.uniform(0.0, 0.6)
    beta = rng.uniform(0.0, 0.6)
    if rng.random() < 0.5:
        A_VH = np.array([[alpha, beta], [beta, alpha]])
    else:
        A_VH = np.array([[alpha, alpha], [beta, beta]])
    gamma = rng.uniform(0.0, 0.6)
    delta = rng.uniform(0.0, 0.6)
    if rng.random() < 0.5:
        tilde_A_HV = np.array([[gamma, delta], [delta, gamma]])
    else:
        tilde_A_HV = np.array([[gamma, gamma], [delta, delta]])
    # ---- labor, basket
    l_H = rng.uniform(0.05, 1.5, size=n)
    share = rng.uniform(0.8, 0.999)
    scale = rng.uniform(0.1, 0.6)
    b_min = np.array([share, 1.0 - share]) * scale
    if rng.random() < 0.5:
        b_min = b_min[::-1].copy()
    align = rng.integers(0, 3)
    if align == 0:
        eta_c = b_min / b_min.sum()
    elif align == 1:
        eta_c = (b_min[::-1] / b_min.sum()).copy()
    else:
        eta_c = np.full(n, 0.5)
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=float(rng.uniform(0.2, 1.5)),
                pi_H=float(rng.uniform(0.3, 0.95)), L_H=1.0)


def evaluate(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0.0 < sol["chi"] < 1.0):
        return None, None
    if sol["r_H"] < R_MIN or sol["r_V"] < R_MIN:
        return None, None
    if sol["Sigma_V"] <= 0 or sol["Sigma_H"] <= 0:
        return None, None
    ratio = sol["Sigma_V"] / sol["Sigma_H"]
    if not (GHOST_RATIO < ratio < 1.0 / GHOST_RATIO):
        return None, None
    ob = f3.lemmaB_objects(sol, econ, eps)
    return sol, ob


def perturb(econ, rng, sigma=0.08):
    out = {}
    for k, v in econ.items():
        if isinstance(v, np.ndarray):
            out[k] = np.abs(v * (1.0 + sigma * rng.standard_normal(v.shape)))
        elif k in ("alpha_H", "pi_H"):
            out[k] = float(np.clip(v * (1.0 + sigma * rng.standard_normal()),
                                   0.01, 0.99 if k == "pi_H" else 5.0))
        else:
            out[k] = v
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=40000)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--n-refine", type=int, default=12)
    ap.add_argument("--refine-steps", type=int, default=150)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_viable = 0
    delta_neg = 0
    margin_neg = 0
    delta_min = np.inf
    margin_min = np.inf
    lowest = []          # (Delta, econ, eps, info)
    worst_margin_info = None
    for i in range(args.n_samples):
        econ = sample_delta_family(rng)
        eps = float(EPS_BAND[i % 3])
        sol, ob = evaluate(econ, eps)
        if ob is None:
            continue
        n_viable += 1
        if ob["Delta"] < 0:
            delta_neg += 1
        if ob["margin"] < 0:
            margin_neg += 1
        delta_min = min(delta_min, ob["Delta"])
        margin_min = min(margin_min, ob["margin"])
        info = dict(chi0=sol["chi"], eps=eps, Delta=ob["Delta"],
                    margin=ob["margin"], exch=ob["exch"],
                    term_pos=ob["term_pos"], term_neg=ob["term_neg"],
                    D2=ob["D2"], Ttil=ob["Ttil"], Om_eta=ob["Om_eta"],
                    rho_VV=f0.spectral_radius(econ["A_VV"]),
                    max_share=float(sol["b_H"].max() / sol["b_H"].sum()))
        lowest.append((ob["Delta"], econ, eps, info))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_refine]

    # local refinement on the lowest-Delta candidates
    refined_min = lowest[0][0] if lowest else None
    refined_record = None
    for Delta0, econ0, eps0, info0 in list(lowest):
        best, best_econ = Delta0, econ0
        for _ in range(args.refine_steps):
            cand = perturb(best_econ, rng)
            sol, ob = evaluate(cand, eps0)
            if ob is None:
                continue
            if ob["Delta"] < best:
                best, best_econ = ob["Delta"], cand
        if refined_min is None or best < refined_min:
            sol, ob = evaluate(best_econ, eps0)
            refined_min = best
            refined_record = dict(
                Delta=best, eps=eps0, chi0=sol["chi"],
                margin=ob["margin"], D2=ob["D2"],
                exch=ob["exch"], term_pos=ob["term_pos"],
                term_neg=ob["term_neg"],
                max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                rho_VV=f0.spectral_radius(best_econ["A_VV"]),
                econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                      for k, v in best_econ.items()})

    out = dict(n_samples=args.n_samples, n_viable=n_viable,
               Delta_negative=delta_neg, margin_negative=margin_neg,
               Delta_min=float(delta_min), margin_min=float(margin_min),
               lowest_Delta_info=[t[3] for t in lowest[:5]],
               refined_min_Delta=refined_min,
               refined_record=refined_record,
               seed=args.seed)
    (HERE / "33-round5-Delta-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "refined_record"},
                     indent=2, default=float))
    if refined_record is not None and refined_min is not None and refined_min < 0:
        print("\nNEGATIVE DELTA FOUND — refined record saved to JSON")
    else:
        print("\nNo Delta < 0 in the directed n_V=2 search.")


if __name__ == "__main__":
    main()
