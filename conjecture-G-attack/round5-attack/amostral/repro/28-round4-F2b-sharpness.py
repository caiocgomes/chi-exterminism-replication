r"""
Round 4, F2b: sharpness probe — does the canonical WA system admit ANY
Q8 / Lemma A / Lemma B violation in the adversarial corners?

Corners probed (n_V = n_H = 2, eps in band):
  (i)   concentrated basket: max_share(b_min) in [0.85, 0.999], all
        eta_compose alignments (aligned with the dominant good, anti-aligned,
        uniform);
  (ii)  low-chi0 corner: small wedge (small tilde_A_HV / A_VH) so that
        chi0 ~ 0.01 (where the mixed-convention solver found -4.5e-5);
  (iii) Canal-B corner: rho(A_VV) in [0.90, 0.99] (near-imprimitive);
  (iv)  high pi_H in [0.3, 0.95].

Method: closed-form chidot (validated to 1e-9 in F2) on every viable
equilibrium; the most negative candidates get local random-descent
refinement (multiplicative perturbations, keep improvements).

Run: python3 28-round4-F2b-sharpness.py [--n-samples 30000] [--seed 31415]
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

EPS_BAND = (0.10, 0.15, 0.20)


def sample_adversarial(rng: np.random.Generator):
    n = 2
    corner = rng.integers(0, 4)
    # A_VV: include Canal-B near-imprimitive corner
    A_VV = rng.uniform(0.05, 1.0, size=(n, n))
    if corner == 2:
        rho_t = rng.uniform(0.90, 0.99)
        # near-imprimitive: dominant diagonal element
        A_VV = np.diag(rng.uniform(0.02, 0.06, size=n))
        A_VV[1, 1] = rho_t
        A_VV[0, 1] = rng.uniform(0.0, 0.05)
        A_VV[1, 0] = rng.uniform(0.0, 0.05)
    else:
        A_VV *= rng.uniform(0.05, 0.85) / f0.spectral_radius(A_VV)
    A_HH = rng.uniform(0.05, 1.0, size=(n, n))
    A_HH *= rng.uniform(0.2, 0.8) / f0.spectral_radius(A_HH)
    # wedge size: small for low-chi corner, broad otherwise
    if corner == 1:
        A_VH = rng.uniform(0.005, 0.10, size=(n, n))
        tilde_A_HV = rng.uniform(0.005, 0.10, size=(n, n))
    else:
        A_VH = rng.uniform(0.01, 0.6, size=(n, n))
        tilde_A_HV = rng.uniform(0.01, 0.6, size=(n, n))
    l_H = rng.uniform(0.2, 1.5, size=n)
    # concentrated basket
    share = rng.uniform(0.85, 0.999)
    scale = rng.uniform(0.1, 0.6)
    b_min = np.array([share, 1.0 - share]) * scale
    if rng.random() < 0.5:
        b_min = b_min[::-1].copy()
    # eta_compose alignment regimes
    align = rng.integers(0, 3)
    if align == 0:      # aligned with dominant good
        eta_c = b_min / b_min.sum()
    elif align == 1:    # anti-aligned
        eta_c = (b_min[::-1] / b_min.sum()).copy()
    else:               # uniform
        eta_c = np.full(n, 0.5)
    alpha_H = float(rng.uniform(0.2, 1.5))
    pi_H = float(rng.uniform(0.3, 0.95))
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0)


def evaluate(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0 < sol["chi"] < 1):
        return None, None
    cd = f2.closed_dots(sol, econ, eps)
    return sol, cd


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
    ap.add_argument("--n-samples", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=31415)
    ap.add_argument("--n-refine", type=int, default=20)
    ap.add_argument("--refine-steps", type=int, default=200)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_viable = 0
    viol = dict(lemmaA=0, lemmaB=0, q8=0)
    lowest = []          # (chidot, econ, eps, info)
    min_margin_info = None
    chi0_min_seen = 1.0
    maxshare_max_seen = 0.0

    for i in range(args.n_samples):
        econ = sample_adversarial(rng)
        eps = float(EPS_BAND[i % 3])
        sol, cd = evaluate(econ, eps)
        if sol is None:
            continue
        n_viable += 1
        chi0_min_seen = min(chi0_min_seen, sol["chi"])
        b_H = sol["b_H"]
        maxshare_max_seen = max(maxshare_max_seen,
                                float(b_H.max() / b_H.sum()))
        if cd["Sdot_V"] <= 0:
            viol["lemmaA"] += 1
        if cd["Sdot_H"] >= 0:
            viol["lemmaB"] += 1
        if cd["chidot"] <= 0:
            viol["q8"] += 1
        lowest.append((cd["chidot"], econ, eps,
                       dict(chi0=sol["chi"],
                            max_share=float(b_H.max() / b_H.sum()),
                            composite=(1 + sol["r_V"]) *
                            f0.spectral_radius(econ["A_VV"]),
                            Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"])))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_refine]

    # local refinement on the lowest candidates
    refined_min = lowest[0][0] if lowest else None
    refined_record = None
    for chidot0, econ0, eps0, info0 in list(lowest):
        best, best_econ = chidot0, econ0
        for _ in range(args.refine_steps):
            cand = perturb(best_econ, rng)
            sol, cd = evaluate(cand, eps0)
            if sol is None:
                continue
            if cd["chidot"] < best:
                best, best_econ = cd["chidot"], cand
        if refined_min is None or best < refined_min:
            sol, cd = evaluate(best_econ, eps0)
            refined_min = best
            refined_record = dict(
                chidot=best, eps=eps0, chi0=sol["chi"],
                max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                      for k, v in best_econ.items()})

    out = dict(
        n_samples=args.n_samples, n_viable=n_viable,
        violations=viol,
        chi0_min_seen=chi0_min_seen,
        maxshare_max_seen=maxshare_max_seen,
        lowest_chidot_presample=[round(t[0], 6) for t in lowest[:10]],
        lowest_info=[t[3] for t in lowest[:5]],
        refined_min_chidot=refined_min,
        refined_record=refined_record,
        seed=args.seed,
    )
    (HERE / "28-round4-F2b-sharpness-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "refined_record"},
                     indent=2, default=float))
    if refined_record is not None and refined_min is not None and refined_min < 0:
        print("\nNEGATIVE FOUND — refined record saved to JSON")
    else:
        print("\nNo Q8 violation found in the WA canonical system at the "
              "adversarial corners.")


if __name__ == "__main__":
    main()
