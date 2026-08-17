r"""
Round 5, atk-prova: directed search for margin < 0 in n_V = 2 (sharp target
after 38-round5-Delta-negativo.md).

Lemma B(eps) holds on the Delta = -10.35 economy with margin = +2.24 and
danger ratio |v*Delta| / (D2*(Ttil+Om_eta)) = 0.11. Margin < 0 requires the
ratio > 1, i.e. the negative contribution v*Delta/D2 must outweigh the
positive base Ttil+Om_eta. This search pushes exactly that:

  - families from 33 (which produced the Delta < 0 hits) plus
      E: l_H nearly orthogonal to eta_c (shrinks Ttil at fixed v),
      F: A_HH closer to the resolvent boundary (grows Omega_b -> term_neg),
  - refinement seeded from the best-margin candidates AND from the 33
    refined Delta<0 economy, with directed moves:
      (a) multiplicative gaussian perturb,
      (b) A_HH pushed toward the boundary (scale up, reject if rho >= 1),
      (c) l_H nudged toward the eta_c-orthogonal direction.

Objective: minimize margin (= (Ttil+Om_eta) + v*Delta/D2). Also track the
danger ratio. Viability: F0 gates + mission filters (r > 1e-6, no ghosts).

Run: .venv/bin/python 39-round5-margin-search.py [--n-samples 30000]
     [--seed 13] [--n-refine 10] [--refine-steps 200]
Output: 39-round5-margin-results.json (+ worst economy if margin < 0 found).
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
f3 = _load("f3lemma", "29-round4-F3-lemmaB.py")

EPS_BAND = (0.10, 0.15, 0.20)
GHOST_RATIO = 1e-3
R_MIN = 1e-6


def sample_family(rng):
    """Families 0-4 as in 33; 5: near-boundary A_HH + l_H orthogonal to
    eta_c; 6: near-boundary A_HH only."""
    n = 2
    fam = rng.integers(0, 7)
    # ---- A_VV
    if fam == 0:
        a1 = rng.uniform(0.35, 0.75)
        a2 = rng.uniform(0.02, 0.2)
        A_VV = np.diag([a1, a2]) + rng.uniform(0.0, 0.05, size=(n, n)) \
            * (1 - np.eye(n))
    elif fam == 1:
        A_VV = rng.uniform(0.0, 0.5, size=(n, n))
        np.fill_diagonal(A_VV, rng.uniform(0.05, 0.55, size=n))
    elif fam == 2:
        A_VV = rng.uniform(0.0, 0.2, size=(n, n))
        np.fill_diagonal(A_VV, [rng.uniform(0.75, 0.92), rng.uniform(0.02, 0.15)])
    else:
        A_VV = rng.uniform(0.02, 1.0, size=(n, n))
        A_VV *= rng.uniform(0.3, 0.85) / f0.spectral_radius(A_VV)
    # ---- A_HH
    if fam in (5, 6):           # near-boundary push
        A_HH = rng.uniform(0.0, 0.5, size=(n, n))
        np.fill_diagonal(A_HH, [rng.uniform(0.55, 0.82), rng.uniform(0.05, 0.3)])
    else:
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
    # ---- labor: family 5/6 with orthogonal l_H
    l_H = rng.uniform(0.05, 1.5, size=n)
    if fam in (5, 6):
        share = rng.uniform(0.85, 0.999)
        scale = rng.uniform(0.1, 0.6)
        b_min = np.array([share, 1.0 - share]) * scale
        if rng.random() < 0.5:
            b_min = b_min[::-1].copy()
        eta_c = b_min / b_min.sum()
        if rng.random() < 0.7:
            # l_H ~ orthogonal to eta_c
            perp = np.array([eta_c[1], -eta_c[0]])
            l_H = np.abs(perp * rng.uniform(0.05, 1.5)) \
                + eta_c * 10 ** rng.uniform(-4, -2)
    else:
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


def perturb(econ, rng, sigma=0.07):
    """Directed perturb: (a) gaussian, (b) A_HH toward boundary, (c) l_H
    toward eta_c-orthogonal."""
    out = {}
    r = rng.random()
    for k, v in econ.items():
        if isinstance(v, np.ndarray):
            if k == "A_HH" and r < 0.35:
                # push toward boundary: scale up (solver rejects rho >= 1)
                out[k] = np.abs(v * (1.0 + 0.2 * rng.random()))
            elif k == "l_H" and 0.35 <= r < 0.6:
                nu = econ["eta_compose"]
                perp = np.array([nu[1], -nu[0]])
                nup = nu / nu.sum()
                w = float(rng.uniform(0.2, 0.9))
                out[k] = np.abs(v * (1.0 + sigma * rng.standard_normal(v.shape)))
                out[k] = (1.0 - w) * out[k] + w * np.abs(perp * out[k].sum()
                                                         / perp.sum())
                out[k] += nup * 1e-3 * out[k].sum()
            else:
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
    ap.add_argument("--seed", type=int, default=13)
    ap.add_argument("--n-refine", type=int, default=10)
    ap.add_argument("--refine-steps", type=int, default=200)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_viable = 0
    margin_neg = 0
    danger_neg = 0
    margin_min = np.inf
    danger_min = np.inf
    delta_min = np.inf
    lowest = []          # (margin, econ, eps, info)
    worst_margin_info = None

    for i in range(args.n_samples):
        econ = sample_family(rng)
        eps = float(EPS_BAND[i % 3])
        sol, ob = evaluate(econ, eps)
        if ob is None:
            continue
        n_viable += 1
        danger = abs(ob["v"] * ob["Delta"]) / (ob["D2"] * (ob["Ttil"] + ob["Om_eta"]))
        if ob["margin"] < 0:
            margin_neg += 1
        if danger > 1.0:
            danger_neg += 1
        margin_min = min(margin_min, ob["margin"])
        danger_min = min(danger_min, danger)
        delta_min = min(delta_min, ob["Delta"])
        info = dict(chi0=sol["chi"], eps=eps, Delta=ob["Delta"],
                    margin=ob["margin"], danger=danger, D2=ob["D2"],
                    Ttil=ob["Ttil"], Om_eta=ob["Om_eta"], v=ob["v"],
                    rho_VV=f0.spectral_radius(econ["A_VV"]),
                    max_share=float(sol["b_H"].max() / sol["b_H"].sum()))
        lowest.append((ob["margin"], econ, eps, info))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_refine]

    # seed refinement also from the 33 refined Delta<0 economy
    rec33 = json.load(open(HERE / "33-round5-Delta-results.json"))
    if rec33.get("refined_record"):
        r33 = rec33["refined_record"]
        econ33 = {k: (np.array(v) if isinstance(v, list) else v)
                  for k, v in r33["econ"].items()}
        sol33, ob33 = evaluate(econ33, r33["eps"])
        if ob33 is not None:
            danger = abs(ob33["v"] * ob33["Delta"]) \
                / (ob33["D2"] * (ob33["Ttil"] + ob33["Om_eta"]))
            lowest.append((ob33["margin"], econ33, r33["eps"],
                           dict(chi0=sol33["chi"], eps=r33["eps"],
                                Delta=ob33["Delta"], margin=ob33["margin"],
                                danger=danger, D2=ob33["D2"], Ttil=ob33["Ttil"],
                                Om_eta=ob33["Om_eta"], v=ob33["v"],
                                rho_VV=f0.spectral_radius(econ33["A_VV"]),
                                max_share=float(sol33["b_H"].max()
                                                / sol33["b_H"].sum()),
                                seed33=True)))
            lowest.sort(key=lambda t: t[0])
            lowest = lowest[:args.n_refine]

    # local refinement on the lowest-margin candidates
    refined_min = lowest[0][0] if lowest else None
    refined_record = None
    for margin0, econ0, eps0, info0 in list(lowest):
        best, best_econ = margin0, econ0
        for _ in range(args.refine_steps):
            cand = perturb(best_econ, rng)
            sol, ob = evaluate(cand, eps0)
            if ob is None:
                continue
            if ob["margin"] < best:
                best, best_econ = ob["margin"], cand
        if refined_min is None or best < refined_min:
            sol, ob = evaluate(best_econ, eps0)
            refined_min = best
            refined_record = dict(
                margin=best, eps=eps0, chi0=sol["chi"],
                Delta=ob["Delta"], D2=ob["D2"],
                danger=abs(ob["v"] * ob["Delta"])
                / (ob["D2"] * (ob["Ttil"] + ob["Om_eta"])),
                Ttil=ob["Ttil"], Om_eta=ob["Om_eta"], v=ob["v"],
                max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                rho_VV=f0.spectral_radius(best_econ["A_VV"]),
                econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                      for k, v in best_econ.items()})

    out = dict(n_samples=args.n_samples, n_viable=n_viable,
               margin_negative=margin_neg, danger_over_1=danger_neg,
               margin_min=float(margin_min), danger_min=float(danger_min),
               Delta_min=float(delta_min),
               lowest_margin_info=[t[3] for t in lowest[:5]],
               refined_min_margin=refined_min,
               refined_record=refined_record,
               seed=args.seed)
    (HERE / "39-round5-margin-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "refined_record"},
                     indent=2, default=float))
    if refined_record is not None and refined_min is not None and refined_min < 0:
        print("\nNEGATIVE MARGIN FOUND — refined record saved to JSON")
    else:
        print("\nNo margin < 0 in the directed n_V=2 search.")


if __name__ == "__main__":
    main()
