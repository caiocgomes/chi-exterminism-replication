r"""
Round 5, atk-prova: margin < 0 search, round 2 (n_V = 2).

Round 1 (39-round5-margin-search.py) reached margin = 1.03e-3 but only via a
DEGENERACY: eta_c and l_H shrank (vanishing pressure direction -> d/dc -> 0
trivially). The non-degenerate floor (normalized eta_c) is margin = 0.157
(Delta = +15.4, base Ttil+Om_eta = 0.146 via l_H ~ orthogonal to eta_c).

Round 2 combines the two compression routes under NORMALIZED eta_c:
  - Route A: the 33-round5 families that produced Delta < 0 (near-boundary
    A_HH + crossed asymmetric V-H coupling + concentrated misaligned basket);
  - Route B: l_H pushed orthogonal to eta_c (shrinks Ttil at fixed v);
  - seeds: the 33 refined Delta<0 economy AND the round-1 raw margin-min
    economy (margin = 0.157).
Objective: margin = (Ttil+Om_eta) + v*Delta/D2, signed. Also track the signed
ratio rho_s = (v*Delta/D2)/(Ttil+Om_eta); margin < 0  <=>  rho_s < -1.

Refinement: two-phase, sigma annealing, directed moves (A_HH -> boundary,
l_H -> orthogonal, coupling scale-up). eta_c re-normalized after every move.

Run: .venv/bin/python 40-round5-margin2-search.py [--n-samples 30000]
     [--seed 17] [--n-refine 15] [--refine-steps 400]
Output: 40-round5-margin2-results.json (+ worst economy if margin < 0).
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
    """33's five Delta<0-producing families, with l_H optionally pushed
    orthogonal to eta_c (Route B) and eta_c always normalized."""
    n = 2
    fam = rng.integers(0, 5)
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
    A_HH = rng.uniform(0.0, 0.5, size=(n, n))
    np.fill_diagonal(A_HH, rng.uniform(0.1, 0.55, size=n))
    # near-boundary A_HH with probability (drives Omega_b -> term_neg)
    if rng.random() < 0.4:
        A_HH = np.diag([rng.uniform(0.6, 0.82), rng.uniform(0.05, 0.35)])
        A_HH += rng.uniform(0.0, 0.15, size=(n, n)) * (1 - np.eye(n))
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
    if rng.random() < 0.5:                  # Route B: l_H ~ orthogonal
        perp = np.array([eta_c[1], -eta_c[0]])
        l_H = np.abs(perp * rng.uniform(0.05, 1.5)) \
            + eta_c * 10 ** rng.uniform(-4, -2)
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


def metric(ob):
    """margin and the signed ratio rho_s = v*Delta/(D2*(Ttil+Om_eta))."""
    base = ob["Ttil"] + ob["Om_eta"]
    rho_s = ob["v"] * ob["Delta"] / (ob["D2"] * base)
    return ob["margin"], rho_s


def perturb(econ, rng, sigma):
    """Directed moves; eta_c re-normalized; A_HH boundary push; l_H
    orthogonal nudge; coupling scale-up."""
    out = {}
    r = rng.random()
    for k, v in econ.items():
        if isinstance(v, np.ndarray):
            if k == "A_HH" and r < 0.35:
                out[k] = np.abs(v * (1.0 + 0.25 * rng.random()))
            elif k == "l_H" and 0.35 <= r < 0.6:
                nu = econ["eta_compose"]
                nu = nu / nu.sum()
                perp = np.array([nu[1], -nu[0]])
                w = float(rng.uniform(0.3, 0.95))
                lh = np.abs(v * (1.0 + sigma * rng.standard_normal(v.shape)))
                out[k] = (1.0 - w) * lh + w * np.abs(perp * lh.sum() / perp.sum())
                out[k] += nu * 1e-3 * out[k].sum()
            elif k in ("A_VH", "tilde_A_HV") and 0.6 <= r < 0.75:
                out[k] = np.abs(v * (1.0 + 0.3 * rng.random()))
            else:
                out[k] = np.abs(v * (1.0 + sigma * rng.standard_normal(v.shape)))
        elif k in ("alpha_H", "pi_H"):
            out[k] = float(np.clip(v * (1.0 + sigma * rng.standard_normal()),
                                   0.01, 0.99 if k == "pi_H" else 5.0))
        else:
            out[k] = v
    nu = out["eta_compose"]
    out["eta_compose"] = np.abs(nu) / max(np.abs(nu).sum(), 1e-12)
    return out


def load_seed(json_name, key):
    rec = json.load(open(HERE / json_name))
    d = rec.get(key)
    if not d:
        return None
    econ = {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in d["econ"].items()}
    nu = econ["eta_compose"]
    econ["eta_compose"] = np.abs(nu) / max(np.abs(nu).sum(), 1e-12)
    return econ, d.get("eps", 0.15)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=30000)
    ap.add_argument("--seed", type=int, default=17)
    ap.add_argument("--n-refine", type=int, default=15)
    ap.add_argument("--refine-steps", type=int, default=400)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_viable = 0
    margin_neg = 0
    rho_s_min = np.inf
    margin_min = np.inf
    lowest = []          # (margin, econ, eps, info)

    for i in range(args.n_samples):
        econ = sample_family(rng)
        eps = float(EPS_BAND[i % 3])
        sol, ob = evaluate(econ, eps)
        if ob is None:
            continue
        n_viable += 1
        margin, rho_s = metric(ob)
        if margin < 0:
            margin_neg += 1
        margin_min = min(margin_min, margin)
        rho_s_min = min(rho_s_min, rho_s)
        info = dict(chi0=sol["chi"], eps=eps, Delta=ob["Delta"],
                    margin=margin, rho_s=rho_s, D2=ob["D2"],
                    Ttil=ob["Ttil"], Om_eta=ob["Om_eta"], v=ob["v"],
                    max_share=float(sol["b_H"].max() / sol["b_H"].sum()))
        lowest.append((margin, econ, eps, info))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_refine]

    # seeds: 33 refined Delta<0 economy + 39 raw margin-min economy
    for fname, key in (("33-round5-Delta-results.json", "refined_record"),
                       ("39-round5-margin-results.json", "refined_record")):
        seed = load_seed(fname, key)
        if seed is None:
            continue
        econ_s, eps_s = seed
        sol, ob = evaluate(econ_s, eps_s)
        if ob is None:
            continue
        margin, rho_s = metric(ob)
        info = dict(chi0=sol["chi"], eps=eps_s, Delta=ob["Delta"],
                    margin=margin, rho_s=rho_s, D2=ob["D2"],
                    Ttil=ob["Ttil"], Om_eta=ob["Om_eta"], v=ob["v"],
                    max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                    seed=fname)
        lowest.append((margin, econ_s, eps_s, info))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:args.n_refine]

    # deep refinement with sigma annealing
    refined_min = lowest[0][0] if lowest else None
    refined_record = None
    for margin0, econ0, eps0, info0 in list(lowest):
        best, best_econ = margin0, econ0
        for step in range(args.refine_steps):
            sigma = 0.10 * (1.0 - 0.75 * step / args.refine_steps) + 0.02
            cand = perturb(best_econ, rng, sigma)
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
                rho_s=ob["v"] * ob["Delta"]
                / (ob["D2"] * (ob["Ttil"] + ob["Om_eta"])),
                Ttil=ob["Ttil"], Om_eta=ob["Om_eta"], v=ob["v"],
                max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
                rho_VV=f0.spectral_radius(best_econ["A_VV"]),
                econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                      for k, v in best_econ.items()})

    out = dict(n_samples=args.n_samples, n_viable=n_viable,
               margin_negative=margin_neg, margin_min=float(margin_min),
               rho_s_min=float(rho_s_min),
               lowest_margin_info=[t[3] for t in lowest[:5]],
               refined_min_margin=refined_min,
               refined_record=refined_record,
               seed=args.seed)
    (HERE / "40-round5-margin2-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "refined_record"},
                     indent=2, default=float))
    if refined_record is not None and refined_min is not None and refined_min < 0:
        print("\nNEGATIVE MARGIN FOUND — refined record saved to JSON")
    else:
        print("\nNo margin < 0 in round 2.")


if __name__ == "__main__":
    main()
