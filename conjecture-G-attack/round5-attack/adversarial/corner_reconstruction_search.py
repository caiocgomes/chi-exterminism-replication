r"""
Adversarial probe P8: parameter-space reconstruction of the historical
-4.5e-5 corner in the canonical system.

The round-4 artifact claim for the -4.5e-5 record (max_share 0.9902, chi0
0.00996, eps 0.19307, pi_H 0.6221 under the OLD mixed-convention solver) rests
on corner sweeps only: the record's matrices were never saved, so point-wise
reproduction is impossible, and P1 (0/4000) was underpowered because the joint
corner event (max_share >= 0.97 AND chi0 <= 0.02) is rare under i.i.d.
sampling.

Here we SEARCH parameter space for economies with the corner signature at the
historical eps, then test Q8 / Lemma A / Lemma B on them:

  Stage A  genetic search: fitness = -distance to corner target
           (max_share -> 0.99, chi0 -> 0.01), 40 pop x 150 gen.
  Stage B  wide fresh draws at eps = 0.193 with the strict corner filter
           (10k draws -- a better-powered P1).
  Stage C  chidot-minimizing local descent on the best corner records
           (8 records x 10 candidates x 80 steps), FD verification at
           h in {1e-3, 1e-4, 1e-5}.

Question under test: does ANY canonical economy with the historical corner
signature violate Q8 / Lemma A / Lemma B?

Run:  .venv/bin/python corner_reconstruction_search.py [--seed 20260818]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R4 = HERE.parent.parent

EPS_HIST = 0.19307459206889727
TARGET = dict(max_share=0.99, chi0=0.01, w_ms=0.010, w_chi=0.004)
CORNER = dict(max_share=0.97, chi0=0.02)


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, R4 / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f2b = _load("f2sharp", "28-round4-F2b-sharpness.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")


def evaluate(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0.0 < sol["chi"] < 1.0):
        return None, None
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    b_H = sol["b_H"]
    qH, qV = sol["q_H"], sol["q_V"]
    min_q_share = min(float(qH.min() / qH.sum()), float(qV.min() / qV.sum()))
    info = dict(
        chi0=sol["chi"], max_share=float(b_H.max() / b_H.sum()),
        chidot=cd["chidot"], Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
        D2=cd["D2"], Delta=ob["Delta"], margin=ob["margin"],
        composite=(1.0 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"]),
        r_V=sol["r_V"], r_H=sol["r_H"], min_q_share=min_q_share,
        pi_H=float(econ["pi_H"]))
    return sol, info


def in_corner(info):
    return (info["max_share"] >= CORNER["max_share"]
            and info["chi0"] <= CORNER["chi0"])


def fitness(info):
    d = np.sqrt(
        ((info["max_share"] - TARGET["max_share"]) / TARGET["w_ms"]) ** 2
        + ((info["chi0"] - TARGET["chi0"]) / TARGET["w_chi"]) ** 2)
    return -d


def mutate(econ, rng):
    """Multiplicative lognormal walk with explicit corner levers
    (concentration up, wedge down) so the search can manufacture the corner
    instead of waiting for the sampler to draw it."""
    out = {}
    for k, v in econ.items():
        if k in ("A_VV", "A_HH", "A_VH", "tilde_A_HV"):
            out[k] = np.abs(v * np.exp(0.35 * rng.standard_normal(v.shape)))
        elif k == "l_H":
            out[k] = np.abs(v * np.exp(0.35 * rng.standard_normal(v.shape)))
        elif k == "b_min":
            share = float(v.max() / v.sum())
            share = float(np.clip(share * np.exp(0.25 * rng.standard_normal()),
                                  0.85, 0.9995))
            scale = float(rng.uniform(0.1, 0.6))
            b = np.array([share, 1.0 - share]) * scale
            if v[0] < v[1]:
                b = b[::-1].copy()
            out[k] = b
        elif k == "eta_compose":
            out[k] = v  # keep the alignment regime
        elif k == "pi_H":
            out[k] = float(np.clip(v + 0.08 * rng.standard_normal(),
                                   0.05, 0.95))
        elif k == "alpha_H":
            out[k] = float(np.abs(v * np.exp(0.3 * rng.standard_normal())))
        else:
            out[k] = v
    return out


def stage_A(rng, eps=EPS_HIST, gens=150, pop=40, elite_n=10, fresh=5):
    pop_econ = [f2b.sample_adversarial(rng) for _ in range(pop)]
    pop_fit = []
    hits = []  # (chidot, econ, info) for every viable corner economy seen
    for ec in pop_econ:
        sol, info = evaluate(ec, eps)
        pop_fit.append(-50.0 if info is None else fitness(info))
    for gen in range(gens):
        order = np.argsort(pop_fit)[::-1]
        elite = [pop_econ[i] for i in order[:elite_n]]
        new = list(elite)
        for _ in range(pop - elite_n - fresh):
            parent = elite[rng.integers(0, elite_n)]
            new.append(mutate(parent, rng))
        for _ in range(fresh):
            new.append(f2b.sample_adversarial(rng))
        pop_econ = new
        pop_fit = []
        for ec in pop_econ:
            sol, info = evaluate(ec, eps)
            if info is None:
                pop_fit.append(-50.0)
            else:
                pop_fit.append(fitness(info))
                if in_corner(info):
                    hits.append((info["chidot"], ec, info))
    return hits


def stage_B(rng, eps=EPS_HIST, n_draws=10000):
    n_viable = 0
    hits = []
    for _ in range(n_draws):
        ec = f2b.sample_adversarial(rng)
        sol, info = evaluate(ec, eps)
        if info is None:
            continue
        n_viable += 1
        if in_corner(info):
            hits.append((info["chidot"], ec, info))
    return dict(n_draws=n_draws, n_viable=n_viable, n_corner=len(hits),
                hits=hits)


def stage_C(rng, records, eps=EPS_HIST, n_rec=8, n_cand=10, steps=80):
    """Local multiplicative descent minimizing chidot, constrained to stay in
    the corner (reject steps that leave it or become non-viable)."""
    best = sorted(records, key=lambda t: t[0])[:n_rec]
    refined = []
    for chidot0, ec0, info0 in best:
        cur_ec, cur_val = ec0, chidot0
        for _ in range(n_cand):
            cand = f2b.perturb(cur_ec, rng, sigma=0.10)
            sol, info = evaluate(cand, eps)
            if info is None or not in_corner(info):
                continue
            if info["chidot"] < cur_val:
                cur_ec, cur_val = cand, info["chidot"]
        sol, info = evaluate(cur_ec, eps)
        refined.append((cur_val, cur_ec, info))
    return sorted(refined, key=lambda t: t[0])


def fd_verify(econ, eps, h):
    pi = econ["pi_H"]
    kw = dict(eps=eps, eta=0.0, basket="linear")
    sp = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2.0 * h)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20260818)
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)

    print("Stage A: genetic corner search...", flush=True)
    hitsA = stage_A(rng)
    print(f"  {len(hitsA)} corner economies found", flush=True)

    print("Stage B: wide fresh draws at eps=0.193...", flush=True)
    resB = stage_B(rng)
    print(f"  viable {resB['n_viable']}, corner {resB['n_corner']}",
          flush=True)

    records = hitsA + resB["hits"]
    print("Stage C: chidot-minimizing descent on corner records...",
          flush=True)
    refined = stage_C(rng, records)

    # aggregate violations over ALL corner economies evaluated
    viol = [0, 0, 0]
    D2_min, Delta_neg, margin_min = np.inf, 0, np.inf
    for _, _, info in records:
        viol[0] += int(info["Sdot_V"] <= 0)
        viol[1] += int(info["Sdot_H"] >= 0)
        viol[2] += int(info["chidot"] <= 0)
        D2_min = min(D2_min, info["D2"])
        Delta_neg += int(info["Delta"] < 0)
        margin_min = min(margin_min, info["margin"])

    fd_rows = []
    for chidot, ec, info in refined[:5]:
        fd = {str(h): fd_verify(ec, EPS_HIST, h) for h in (1e-3, 1e-4, 1e-5)}
        fd_rows.append(dict(chidot=chidot, fd=fd, info=info))

    out = dict(
        seed=args.seed, eps=EPS_HIST,
        stage_A_n_corner=len(hitsA),
        stage_B=dict(n_draws=resB["n_draws"], n_viable=resB["n_viable"],
                     n_corner=resB["n_corner"]),
        total_corner_evaluated=len(records),
        violations=[viol[0], viol[1], viol[2]],
        D2_min=D2_min, Delta_negative=Delta_neg, margin_min=margin_min,
        pi_H_range_of_corner=[round(min(i["pi_H"] for _, _, i in records), 4),
                              round(max(i["pi_H"] for _, _, i in records), 4)],
        chi0_range_of_corner=[round(min(i["chi0"] for _, _, i in records), 6),
                              round(max(i["chi0"] for _, _, i in records), 6)],
        refined_fd_verified=fd_rows)
    (HERE / "corner_reconstruction_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
