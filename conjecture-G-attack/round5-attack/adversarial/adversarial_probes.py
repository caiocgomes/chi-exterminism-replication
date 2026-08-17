r"""
Adversarial (round 5) independent probes on the round-4 claims.

Uses ONLY the canonical block F0 (`25-round4-F0-dictionary.py::solve_wa_convB`)
and the round-4 closed forms (F1/F2/F3 modules) as detectors. Every probe is
multi-seed and reports margins, not just signs.

Probes:
  P1  corner reconstruction of the historical -4.5e-5 violation
      (max_share ~0.99, chi0 ~0.01, eps ~0.193) under the canonical system,
      with finite-difference verification (h in {1e-3,1e-4,1e-5}) on the
      lowest chidot records.
  P2  census re-run, new seeds (n in {2,3}, band, linear basket):
      violation counts inside/outside K, D2 census, Lemma-B margin census.
  P3  sharpness re-run, new seeds (n=2 corners, 10k samples):
      violation counts + lowest chidot.
  P4  NEW near-imprimitive (cyclic/permutation) A_VV probe, n_V in {2,3},
      rho in [0.85, 0.99] -- the Canal-B corner the round-4 probe labeled
      "near-imprimitive" but actually sampled diagonal-dominant matrices.
  P5  D2 > 0 stress: track min D2 and component decomposition.
  P6  Delta >= 0 census with margin; track proximity to the boundary
      (1+r_V)*rho(A_VV) -> 1.
  P7  ghost-sector gate: min quantity share for the lowest-chidot records
      (coord regime: quantity ratios > 1e-3).

Run:  .venv/bin/python adversarial_probes.py [--seed 20260816]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
R4 = HERE.parent.parent  # conjecture-G-attack/

EPS_BAND = (0.10, 0.15, 0.20)
MIN_Q_SHARE = 1e-3  # ghost-sector gate (coord regime)


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, R4 / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f2b = _load("f2sharp", "28-round4-F2b-sharpness.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")


# ---------------------------------------------------------------------------
# shared evaluation
# ---------------------------------------------------------------------------

def evaluate(econ, eps):
    """Canonical equilibrium + closed-form dots + Lemma-B objects. Returns
    (sol, info) or (None, None)."""
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0.0 < sol["chi"] < 1.0):
        return None, None
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    b_H = sol["b_H"]
    qH = sol["q_H"]
    qV = sol["q_V"]
    min_q_share = min(
        float(np.min(qH) / qH.sum()), float(np.min(qV) / qV.sum()))
    composite = (1.0 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"])
    info = dict(
        eps=eps, chi0=sol["chi"], max_share=float(b_H.max() / b_H.sum()),
        composite=composite, r_V=sol["r_V"], r_H=sol["r_H"],
        chidot=cd["chidot"], Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
        D2=cd["D2"], Delta=ob["Delta"], margin=ob["margin"],
        term_defl=cd["term_defl"], term_wide=cd["term_wide"],
        term_vol=cd["term_vol"], min_q_share=min_q_share,
    )
    return sol, info


def fd_verify(econ, eps, h):
    """Central finite differences of chidot via the F0 solver."""
    pi = econ["pi_H"]
    kw = dict(eps=eps, eta=0.0, basket="linear")
    sp = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2.0 * h)


def cycle_matrix(n, rng):
    """Cyclic permutation matrix of order n (imprimitive), scaled by rho."""
    P = np.zeros((n, n))
    perm = np.roll(np.arange(n), 1)
    P[np.arange(n), perm] = 1.0
    rho = float(rng.uniform(0.85, 0.99))
    return rho * P, rho


def count_violations(info):
    return [
        bool(info["Sdot_V"] <= 0), bool(info["Sdot_H"] >= 0),
        bool(info["chidot"] <= 0)]  # [lemmaA, lemmaB, q8]


def report_viols(viol, n_eq, tag):
    return dict(tag=tag, n_equilibria=n_eq, n_violating=viol,
                n_lemmaA=sum(1 for v in viol if v[0]),
                n_lemmaB=sum(1 for v in viol if v[1]),
                n_q8=sum(1 for v in viol if v[2]))


# ---------------------------------------------------------------------------
# P1: corner reconstruction of the historical violation
# ---------------------------------------------------------------------------

def p1_corner_reconstruction(rng, n_samples=4000, n_track=5):
    """Sample the low-chi0 concentrated-basket corner (as in the historical
    -4.5e-5 record: max_share ~0.99, chi0 ~0.01, eps ~0.193), evaluate under
    the canonical system; keep the lowest-chidot records and FD-verify them."""
    n_viable = 0
    viol = [0, 0, 0]
    records = []
    for i in range(n_samples):
        econ = f2b.sample_adversarial(rng)
        eps = 0.19307459206889727  # the historical eps
        sol, info = evaluate(econ, eps)
        if sol is None:
            continue
        if not (info["max_share"] >= 0.97 and info["chi0"] <= 0.02):
            continue  # focus on the historical corner
        n_viable += 1
        v = count_violations(info)
        viol = [viol[j] + v[j] for j in range(3)]
        records.append((info["chidot"], econ, eps, info))
        records.sort(key=lambda t: t[0])
        records = records[:n_track]
    fd = []
    for chidot0, econ0, eps0, info0 in records:
        fd_row = {}
        for h in (1e-3, 1e-4, 1e-5):
            fd_row[h] = fd_verify(econ0, eps0, h)
        fd.append(dict(chidot_closed=chidot0, fd=fd_row, info=info0))
    return dict(n_samples=n_samples, n_in_corner=n_viable,
                violations=viol, fd_verified=fd)


# ---------------------------------------------------------------------------
# P2: census re-run (new seeds)
# ---------------------------------------------------------------------------

def p2_census(rng, n_econ=600):
    counts = dict(K=dict(n=0, viol=[0, 0, 0]), nonK=dict(n=0, viol=[0, 0, 0]))
    D2_min = np.inf
    margin_min = np.inf
    margin_min_info = None
    n_eq = 0
    for _ in range(n_econ):
        n = 2 if (rng.integers(0, 3)) else 3
        econ = f0.sample_economy(rng, n)
        for eps in EPS_BAND:
            sol, info = evaluate(econ, eps)
            if sol is None:
                continue
            n_eq += 1
            isK = (info["chi0"] >= 0.40 and info["max_share"] <= 0.85
                   and info["composite"] <= 0.85)
            bucket = counts["K" if isK else "nonK"]
            bucket["n"] += 1
            v = count_violations(info)
            bucket["viol"] = [bucket["viol"][j] + v[j] for j in range(3)]
            D2_min = min(D2_min, info["D2"])
            if info["margin"] < margin_min:
                margin_min = info["margin"]
                margin_min_info = info
    return dict(n_econ=n_econ, n_eq=n_eq, counts=counts,
                D2_min=D2_min, margin_min=margin_min,
                margin_min_info=margin_min_info)


# ---------------------------------------------------------------------------
# P3: sharpness re-run (new seeds)
# ---------------------------------------------------------------------------

def p3_sharpness(rng, n_samples=10000):
    viol = [0, 0, 0]
    n_viable = 0
    lowest = []
    D2_min = np.inf
    for i in range(n_samples):
        econ = f2b.sample_adversarial(rng)
        eps = float(EPS_BAND[i % 3])
        sol, info = evaluate(econ, eps)
        if sol is None:
            continue
        n_viable += 1
        v = count_violations(info)
        viol = [viol[j] + v[j] for j in range(3)]
        D2_min = min(D2_min, info["D2"])
        lowest.append(info)
        lowest.sort(key=lambda x: x["chidot"])
        lowest = lowest[:5]
    return dict(n_samples=n_samples, n_viable=n_viable, violations=viol,
                D2_min=D2_min, lowest=lowest)


# ---------------------------------------------------------------------------
# P4: cyclic (imprimitive) A_VV probe -- the corner round 4 did NOT sample
# ---------------------------------------------------------------------------

def p4_cyclic(rng, n_samples=6000):
    """A_VV = rho * P with P a cyclic permutation (2- or 3-cycle), rho in
    [0.85, 0.99]. Never sampled by the round-4 'Canal B' corner, which used
    diagonal-dominant matrices instead."""
    viol = [0, 0, 0]
    n_viable = 0
    D2_min = np.inf
    margin_min = np.inf
    delta_neg = 0
    lowest = []
    for i in range(n_samples):
        if rng.random() < 0.5:
            # n=2 adversarial corners (concentrated basket, low chi, ...)
            econ = f2b.sample_adversarial(rng)
            n = 2
            A_VV, rho = cycle_matrix(n, rng)
            econ = {**econ, "A_VV": A_VV}
        else:
            # n in {2,3} census-style economy + cyclic A_VV + concentrated
            # basket (the untested corner combination)
            n = 2 if i % 2 else 3
            econ = f0.sample_economy(rng, n)
            A_VV, rho = cycle_matrix(n, rng)
            share = float(rng.uniform(0.85, 0.99))
            b_min = np.array([share] + [(1.0 - share) / (n - 1)] * (n - 1))
            econ = {**econ, "A_VV": A_VV, "b_min": b_min}
        eps = float(EPS_BAND[i % 3])
        sol, info = evaluate(econ, eps)
        if sol is None:
            continue
        n_viable += 1
        v = count_violations(info)
        viol = [viol[j] + v[j] for j in range(3)]
        D2_min = min(D2_min, info["D2"])
        margin_min = min(margin_min, info["margin"])
        if info["Delta"] < 0:
            delta_neg += 1
        lowest.append(info)
        lowest.sort(key=lambda x: x["chidot"])
        lowest = lowest[:5]
    return dict(n_samples=n_samples, n_viable=n_viable, violations=viol,
                D2_min=D2_min, margin_min=margin_min, Delta_negative=delta_neg,
                lowest=lowest)


# ---------------------------------------------------------------------------
# P5/P6/P7: aggregated boundary + ghost-sector stats over all probes
# ---------------------------------------------------------------------------

def p5p6p7_aggregate(rng):
    """Boundary + D2 + Delta + ghost-sector census across the union of
    samplers (plain corners + cyclic), including composite -> 1 proximity."""
    stats = dict(n=0, D2_min=np.inf, D2_neg=0,
                 margin_min=np.inf, Delta_neg=0,
                 composite_max=0.0, ghost_records=[])
    for i in range(8000):
        if i % 3 == 0:
            econ = f2b.sample_adversarial(rng)
            n = 2
        else:
            n = 2 if (i % 2) else 3
            econ = f0.sample_economy(rng, n)
            A_VV, _ = cycle_matrix(n, rng)
            share = float(rng.uniform(0.85, 0.99))
            b_min = np.array([share] + [(1.0 - share) / (n - 1)] * (n - 1))
            econ = {**econ, "A_VV": A_VV, "b_min": b_min}
        eps = float(EPS_BAND[i % 3])
        sol, info = evaluate(econ, eps)
        if sol is None:
            continue
        stats["n"] += 1
        stats["D2_min"] = min(stats["D2_min"], info["D2"])
        stats["D2_neg"] += int(info["D2"] <= 0)
        stats["margin_min"] = min(stats["margin_min"], info["margin"])
        stats["Delta_neg"] += int(info["Delta"] < 0)
        stats["composite_max"] = max(stats["composite_max"], info["composite"])
        if info["min_q_share"] < MIN_Q_SHARE:
            stats["ghost_records"].append(info)
    stats["ghost_records"] = stats["ghost_records"][:5]
    return stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20260816)
    args = ap.parse_args()

    out = {"seed": args.seed}
    rng = np.random.default_rng(args.seed)

    print("P1 corner reconstruction...", flush=True)
    out["P1_corner_reconstruction"] = p1_corner_reconstruction(rng)
    print("P2 census re-run...", flush=True)
    out["P2_census_rerun"] = p2_census(rng)
    print("P3 sharpness re-run...", flush=True)
    out["P3_sharpness_rerun"] = p3_sharpness(rng)
    print("P4 cyclic probe...", flush=True)
    out["P4_cyclic"] = p4_cyclic(rng)
    print("P5/P6/P7 aggregate...", flush=True)
    out["P567_aggregate"] = p5p6p7_aggregate(rng)

    (HERE / "adversarial_probes_results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items()}, indent=2, default=float))


if __name__ == "__main__":
    main()
