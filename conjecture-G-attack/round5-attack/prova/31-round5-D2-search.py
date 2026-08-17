r"""
Round 5, atk-prova: directed search for D2 <= 0 in n_V=1, n_H=2.

Target: Lemma B(eps) n_V=1 case rests on D2 > 0 (F1 census 600/600, proof
deferred to F5). Hunt for a VIABLE economy (canonical WA Convention-B,
linear basket, eta=0, eps in band) with D2 <= 0.

Analytic structure (see 30-round5-D2-analitico.md): with g = p_V A_VV R_V > 0
(scalar), D2 = g * D2til, and in n_H=2
    D2til = (p_H S_B b) + (1+r_H) det(Z) det(S_B) (x - y) / (p_H1 p_H2)
where Z = [[p_H1, p_H2], [alpha, beta]] (rows p_H and A_VH),
x = p_H1 b1 in [0,1] (workers' value share of good 1),
y = eps p_H1 m1 in [0,1] (V's value share of good 1), m = R_V tilde_A_HV.
Negative regime: det(Z) > 0 (prices concentrated on good 1, V-content on
good 2) crossed with x < y (workers consume good 2, V consumes good 1), and
det(S_B) large (near-boundary A_HH). Families A (crossed as above), B
(mirror), C (off-diagonal A_HH), D (near-boundary c1).

Viability: solver gates (rho_VV, rho_HH in (0,1), resolvents, chi in (0,1)),
plus mission filters: r_H, r_V > 1e-6; Sigma_V/Sigma_H ratio > 1e-3
(no ghost sectors).

Run: .venv/bin/python 31-round5-D2-search.py [--n-attempts 300000] [--seed 11]
Output: 31-round5-D2-results.json (+ worst-case economy JSON if D2 <= 0 found).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent

spec = importlib.util.spec_from_file_location(
    "f0dict", ATTACK / "25-round4-F0-dictionary.py")
f0 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f0)

EPS_BAND = (0.10, 0.15, 0.20)
GHOST_RATIO = 1e-3     # no ghost sectors: Sigma_V/Sigma_H and inverse > this
R_MIN = 1e-6           # viability: r_H, r_V > 1e-6


def spectral_radius(A):
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def d2_objects(sol, econ, eps):
    """Compute D2 and its decomposition in n_V=1, n_H=2."""
    p_V, p_H, r_H, b_H = sol["p_V"], sol["p_H"], sol["r_H"], sol["b_H"]
    A_VV = econ["A_VV"]
    A_VH = econ["A_VH"]                      # 1 x n_H
    tHV = econ["tilde_A_HV"]                 # n_H x 1
    n_H = econ["A_HH"].shape[0]
    R_V = np.linalg.solve(np.eye(A_VV.shape[0]) - (1.0 + sol["r_V"]) * A_VV,
                          np.eye(A_VV.shape[0]))
    g = p_V @ A_VV @ R_V
    m = (tHV @ R_V @ np.ones(A_VV.shape[0])).flatten()   # n_H
    S_B = np.linalg.solve(np.eye(n_H) - (1.0 + r_H) *
                          (econ["A_HH"] + eps * tHV @ R_V @ A_VH), np.eye(n_H))
    a = p_H @ S_B
    c = (A_VH @ S_B).flatten()
    u1 = float(a @ b_H)
    phm = float(p_H @ S_B @ m)
    D2til = u1 + eps * (1.0 + r_H) * ((a[0] * c[1] - a[1] * c[0]) *
                                      (b_H[0] * m[1] - b_H[1] * m[0]))
    D2 = u1 * (eps * (1.0 + r_H) * float(g @ A_VH @ S_B @ m) + float(g.sum())) \
        - (1.0 + r_H) * float(g @ A_VH @ S_B @ b_H) * eps * phm
    # decomposition (n_H = 2 only)
    detZ = p_H[0] * A_VH[0, 1] - p_H[1] * A_VH[0, 0]
    detSB = float(np.linalg.det(S_B))
    x = float(p_H[0] * b_H[0])
    y = float(eps * p_H[0] * m[0])
    cross_term = (1.0 + r_H) * detZ * detSB * (x - y) / (p_H[0] * p_H[1])
    return dict(D2=D2, g=g, D2til=D2til, u1=u1, phm=phm,
                detZ=detZ, detSB=detSB, x=x, y=y, cross_term=cross_term,
                m=m.tolist(), a=a.tolist(), c=c.tolist())


def sample_family(rng, family):
    """Structured sampler for n_V=1, n_H=2. Families:
    A  crossed: V consumes g1, workers g2, V-content on g2, prices on g1.
    B  mirror of A.
    C  off-diagonal A_HH (mixing), random-ish.
    D  near-boundary c1 (det(S_B) large).
    """
    n_H = 2
    # A_VV scalar
    if family == "D":
        a_vv = rng.uniform(0.3, 0.7)
    else:
        a_vv = rng.uniform(0.05, 0.6)
    # A_HH
    if family == "C":
        A_HH = rng.uniform(0.0, 0.4, size=(n_H, n_H))
        np.fill_diagonal(A_HH, rng.uniform(0.1, 0.45, size=n_H))
    elif family == "D":
        c1 = rng.uniform(0.5, 0.72)
        c2 = rng.uniform(0.05, 0.3)
        A_HH = np.diag([c1, c2]) + rng.uniform(0.0, 0.05, size=(n_H, n_H)) \
            * (1 - np.eye(n_H))
    else:
        A_HH = np.diag(rng.uniform(0.1, 0.5, size=n_H)) \
            + rng.uniform(0.0, 0.08, size=(n_H, n_H)) * (1 - np.eye(n_H))
    # A_VH (1 x 2) and tilde_A_HV (2 x 1)
    if family == "A":
        alpha, beta = rng.uniform(0.0, 0.15), rng.uniform(0.3, 2.5)
        gamma, delta = rng.uniform(0.3, 2.5), rng.uniform(0.0, 0.15)
    elif family == "B":
        alpha, beta = rng.uniform(0.3, 2.5), rng.uniform(0.0, 0.15)
        gamma, delta = rng.uniform(0.0, 0.15), rng.uniform(0.3, 2.5)
    else:
        alpha, beta = rng.uniform(0.0, 0.5, size=2)
        gamma, delta = rng.uniform(0.0, 0.5, size=2)
    A_VH = np.array([[alpha, beta]])
    tilde_A_HV = np.array([[gamma], [delta]])
    # labor
    if family == "A":
        l_H = np.array([rng.uniform(0.4, 2.0), rng.uniform(0.01, 0.25)])
    elif family == "B":
        l_H = np.array([rng.uniform(0.01, 0.25), rng.uniform(0.4, 2.0)])
    else:
        l_H = rng.uniform(0.05, 0.8, size=n_H)
    # basket: workers mostly good 2 (family A) / good 1 (family B)
    if family == "A":
        b_min = np.array([10 ** rng.uniform(-4, -1.5), rng.uniform(0.3, 1.5)])
        nu = np.array([0.0, 1.0]) + rng.uniform(0.0, 0.05, size=n_H)
    elif family == "B":
        b_min = np.array([rng.uniform(0.3, 1.5), 10 ** rng.uniform(-4, -1.5)])
        nu = np.array([1.0, 0.0]) + rng.uniform(0.0, 0.05, size=n_H)
    else:
        b_min = rng.uniform(0.01, 0.5, size=n_H)
        nu = rng.uniform(0.0, 1.0, size=n_H)
    nu /= nu.sum()
    alpha_H = float(rng.uniform(0.2, 1.5))
    pi_H = float(rng.uniform(0.05, 0.9))
    return dict(A_VV=np.array([[a_vv]]), A_HH=A_HH, A_VH=A_VH,
                tilde_A_HV=tilde_A_HV, l_H=l_H, b_min=b_min,
                eta_compose=nu, alpha_H=alpha_H, pi_H=pi_H, L_H=1.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-attempts", type=int, default=300000)
    ap.add_argument("--seed", type=int, default=11)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    families = ["A", "B", "C", "D"]
    counts = {f: 0 for f in families}
    accepted = {"A": 0, "B": 0, "C": 0, "D": 0}
    d2_sign = {"pos": 0, "neg": 0, "zero": 0}
    d2til_min = np.inf
    d2_min = np.inf
    worst = None
    worst_info = None
    attempts = 0
    while attempts < args.n_attempts:
        attempts += 1
        family = families[attempts % len(families)]
        counts[family] += 1
        econ = sample_family(rng, family)
        for eps in EPS_BAND:
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                continue
            if sol["r_H"] < R_MIN or sol["r_V"] < R_MIN:
                continue
            if sol["Sigma_V"] <= 0 or sol["Sigma_H"] <= 0:
                continue
            ratio = sol["Sigma_V"] / sol["Sigma_H"]
            if not (GHOST_RATIO < ratio < 1.0 / GHOST_RATIO):
                continue
            accepted[family] += 1
            ob = d2_objects(sol, econ, eps)
            if abs(ob["D2"]) < 1e-14:
                d2_sign["zero"] += 1
            elif ob["D2"] < 0:
                d2_sign["neg"] += 1
            else:
                d2_sign["pos"] += 1
            if ob["D2"] < d2_min:
                d2_min = ob["D2"]
                d2til_min = ob["D2til"]
                worst = {k: v for k, v in econ.items()}
                for k, v in econ.items():
                    worst[k] = v.tolist() if isinstance(v, np.ndarray) else v
                worst_info = dict(eps=eps, family=family, D2=ob["D2"],
                                  D2til=ob["D2til"], u1=ob["u1"],
                                  cross_term=ob["cross_term"],
                                  detZ=ob["detZ"], detSB=ob["detSB"],
                                  x=ob["x"], y=ob["y"],
                                  r_H=sol["r_H"], r_V=sol["r_V"],
                                  chi=sol["chi"],
                                  ratio=ratio)
                worst_info.update(ob)

    def _ser(x):
        if isinstance(x, dict):
            return {k: _ser(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [_ser(v) for v in x]
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, (np.floating, np.integer)):
            return float(x)
        return x

    out = dict(seed=args.seed, attempts=attempts,
               family_attempts=counts, family_accepted=accepted,
               d2_sign=d2_sign, d2_min=float(d2_min),
               d2til_min=float(d2til_min),
               worst=_ser(worst), worst_info=_ser(worst_info),
               found_d2_nonpos=bool(d2_sign["neg"] or d2_sign["zero"]))
    (HERE / "31-round5-D2-results.json").write_text(
        json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k not in ("worst",)},
                     indent=2))
    if worst_info is not None:
        print("WORST:", json.dumps(worst_info, indent=2))


if __name__ == "__main__":
    main()
