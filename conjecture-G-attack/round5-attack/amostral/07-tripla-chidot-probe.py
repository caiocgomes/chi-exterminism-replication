"""
07-tripla-chidot-probe — a tripla near-boundary do atk-prova aplicada a
chidot / Sdot_V (Lemma A / Q8).

Coord (T-DIR): o censo de Delta do round 4 ("3.007/3.007") era artefato de
sampler; as familias dirigidas do atk-prova (33-round5-Delta-search.py)
pegaram 2/812 negativos em Delta. A tripla que cruza zero:
  (i)  A_HH near-boundary (rho ~ 0.92) infla S_B => Omega_b;
  (ii) setores de H assimetricos em uso de V (A_VH linha 1 ~ 300x linha 0)
       e em trabalho (l_H ~ 10x);
  (iii) cesta concentrada desalinhada.
Pergunta: a MESMA tripla subdimensiona a cobertura de chidot (Lemma A/Q8)
do censo C1? Este script amostra a tripla (com variantes de regime escalar:
padrao atk-prova e baixo pi_H/alpha_H, onde vive o violador F07) e refina
os menores chidot / Sdot_V.

Convencoes: canonicas (WA, Convention B, eta=0, cesta linear), solver de
referencia f0.solve_wa_convB. Banda eps = (0.10, 0.15, 0.20).

Run: .venv/bin/python 07-tripla-chidot-probe.py [--n-samples 25000]
     [--seed 5050] [--steps 300]
Output: 07-tripla-chidot-results.json (+ economia serializada se negativo).
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROVA = HERE.parent / "prova"
ATTACK = HERE.parent.parent


def _load(name, fname, base=HERE):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
s33 = _load("s33", "33-round5-Delta-search.py", base=PROVA)

EPS_BAND = (0.10, 0.15, 0.20)
R_MIN = 1e-6
GHOST_RATIO = 1e-3


def sample_tripla(rng):
    """A tripla do atk-prova, com variantes de regime escalar."""
    n = 2
    low_scalars = rng.random() < 0.5

    # ---- (i) A_HH near-boundary: rho em [0.75, 0.98]
    rho_target = rng.uniform(0.75, 0.98)
    if rng.random() < 0.5:      # diag-dominante (modo atk-prova)
        A_HH = rng.uniform(0.0, 0.4, size=(n, n))
        np.fill_diagonal(A_HH, rng.uniform(0.5, 0.95, size=n))
    else:                        # full mixing escalado ao rho alvo
        A_HH = rng.uniform(0.0, 0.6, size=(n, n))
        A_HH *= rho_target / f0.spectral_radius(A_HH)

    # ---- (ii) A_VH assimetrico: linha 1 = linha 0 x asym (5..300)
    asym = rng.uniform(5.0, 300.0)
    base0 = rng.uniform(0.001, 0.1, size=n)
    A_VH = np.vstack([base0, base0 * asym])
    # l_H assimetrico: l_H[1] = l_H[0] x (3..15)
    l0 = rng.uniform(0.02, 0.3)
    l_H = np.array([l0, l0 * rng.uniform(3.0, 15.0)])

    # ---- (iii) cesta concentrada desalinhada
    share = rng.uniform(0.8, 0.999)
    b_min = np.array([share, 1.0 - share]) * rng.uniform(0.1, 0.6)
    if rng.random() < 0.5:
        b_min = b_min[::-1].copy()
    align = rng.integers(0, 3)
    if align == 0:
        eta_c = b_min / b_min.sum()
    elif align == 1:
        eta_c = (b_min[::-1] / b_min.sum()).copy()
    else:
        eta_c = np.full(n, 0.5)

    # ---- A_VV: 3 familias (diag desigual, mixing, near-boundary)
    fam = rng.integers(0, 3)
    if fam == 0:
        A_VV = np.diag([rng.uniform(0.35, 0.75), rng.uniform(0.02, 0.2)]) \
            + rng.uniform(0.0, 0.05, size=(n, n)) * (1 - np.eye(n))
    elif fam == 1:
        A_VV = rng.uniform(0.0, 0.5, size=(n, n))
        np.fill_diagonal(A_VV, rng.uniform(0.05, 0.55, size=n))
    else:
        A_VV = rng.uniform(0.0, 0.2, size=(n, n))
        np.fill_diagonal(A_VV, [rng.uniform(0.75, 0.92),
                                rng.uniform(0.02, 0.15)])

    # ---- tilde_A_HV cruzado
    gamma = rng.uniform(0.0, 0.6)
    delta = rng.uniform(0.0, 0.6)
    if rng.random() < 0.5:
        tilde_A_HV = np.array([[gamma, delta], [delta, gamma]])
    else:
        tilde_A_HV = np.array([[gamma, gamma], [delta, delta]])

    # ---- regime escalar: padrao atk-prova ou baixo (regiao F07)
    if low_scalars:
        alpha_H = float(rng.uniform(0.01, 0.2))
        pi_H = float(rng.uniform(0.02, 0.3))
    else:
        alpha_H = float(rng.uniform(0.2, 1.5))
        pi_H = float(rng.uniform(0.3, 0.95))

    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0)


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
    return sol, f2.closed_dots(sol, econ, eps)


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


def geom_of(sol, econ, eps):
    return dict(
        eps=eps, chi0=sol["chi"],
        rho_A_HH=f0.spectral_radius(econ["A_HH"]),
        rho_A_VV=f0.spectral_radius(econ["A_VV"]),
        pi_H=econ["pi_H"], alpha_H=econ["alpha_H"],
        A_VH_row_ratio=(econ["A_VH"][1].sum() / max(econ["A_VH"][0].sum(), 1e-300)),
        l_H_ratio=econ["l_H"][1] / max(econ["l_H"][0], 1e-300),
        max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
        eta_align=float(np.dot(econ["eta_compose"], econ["b_min"]) /
                        (np.linalg.norm(econ["eta_compose"]) *
                         np.linalg.norm(econ["b_min"]))),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=25000)
    ap.add_argument("--seed", type=int, default=5050)
    ap.add_argument("--steps", type=int, default=300)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    n_viable = 0
    min_chidot = np.inf
    min_SV = np.inf
    n_chi_neg = 0
    n_SV_neg = 0
    low_chidot = []       # (chidot, econ, eps, sol)
    low_SV = []           # (Sdot_V, econ, eps, sol)
    low_specs = []
    for i in range(args.n_samples):
        econ = sample_tripla(rng)
        eps = float(EPS_BAND[i % 3])
        sol, cd = evaluate(econ, eps)
        if cd is None:
            continue
        n_viable += 1
        if cd["chidot"] < min_chidot:
            min_chidot = cd["chidot"]
        if cd["Sdot_V"] < min_SV:
            min_SV = cd["Sdot_V"]
        if cd["chidot"] < 0:
            n_chi_neg += 1
        if cd["Sdot_V"] < 0:
            n_SV_neg += 1
        for bucket, key in ((low_chidot, cd["chidot"]),
                            (low_SV, cd["Sdot_V"])):
            bucket.append((key, econ, eps, sol))
            bucket.sort(key=lambda t: t[0])
            del bucket[20:]

    # descida sobre chidot E sobre Sdot_V
    out = dict(n_samples=args.n_samples, n_viable=n_viable,
               raw_min_chidot=float(min_chidot), raw_min_SdotV=float(min_SV),
               raw_n_chidot_neg=n_chi_neg, raw_n_SdotV_neg=n_SV_neg,
               refinements={})
    neg_record = None
    deep_records = {}
    for label, bucket, target in (("chidot", low_chidot, "chidot"),
                                  ("Sdot_V", low_SV, "Sdot_V")):
        best_final = np.inf
        best_info = None
        best_econ_final = None
        best_eps_final = None
        best_sol_final = None
        for key0, econ0, eps0, sol0 in list(bucket):
            best, best_econ = key0, econ0
            for _ in range(args.steps):
                cand = perturb(best_econ, rng, sigma=0.08)
                sol, cd = evaluate(cand, eps0)
                if cd is None:
                    continue
                val = cd[target]
                if val < best:
                    best, best_econ = val, cand
                    if neg_record is None and target == "chidot" and best < 0:
                        neg_record = dict(
                            econ={k: (v.tolist() if isinstance(v, np.ndarray)
                                      else v) for k, v in best_econ.items()},
                            eps=eps0, chidot=cd["chidot"],
                            Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                            chi0=sol["chi"])
            if best < best_final:
                best_final = best
                sol, cd = evaluate(best_econ, eps0)
                best_info = geom_of(sol, best_econ, eps0)
                best_info.update(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                                 Sdot_H=cd["Sdot_H"])
                best_econ_final = best_econ
                best_eps_final = eps0
                best_sol_final = sol
        out["refinements"][label] = dict(min_final=float(best_final),
                                         record=best_info)
        low_specs.append(best_info)
        deep_records[label] = dict(
            econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                  for k, v in best_econ_final.items()},
            eps=best_eps_final, chi0=best_sol_final["chi"],
            chidot=best_info["chidot"], Sdot_V=best_info["Sdot_V"],
            Sdot_H=best_info["Sdot_H"], geom=best_info)

    out["seed"] = args.seed
    (HERE / "07-tripla-chidot-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    if neg_record is not None:
        (HERE / "07-tripla-negativo.json").write_text(
            json.dumps(neg_record, indent=2, default=float))
    (HERE / "07-tripla-deep-records.json").write_text(
        json.dumps(deep_records, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
