r"""
04-c2-region-probe — sonda da regiao do falsificador historico C2 no sistema
canonico WA do round 4.

Nenhum sampler do round 4 cobre a regiao conjunta onde vive o counterex C2:
  rho(A_VV) ~ 0.79-0.99 (Canal B), pi_H ~ 0.01-0.2, alpha_H ~ 0.01-0.25,
  A_VH / tilde_A_HV ate ~1.0, l_H ~ 0.05-0.5, eps na banda.
O censo tem rho <= 0.6, A_VH <= 0.5, pi_H >= 0.05, alpha_H >= 0.2;
a sonda 28 tem pi_H >= 0.3, alpha_H >= 0.2, A_VH <= 0.6, l_H >= 0.2.

Estruturas de A_VV amostradas aqui:
  (a) dominante-diagonal (C2-like): diag principal com d1 ~ U(0.79, 0.99),
      demais ~ U(0.02, 0.10), fora da diagonal ~ U(0, 0.10);
  (b) quase-ciclica n=2: [[0.02, a], [b, 0.02]] com rho ~ U(0.79, 0.99)
      (a imprimitividade classica em n=2 e' o ciclo de periodo 2);
  (c) quase-ciclica n=3: t * P + ruido, P permutacao ciclica de periodo 3,
      t ~ U(0.79, 0.99).

Para cada equilibrio viavel: violacoes de Lemma A / Lemma B / Q8, margens
minimas, causas de morte para os inviaveis (D_BTIL deve aparecer aqui).

Saida: 04-c2-region-probe-results.json
"""

from __future__ import annotations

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
from lib_instrument import solve_wa_convB_instrumented  # noqa: E402

EPS_BAND = (0.10, 0.15, 0.20)


def sample_c2_region(rng: np.random.Generator, n: int):
    """Sampler da regiao C2 (variante WA do counterex historico)."""
    # --- A_VV: uma de tres estruturas
    struct = rng.integers(0, 3)
    if n == 2 and struct == 0:
        # (a) dominante-diagonal C2-like
        d = np.diag(rng.uniform(0.02, 0.10, size=n))
        d[1, 1] = rng.uniform(0.79, 0.99)
        A_VV = d.copy()
        A_VV[0, 1] = rng.uniform(0.0, 0.10)
        A_VV[1, 0] = rng.uniform(0.0, 0.10)
    elif n == 2 and struct == 1:
        # (b) quase-ciclica periodo 2
        t = rng.uniform(0.79, 0.99)
        a = rng.uniform(0.3, 1.0)
        b = min(t * t / a, 1.0)
        A_VV = np.array([[0.02, a], [b, 0.02]])
    elif n == 3 and struct == 2:
        # (c) quase-ciclica periodo 3
        t = rng.uniform(0.79, 0.99)
        P = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]], dtype=float)
        A_VV = t * P + rng.uniform(0.0, 0.03, size=(n, n))
    else:
        # fallback: (a) generalizada para n=3
        d = rng.uniform(0.02, 0.10, size=n)
        d[rng.integers(0, n)] = rng.uniform(0.79, 0.99)
        A_VV = np.diag(d) + rng.uniform(0.0, 0.05, size=(n, n)) * (
            1 - np.eye(n))
    # garante rho < 1
    rho = f0.spectral_radius(A_VV)
    if rho >= 1.0:
        A_VV *= 0.99 / rho

    A_HH = rng.uniform(0.05, 1.0, size=(n, n))
    A_HH *= rng.uniform(0.2, 0.8) / f0.spectral_radius(A_HH)
    A_VH = rng.uniform(0.01, 1.0, size=(n, n))
    tilde_A_HV = rng.uniform(0.01, 1.0, size=(n, n))
    l_H = rng.uniform(0.05, 0.5, size=n)
    # cesta: metade regular, metade concentrada (Canal A)
    if rng.random() < 0.5:
        b_min = rng.uniform(0.05, 0.5, size=n)
    else:
        share = rng.uniform(0.85, 0.999)
        scale = rng.uniform(0.1, 0.6)
        b_min = np.array([share, 1.0 - share] * (n // 2 + 1))[:n] * scale
        if n == 2 and rng.random() < 0.5:
            b_min = b_min[::-1].copy()
    # eta_compose: alinhado/anti-alinhado/uniforme
    align = rng.integers(0, 3)
    if align == 0:
        eta_c = b_min / b_min.sum()
    elif align == 1:
        eta_c = (b_min[::-1] / b_min.sum()).copy()
    else:
        eta_c = np.full(n, 1.0 / n)
    alpha_H = float(rng.uniform(0.01, 0.25))
    pi_H = float(rng.uniform(0.01, 0.2))
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0), struct


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-samples", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=4242)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    deaths = {}
    n_viable = 0
    viol = dict(lemmaA=0, lemmaB=0, q8=0)
    chidots, sdots = [], []
    rho_list, pi_list = [], []
    ms_list = []
    by_struct = {0: dict(tried=0, viable=0), 1: dict(tried=0, viable=0),
                 2: dict(tried=0, viable=0), -1: dict(tried=0, viable=0)}
    per_n = {2: 0, 3: 0}
    lowest = []
    for i in range(args.n_samples):
        n = 2 if (i % 4) else 3   # 3/4 n=2, 1/4 n=3
        econ, struct = sample_c2_region(rng, n)
        by_struct.setdefault(int(struct), dict(tried=0, viable=0))
        by_struct[int(struct)]["tried"] += 1
        eps = float(EPS_BAND[i % 3])
        sol, cause = solve_wa_convB_instrumented(
            eps=eps, eta=0.0, basket="linear", **econ)
        if sol is None or not (0 < sol["chi"] < 1):
            deaths[cause] = deaths.get(cause, 0) + 1
            continue
        n_viable += 1
        by_struct[int(struct)]["viable"] += 1
        per_n[n] += 1
        cd = f2.closed_dots(sol, econ, eps)
        if not cd["Sdot_V"] > 0:
            viol["lemmaA"] += 1
        if not cd["Sdot_H"] < 0:
            viol["lemmaB"] += 1
        if not cd["chidot"] > 0:
            viol["q8"] += 1
        chidots.append(cd["chidot"])
        sdots.append(cd["Sdot_V"])
        rho_list.append(f0.spectral_radius(econ["A_VV"]))
        pi_list.append(econ["pi_H"])
        ms_list.append(float(sol["b_H"].max() / sol["b_H"].sum()))
        lowest.append((cd["chidot"], n, sol["chi"], cd["Sdot_V"],
                       cd["Sdot_H"], eps))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:10]

    out = dict(
        n_samples=args.n_samples, n_viable=n_viable,
        violations=viol,
        death_causes=dict(sorted(deaths.items(), key=lambda kv: -kv[1])),
        deaths_total=sum(deaths.values()),
        by_struct={str(k): v for k, v in by_struct.items()},
        per_n=per_n,
        chidot_min=(min(chidots) if chidots else None),
        chidot_p05=(float(np.percentile(chidots, 5)) if chidots else None),
        SdotV_min=(min(sdots) if sdots else None),
        rho_max=(max(rho_list) if rho_list else None),
        rho_median=(float(np.median(rho_list)) if rho_list else None),
        pi_H_max=(max(pi_list) if pi_list else None),
        maxshare_max=(max(ms_list) if ms_list else None),
        lowest10=[dict(chidot=round(t[0], 6), n=t[1], chi0=t[2],
                       Sdot_V=t[3], Sdot_H=t[4], eps=t[5]) for t in lowest],
        seed=args.seed,
    )
    (HERE / "04-c2-region-probe-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
