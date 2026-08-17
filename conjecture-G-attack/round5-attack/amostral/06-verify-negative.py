r"""
06-verify-negative — verificacao rigorosa do candidato a violacao de
Lemma A / Q8 encontrado pela descida na regiao C2 (05-refine-c2, sigma 0.08).

Protocolo:
1. Re-roda a descida com o mesmo seed ate reproduzir o ponto negativo;
2. Re-solve com o solver de referencia ORIGINAL (f0.solve_wa_convB) e confere
   residual do sistema;
3. Confere os dots com DIFERENCAS FINITAS (independentes da forma fechada);
4. Confere positividade de todas as variaveis e degenerescencias (b_min = 0,
   pi_H/alpha_H nos clips, r perto de 0, chi perto de 0 ou 1);
5. Reporta geometria completa + K_composite.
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
s04 = _load("s04", "04-c2-region-probe.py")

EPS_BAND = (0.10, 0.15, 0.20)


def eval_viable(econ, eps):
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None or not (0 < sol["chi"] < 1):
        return None, None
    return sol, f2.closed_dots(sol, econ, eps)


def perturb(econ, rng, sigma):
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


def find_negative(n_samples=20000, seed=4242, sigma=0.08, n_cands=20,
                  steps=300, walk_seed=1577):
    """Reproduz a descida e captura a primeira economia com chidot < 0."""
    rng = np.random.default_rng(seed)
    lowest = []
    for i in range(n_samples):
        n = 2 if (i % 4) else 3
        econ, struct = s04.sample_c2_region(rng, n)
        eps = float(EPS_BAND[i % 3])
        sol, cd = eval_viable(econ, eps)
        if sol is None:
            continue
        lowest.append((cd["chidot"], econ, eps, sol))
        lowest.sort(key=lambda t: t[0])
        lowest = lowest[:n_cands]

    rng2 = np.random.default_rng(walk_seed)
    found = None
    for chidot0, econ0, eps0, sol0 in lowest:
        best, best_econ = chidot0, econ0
        for _ in range(steps):
            cand = perturb(best_econ, rng2, sigma)
            sol, cd = eval_viable(cand, eps0)
            if sol is None:
                continue
            if cd["chidot"] < best:
                best, best_econ = cd["chidot"], cand
                if best < 0 and found is None:
                    found = dict(econ=best_econ, eps=eps0, chidot=best,
                                 Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                                 chi0=sol["chi"])
                    return found, lowest
    return found, lowest


def verify(found):
    """Protocolo de verificacao completo."""
    econ, eps = found["econ"], found["eps"]
    out = {}

    # 1. re-solve com o solver de referencia
    sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    if sol is None:
        out["resolved"] = False
        return out
    out["resolved"] = True
    out["system_residual"] = sol["system_residual"]
    out["r_V"], out["r_H"] = sol["r_V"], sol["r_H"]
    out["chi0"] = sol["chi"]
    out["Sigma_V"], out["Sigma_H"] = sol["Sigma_V"], sol["Sigma_H"]
    out["p_V"] = sol["p_V"].tolist()
    out["p_H"] = sol["p_H"].tolist()
    out["q_V"] = sol["q_V"].tolist()
    out["q_H"] = sol["q_H"].tolist()
    out["b_H"] = sol["b_H"].tolist()
    b_H = sol["b_H"]
    out["max_share_bH"] = float(b_H.max() / b_H.sum())

    # 2. dots por forma fechada vs diferencas finitas
    cd = f2.closed_dots(sol, econ, eps)
    fd = f2.fd_dots(econ, eps, h=1e-6, basket="linear")
    out["closed"] = dict(Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                         chidot=cd["chidot"])
    if fd is not None:
        out["fd"] = dict(Sdot_V=fd["Sdot_V"], Sdot_H=fd["Sdot_H"],
                         chidot=fd["chidot"])
        out["relerr"] = dict(
            Sdot_V=f1.relerr(cd["Sdot_V"], fd["Sdot_V"]),
            Sdot_H=f1.relerr(cd["Sdot_H"], fd["Sdot_H"]),
            chidot=f1.relerr(cd["chidot"], fd["chidot"]))
    else:
        out["fd"] = None
        out["relerr"] = None

    # 3. degenerescencias
    out["degeneracies"] = dict(
        b_min_min=float(econ["b_min"].min()),
        b_min_any_zero=bool((econ["b_min"] == 0).any()),
        pi_H_clipped=bool(econ["pi_H"] <= 0.0101 or econ["pi_H"] >= 0.99),
        alpha_H_clipped=bool(econ["alpha_H"] <= 0.0101),
        r_H_small=bool(sol["r_H"] < 1e-6),
        r_V_small=bool(sol["r_V"] < 1e-6),
        chi_near_0=bool(sol["chi"] < 1e-4),
        chi_near_1=bool(sol["chi"] > 1 - 1e-4),
        rho_VV_near_1=bool(f0.spectral_radius(econ["A_VV"]) > 0.99),
    )

    # 4. geometria + K
    out["geometry"] = dict(
        n=econ["A_VV"].shape[0], eps=eps,
        rho_A_VV=f0.spectral_radius(econ["A_VV"]),
        pi_H=econ["pi_H"], alpha_H=econ["alpha_H"],
        A_VH_max=float(econ["A_VH"].max()),
        A_HV_max=float(econ["tilde_A_HV"].max()),
        l_H=econ["l_H"].tolist(),
        b_min=econ["b_min"].tolist(),
        eta_compose=econ["eta_compose"].tolist(),
        composite=(1 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"]),
    )
    isK, kinfo = f2.in_K(sol, econ)
    out["in_K"] = isK
    out["kinfo"] = kinfo
    out["violations"] = dict(
        lemmaA=(cd["Sdot_V"] <= 0), lemmaB=(cd["Sdot_H"] >= 0),
        q8=(cd["chidot"] <= 0))
    return out


def main():
    found, lowest = find_negative()
    if found is None:
        print("NO NEGATIVE REPRODUCED")
        return
    print("NEGATIVE REPRODUCED:", json.dumps(
        {k: v for k, v in found.items() if k != "econ"}, indent=2))
    ver = verify(found)
    print(json.dumps(ver, indent=2, default=float))
    (HERE / "06-negative-verification.json").write_text(
        json.dumps(dict(found={k: v for k, v in found.items()
                              if k != "econ"},
                        econ={k: (v.tolist() if isinstance(v, np.ndarray)
                                  else v)
                              for k, v in found["econ"].items()},
                        verification=ver), indent=2, default=float))


if __name__ == "__main__":
    main()
