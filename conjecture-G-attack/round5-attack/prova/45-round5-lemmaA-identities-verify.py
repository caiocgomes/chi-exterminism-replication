r"""
Round 5, atk-prova — verificação das identidades novas de Lemma A.

Identidade geral (conexão Lemma A <-> Delta, alvo T16 e rota de dominância):

    term_defl = (alpha_H * L_H * v / D2) * [Delta - eps * phm * (g A_VH Mtil b)]

derivada de pdot_H = (alpha_H v/D2)[-kappa p_H S_B + (1+r_H) eps phm g A_VH S_B]
com q_H = L_H Mtil b e kappa = eps(1+r_H) g A_VH S_B m + ge. O bracket [..] é o
MESMO objeto da redução de Lemma B (exch + term_neg de Delta).

Identidade n_V=1 (prova de Lemma A — T16):

    term_defl = -(R_V - W_V)/R_V * term_wide          (0 < (R_V-W_V)/R_V < 1)
    Sdot_V    = term_vol + (W_V/R_V) * term_wide > 0  (exato, sob D2 > 0)

cancelamento exato: a parte (p_H S_B a) de pdot_H colapsa contra kappa via
phm = R_V (p_H S_B a) e g = eps A_VV R_V^2 (p_H a) (escalares comutam em n_V=1).

Checagens:
  (a) identidade geral term_defl vs Delta  — n_V=1 e n_V=2 (inclui a economia
      Delta<0 do memo 38)
  (b) identidade n_V=1: term_defl vs -(R_V-W_V)/R_V * term_wide
  (c) Sdot_V = term_vol + (W_V/R_V)*term_wide exato em n_V=1
  (d) Lemma A (Sdot_V > 0) em toda a amostra n_V=1
  (e) FD spot-check de Sdot_V vs solver (basket linear, pi_H +/- h)

Sampler retangular dirigido (n_V=1, n_H in {2,3}): A_HH near-boundary
(rho em [0.5, 0.95]), acoplamento assimétrico, cesta concentrada — as
famílias que produzem o Delta<0 em n_V=2.

Run: .venv/bin/python 45-round5-lemmaA-identities-verify.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROUND4 = HERE.parent.parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, ROUND4 / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")

rng = np.random.default_rng(20260818)


def sample_econ_nV1(n_H, directed=True):
    """n_V=1 rectangular sampler. directed=True: famílias que estressam
    A_HH near-boundary + assimetria de acoplamento + cesta concentrada."""
    if directed:
        A_VV = np.array([[rng.uniform(0.05, 0.5)]])
        A_HH = rng.uniform(0.05, 1.0, size=(n_H, n_H))
        A_HH *= rng.uniform(0.5, 0.95) / f0.spectral_radius(A_HH)
        A_VH = rng.uniform(0.05, 1.0, size=(1, n_H))
        if rng.uniform() < 0.5:                    # assimetria 10x-300x
            A_VH *= rng.uniform(1.0, 30.0)
            A_VH[:, 0] /= rng.uniform(1.0, 10.0)
        tilde_A_HV = rng.uniform(0.05, 1.0, size=(n_H, 1))
        l_H = rng.uniform(0.01, 1.0, size=n_H)
        if rng.uniform() < 0.4:
            l_H *= rng.uniform(1.0, 10.0)
            l_H[0] /= rng.uniform(1.0, 10.0)
        b_min = rng.uniform(0.05, 0.5, size=n_H)
        if rng.uniform() < 0.5:                    # cesta concentrada
            b_min[rng.integers(0, n_H)] *= rng.uniform(2.0, 6.0)
        eta_c = rng.uniform(0.1, 1.0, size=n_H)
        eta_c /= eta_c.sum()
        alpha_H = float(rng.uniform(0.05, 1.5))
        pi_H = float(rng.uniform(0.05, 0.9))
    else:
        A_VV = np.array([[rng.uniform(0.05, 0.6)]])
        A_HH = rng.uniform(0.05, 1.0, size=(n_H, n_H))
        A_HH *= rng.uniform(0.2, 0.7) / f0.spectral_radius(A_HH)
        A_VH = rng.uniform(0.05, 0.5, size=(1, n_H))
        tilde_A_HV = rng.uniform(0.05, 0.5, size=(n_H, 1))
        l_H = rng.uniform(0.2, 1.0, size=n_H)
        b_min = rng.uniform(0.05, 0.5, size=n_H)
        eta_c = rng.uniform(0.1, 1.0, size=n_H)
        eta_c /= eta_c.sum()
        alpha_H = float(rng.uniform(0.2, 1.5))
        pi_H = float(rng.uniform(0.05, 0.9))
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0)


def check_identities(sol, econ, eps):
    """Retorna as identidades (a)-(d) para um equilíbrio."""
    cd = f2.closed_dots(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    obj = f1.effective_objects(sol, econ, eps)
    W, R_V, Mtil = obj["Wdg"], obj["R_V"], obj["Mtil"]
    n_V = econ["A_VV"].shape[0]
    W_V = np.linalg.solve(np.eye(n_V) - econ["A_VV"], np.eye(n_V))

    alpha_H, L_H = econ["alpha_H"], econ["L_H"]
    g = sol["p_V"] @ econ["A_VV"] @ R_V
    m = econ["tilde_A_HV"] @ R_V @ np.ones(n_V)
    b_H = sol["b_H"]
    phm = ob["phm"]

    # (a) term_defl vs (alpha_H L_H v / D2) [Delta - eps phm (g A_VH Mtil b)]
    rhs_a = (alpha_H * L_H * ob["v"] / ob["D2"]) * (
        ob["Delta"] - eps * phm * float(g @ econ["A_VH"] @ Mtil @ b_H))
    rel_a = abs(cd["term_defl"] - rhs_a) / max(abs(cd["term_defl"]), 1e-12)

    out = dict(rel_general=float(rel_a), term_defl=cd["term_defl"],
               term_wide=cd["term_wide"], term_vol=cd["term_vol"],
               Sdot_V=cd["Sdot_V"], D2=ob["D2"], Delta=ob["Delta"])

    if n_V == 1:
        a = float(econ["A_VV"][0, 0])
        R_Vs = float(R_V[0, 0])
        W_Vs = float(W_V[0, 0])
        frac = (R_Vs - W_Vs) / R_Vs          # em (0,1)
        # (b) term_defl vs -(R_V-W_V)/R_V * term_wide
        rel_b = abs(cd["term_defl"] + frac * cd["term_wide"]) \
            / max(abs(cd["term_defl"]), 1e-12)
        # (c) Sdot_V vs term_vol + (W_V/R_V) * term_wide
        pred_c = cd["term_vol"] + (W_Vs / R_Vs) * cd["term_wide"]
        rel_c = abs(cd["Sdot_V"] - pred_c) / max(abs(cd["Sdot_V"]), 1e-12)
        out.update(rel_nV1_defl=float(rel_b), rel_nV1_total=float(rel_c),
                   frac=frac, rho_HH=float(f0.spectral_radius(econ["A_HH"])))
    return out


def main():
    n_v1 = n_v2 = 0
    worst = dict(rel_general=0.0, rel_nV1_defl=0.0, rel_nV1_total=0.0)
    n_lemA_viol = 0
    n_D2_neg = 0
    n_viable = 0
    n_attempts = 0
    results = []

    # amostra n_V=1 (n_H em {2,3})
    while n_viable < 800 and n_attempts < 30000:
        n_attempts += 1
        n_H = 2 if (n_attempts % 3) else 3
        econ = sample_econ_nV1(n_H, directed=(n_attempts % 2 == 0))
        for eps in (0.10, 0.15, 0.20):
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                continue
            chk = check_identities(sol, econ, eps)
            n_viable += 1
            n_v1 += 1
            for k in ("rel_general", "rel_nV1_defl", "rel_nV1_total"):
                worst[k] = max(worst[k], chk[k])
            if chk["Sdot_V"] <= 0:
                n_lemA_viol += 1
                results.append(dict(kind="lemmaA_viol", **chk))
            if chk["D2"] <= 0:
                n_D2_neg += 1
                results.append(dict(kind="D2_neg", **chk))

    # (e) FD spot-check + identidade geral em n_V=2 (inclui a Delta<0)
    fd_worst = 0.0
    n_fd = 0
    for econ, eps in _nV2_samples():
        sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
        if sol is None:
            continue
        chk = check_identities(sol, econ, eps)
        n_viable += 1
        n_v2 += 1
        worst["rel_general"] = max(worst["rel_general"], chk["rel_general"])
        h = 1e-4
        sp = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                               **{**econ, "pi_H": econ["pi_H"] + h})
        sm = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                               **{**econ, "pi_H": econ["pi_H"] - h})
        if sp is not None and sm is not None:
            fd = (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)
            fd_worst = max(fd_worst, abs(chk["Sdot_V"] - fd)
                           / max(abs(fd), 1e-12))
            n_fd += 1

    summary = dict(
        n_viable=n_viable, n_v1=n_v1, n_v2=n_v2, n_attempts=n_attempts,
        worst_relerr=worst,
        lemmaA_violations_nV1=n_lemA_viol, D2_negative=n_D2_neg,
        fd_spotcheck_worst=fd_worst, n_fd=n_fd,
        lemmaA_all_positive=(n_lemA_viol == 0),
    )
    (HERE / "45-round5-lemmaA-identities-results.json").write_text(
        json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


def _nV2_samples():
    """n_V=2 dirigido + a economia Delta<0 do memo 38 (do JSON 33)."""
    # economia Delta<0 (spec do memo 38)
    yield _delta_neg_econ(), 0.15
    # amostras n_V=2 (mista: uniforme do censo + near-boundary moderado)
    for _ in range(4000):
        A_VV = rng.uniform(0.05, 1.0, size=(2, 2))
        A_VV *= rng.uniform(0.05, 0.6) / f0.spectral_radius(A_VV)
        A_HH = rng.uniform(0.05, 1.0, size=(2, 2))
        A_HH *= rng.uniform(0.2, 0.9) / f0.spectral_radius(A_HH)
        A_VH = rng.uniform(0.05, 0.5, size=(2, 2))
        tilde_A_HV = rng.uniform(0.05, 0.5, size=(2, 2))
        l_H = rng.uniform(0.01, 1.0, size=2)
        if rng.uniform() < 0.5:
            l_H[1] *= rng.uniform(3.0, 10.0)
        b_min = rng.uniform(0.05, 0.5, size=2)
        if rng.uniform() < 0.5:
            b_min[rng.integers(0, 2)] *= rng.uniform(2.0, 4.0)
        eta_c = rng.uniform(0.1, 1.0, size=2)
        eta_c /= eta_c.sum()
        econ = dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                    l_H=l_H, b_min=b_min, eta_compose=eta_c,
                    alpha_H=float(rng.uniform(0.2, 1.5)),
                    pi_H=float(rng.uniform(0.05, 0.9)), L_H=1.0)
        yield econ, float(rng.choice((0.10, 0.15, 0.20)))


def _delta_neg_econ():
    """Economia Delta<0 do memo 38 (spec publicada no memo, seed 7)."""
    return dict(
        A_VV=np.array([[0.343724, 0.008496], [0.009779, 0.226943]]),
        A_HH=np.array([[0.813377, 0.315216], [0.283341, 0.122655]]),
        A_VH=np.array([[0.000672, 0.001482], [0.239893, 0.365692]]),
        tilde_A_HV=np.array([[0.016585, 0.123490], [0.051443, 0.021181]]),
        l_H=np.array([0.044700, 0.479141]),
        b_min=np.array([0.050766, 0.093591]),
        eta_compose=np.array([0.391543, 0.605835]),
        alpha_H=0.613740, pi_H=0.255820, L_H=1.0,
    )


if __name__ == "__main__":
    main()
