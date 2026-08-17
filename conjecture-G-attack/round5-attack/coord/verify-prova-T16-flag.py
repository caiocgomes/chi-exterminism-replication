r"""
coord — verificação do pacote atk-prova (16/08/2026), dois alvos:

  A. FLAG memo 44: auxiliares (Omega_b, u1, phm, Ttil, Om_eta) no relato do
     memo 44 vs a economia Delta<0 do memo 38. A frente reporta que os
     auxiliares do memo 44 (Omega_b=80.64, u1=33.13, phm=29.48, Ttil=1.871,
     Om_eta=0.650) NAO fecham com a decomposicao exata term_neg = -ge*Om_b
     na economia do memo 38 (ge=5.101, Omega_b=4.297, u1=24.46, phm=165.0,
     Ttil=1.961, Om_eta=0.560), embora os objetos do veredito (Delta, D2,
     term_pos, exch, term_neg, v, margem, rho_s, chi, r_V) coincidam a 4
     algarismos. Este script confere a decomposicao e o fechamento
     ge*Om_b = -term_neg na economia do memo 38.

  B. Teste adversarial do TEOREMA T16 (Lemma A n_V=1, memo 45): a prova e
     incondicional modulo D2 > 0. Teste o canto falsificador do round 5 em
     n_V=1: pi_H -> 1, alpha_H pequeno, A_VH extremo (ate ~5), cesta
     concentrada (max_share >= 0.85), chi_0 baixo — a regiao que quebrou
     Lemma A/B/Q8 em n_V=2 (F14). Se Lemma A (Sdot_V > 0) ou Lemma B
     (margin > 0) violarem em n_V=1 viavel, o teorema tem buraco.

Run: .venv/bin/python verify-prova-T16-flag.py
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent

BUSCA = ATTACK / "round5-attack" / "busca"
AMOSTRAL = ATTACK / "round5-attack" / "amostral"
PROVA = ATTACK / "round5-attack" / "prova"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


f0 = load("f0", ATTACK / "25-round4-F0-dictionary.py")
f1 = load("f1", ATTACK / "26-round4-F1-identities.py")
f2 = load("f2", ATTACK / "27-round4-F2-census.py")
f3 = load("f3", ATTACK / "29-round4-F3-lemmaB.py")


def solve(econ, eps, basket="linear", tol=1e-10, max_outer=2000):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, tol=tol,
                             max_outer=max_outer, **econ)


def memo38_econ():
    """Economia Delta<0 do memo 38 (spec publicada, seed 7)."""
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


def partA():
    print("=" * 78)
    print("(A) FLAG memo 44: economia do memo 38 em eps=0.15")
    econ = memo38_econ()
    sol = solve(econ, 0.15)
    if sol is None:
        print("  solver None — flag nao verificavel")
        return
    ob = f3.lemmaB_objects(sol, econ, 0.15)
    cd = f2.closed_dots(sol, econ, 0.15)
    print(f"  r_V={sol['r_V']:.6f} r_H={sol['r_H']:.6f} chi={sol['chi']:.6f} "
          f"res={sol['system_residual']:.1e}")
    print(f"  auxiliares: ge={ob['ge']:.4f} Om_b={ob['Om_b']:.4f} "
          f"u1={ob['u1']:.4f} phm={ob['phm']:.4f} Ttil={ob['Ttil']:.4f} "
          f"Om_eta={ob['Om_eta']:.4f}")
    print(f"  fechamento: ge*Om_b = {ob['ge']*ob['Om_b']:.4f} vs "
          f"-term_neg = {-ob['term_neg']:.4f} (relerr "
          f"{abs(f1.relerr(ob['ge']*ob['Om_b'], -ob['term_neg'])):.1e})")
    print(f"  veredito: Delta={ob['Delta']:.4f} D2={ob['D2']:.4f} "
          f"margin={ob['margin']:.4f} rho_s="
          f"{ob['v']*ob['Delta']/(ob['D2']*(ob['Ttil']+ob['Om_eta'])):.4f}")
    print(f"  front (memo 45): ge=5.101 Om_b=4.297 u1=24.46 phm=165.0 "
          f"Ttil=1.961 Om_eta=0.560")
    print(f"  memo 44:         Om_b=80.64 u1=33.13 phm=29.48 Ttil=1.871 "
          f"Om_eta=0.650  <-- esperado divergir (outro ponto)")


def sample_corner_nV1(n_H, rng):
    """Canto falsificador em n_V=1: pi_H->1, alpha_H pequeno, A_VH extremo,
    cesta concentrada (max_share alto), A_HH near-boundary."""
    A_VV = np.array([[rng.uniform(0.05, 0.5)]])
    A_HH = rng.uniform(0.05, 1.0, size=(n_H, n_H))
    A_HH *= rng.uniform(0.5, 0.95) / f0.spectral_radius(A_HH)
    A_VH = rng.uniform(0.05, 1.0, size=(1, n_H))
    A_VH *= rng.uniform(1.0, 5.0)                     # acoplamento extremo
    A_VH[:, 0] /= rng.uniform(1.0, 20.0)              # assimetria forte
    tilde_A_HV = rng.uniform(0.05, 1.0, size=(n_H, 1))
    l_H = rng.uniform(0.005, 0.5, size=n_H)
    if rng.uniform() < 0.5:
        l_H *= rng.uniform(1.0, 10.0)
        l_H[0] /= rng.uniform(1.0, 10.0)
    b_min = rng.uniform(0.005, 0.2, size=n_H)
    b_min[rng.integers(0, n_H)] *= rng.uniform(3.0, 20.0)  # cesta concentrada
    eta_c = rng.uniform(0.1, 1.0, size=n_H)
    eta_c /= eta_c.sum()
    return dict(
        A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV, l_H=l_H,
        b_min=b_min, eta_compose=eta_c, L_H=1.0,
        alpha_H=float(rng.uniform(0.005, 0.15)),       # alpha_H pequeno
        pi_H=float(rng.uniform(0.85, 0.99)),           # pi_H -> 1
    )


def partB():
    print("\n" + "=" * 78)
    print("(B) T16 adversarial: canto falsificador em n_V=1 "
          "(pi_H>0.85, alpha_H<0.15, A_VH~5, cesta concentrada)")
    rng = np.random.default_rng(20260816)
    n_viable = n_attempts = 0
    n_lemA_viol = n_margin_viol = n_D2_neg = 0
    worst_b = worst_c = 0.0
    worst_chi = 1.0
    best_maxshare = 0.0
    corner_stats = []
    while n_viable < 400 and n_attempts < 20000:
        n_attempts += 1
        n_H = 2 if (n_attempts % 2) else 3
        econ = sample_corner_nV1(n_H, rng)
        for eps in (0.10, 0.15, 0.20):
            sol = solve(econ, eps)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                continue
            cd = f2.closed_dots(sol, econ, eps)
            ob = f3.lemmaB_objects(sol, econ, eps)
            n_viable += 1
            worst_chi = min(worst_chi, float(sol["chi"]))
            b_H = sol["b_H"]
            best_maxshare = max(best_maxshare, float(b_H.max() / b_H.sum()))
            if cd["Sdot_V"] <= 0:
                n_lemA_viol += 1
                corner_stats.append(dict(kind="lemmaA",
                                         chi=float(sol["chi"]),
                                         Sdot_V=float(cd["Sdot_V"])))
            if ob["margin"] < 0:
                n_margin_viol += 1
                corner_stats.append(dict(kind="margin",
                                         chi=float(sol["chi"]),
                                         margin=float(ob["margin"])))
            if ob["D2"] <= 0:
                n_D2_neg += 1
                corner_stats.append(dict(kind="D2neg",
                                         chi=float(sol["chi"]),
                                         D2=float(ob["D2"])))
            # identidades n_V=1 (memo 45 sec. 3); sampler sempre n_V=1
            a = float(econ["A_VV"][0, 0])
            R_Vs = float(1.0 / (1.0 - (1.0 + sol["r_V"]) * a))
            W_Vs = float(1.0 / (1.0 - a))
            frac = (R_Vs - W_Vs) / R_Vs
            rel_b = abs(cd["term_defl"] + frac * cd["term_wide"]) / max(
                abs(cd["term_defl"]), 1e-12)
            pred_c = cd["term_vol"] + (W_Vs / R_Vs) * cd["term_wide"]
            rel_c = abs(cd["Sdot_V"] - pred_c) / max(abs(cd["Sdot_V"]), 1e-12)
            worst_b = max(worst_b, rel_b)
            worst_c = max(worst_c, rel_c)
            # FD spot (h=1e-4) a cada 50
            if n_viable % 50 == 0:
                h = 1e-4
                sp = solve({**econ, "pi_H": econ["pi_H"] + h}, eps)
                sm = solve({**econ, "pi_H": econ["pi_H"] - h}, eps)
                if sp is not None and sm is not None:
                    fd = (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)
                    print(f"    [n_viable={n_viable}] FD Sdot_V={fd:.6e} vs "
                          f"closed {cd['Sdot_V']:.6e} (relerr "
                          f"{abs(f1.relerr(cd['Sdot_V'], fd)):.1e})")
    print(f"  amostra: {n_attempts} tentativas -> {n_viable} viaveis")
    print(f"  Lemma A (Sdot_V>0): violacoes = {n_lemA_viol}")
    print(f"  Lemma B (margin>0): violacoes = {n_margin_viol}")
    print(f"  D2 <= 0: {n_D2_neg}")
    print(f"  identidade (b) term_defl = -(R_V-W_V)/R_V*term_wide: "
          f"pior relerr {worst_b:.1e}")
    print(f"  identidade (c) Sdot_V = term_vol + (W_V/R_V)*term_wide: "
          f"pior relerr {worst_c:.1e}")
    print(f"  cobertura do canto: min chi={worst_chi:.4f} "
          f"max max_share={best_maxshare:.4f}")
    if corner_stats:
        print(f"  VIOLACOES ({len(corner_stats)}): {corner_stats[:5]}")
    print(f"  veredito: canto falsificador em n_V=1 "
          f"{'LIMPO' if (n_lemA_viol == 0 and n_margin_viol == 0) else 'VIOLADO'}")


if __name__ == "__main__":
    partA()
    partB()
