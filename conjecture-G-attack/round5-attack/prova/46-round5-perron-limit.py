r"""
Round 5, atk-prova — análise do limite de Perron da margem de Lemma B
(Targets A/B/C da rota de dominância).

Pergunta: existe caminho viável em que rho_s := v*Delta/(D2*(Ttil+Om_eta))
cruze -1 (Lemma B violado)? A análise de escala com os dois numéraires
(F3: p_H b = 1; F4: eps p_H m = 1) dá duas rotas de escape na fronteira
delta := 1 - (1+r_H) rho(Bhat) -> 0:

  Rota (a): l_H u -> 0 (trabalho quase ortogonal ao Perron direito de Bhat)
            -> Ttil ~ delta -> 0; base colapsa para Om_eta; Delta/D2 finito.
  Rota (b): v^T b -> 0 (cesta quase ortogonal ao Perron ESQUERDO de Bhat)
            -> Omega_b ~ 1/delta^2 enquanto D2 ~ 1/delta -> Delta/D2 -> -inf
            (potencialmente fatal). Mas b ⊥ v requer ajuste fino da cesta.

O script:
  1. objetos + dados de Perron de Bhat na economia Delta<0 (memo 38)
  2. sweep A_HH scale (replica 42) + diagnóstico do gate que morre além de
     lambda = 1 (por que delta para em 0.038 em vez de ir a 0?)
  3. sondas dirigidas: b -> perp v (projetar b_min e/ou eta_c), l_H -> perp u
     e l_H -> 0 — cada uma com re-solve canônico e rastreio de rho_s
  4. predição assintótica rank-1 (S_B ~ (1/delta) u v^T / (v^T u)) vs valores
     observados — convergência da saturação.

Run: .venv/bin/python 46-round5-perron-limit.py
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


def base_econ():
    """Economia Delta<0 do memo 38 (spec publicada)."""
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


def perron_data(Bhat):
    """Perron direito u e esquerdo vT de Bhat >= 0 (maior autovalor real)."""
    evals, evecs = np.linalg.eig(Bhat)
    k = int(np.argmax(np.abs(evals)))
    rho = float(np.real(evals[k]))
    u = np.abs(np.real(evecs[:, k]))
    u = u / u.sum()
    # left: Bhat.T has same eigenvalues
    evalsL, evecsL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evalsL)))
    vT = np.abs(np.real(evecsL[:, kL]))
    vT = vT / vT.sum()
    return rho, u, vT


def full_report(sol, econ, eps, label):
    """Objetos de Lemma B + dados de Perron + rho_s + margem."""
    obj = f1.effective_objects(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    r_H = sol["r_H"]
    Bhat = obj["Bhat"]
    rho, u, vT = perron_data(Bhat)
    delta = 1.0 - (1.0 + r_H) * rho
    l_H = econ["l_H"]
    b_H = sol["b_H"]
    lu = float(l_H @ u)
    vb = float(vT @ b_H)
    base = ob["Ttil"] + ob["Om_eta"]
    rho_s = ob["v"] * ob["Delta"] / (ob["D2"] * base) if base > 0 else np.nan
    return dict(
        label=label, r_H=r_H, r_V=sol["r_V"], chi=sol["chi"],
        rho_Bhat=rho, delta=delta, lu=lu, vb=vb,
        D2=ob["D2"], Delta=ob["Delta"], Ttil=ob["Ttil"], Om_eta=ob["Om_eta"],
        v=ob["v"], Omega_b=ob["Om_b"], u1=ob["u1"], phm=ob["phm"],
        term_pos=ob["term_pos"], exch=ob["exch"], term_neg=ob["term_neg"],
        margin=ob["margin"], rho_s=rho_s,
        sB_max=float(np.abs(obj["S_B"]).max()),
    )


def solve_or_none(econ, eps=0.15):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)


def sweep_AHH():
    """Sweep lambda * A_HH com diagnóstico do gate de morte."""
    out = []
    econ = base_econ()
    for lam in [0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99, 0.995, 1.0,
                1.001, 1.002, 1.003]:
        e2 = dict(econ)
        e2["A_HH"] = lam * econ["A_HH"]
        sol = solve_or_none(e2)
        if sol is None:
            out.append(dict(label=f"lam={lam:.3f}", solved=False,
                            rho_HH=float(f0.spectral_radius(e2["A_HH"]))))
            if lam > 1.0:
                # diagnóstico: qual gate falha?
                out[-1]["death"] = death_diagnosis(e2)
            continue
        r = full_report(sol, e2, 0.15, f"lam={lam:.3f}")
        out.append(r)
    return out


def death_diagnosis(econ):
    """Descobre por que o solver devolve None: bissecções, gate, chi."""
    diag = {}
    n_V, n_H = econ["A_VV"].shape[0], econ["A_HH"].shape[0]
    rho_HH = f0.spectral_radius(econ["A_HH"])
    diag["rho_HH"] = float(rho_HH)
    diag["r_H_max"] = 1.0 / rho_HH - 1.0
    # V-block com p_H inicial
    p_H0 = np.ones(n_H)
    I_H = np.eye(n_H)
    I_V = np.eye(n_V)
    M_V = I_V - (1.0 + 0.0) * econ["A_VV"]
    p_V0 = np.linalg.solve(M_V.T, 0.15 * (p_H0 @ econ["tilde_A_HV"]))
    diag["p_V0_nonneg"] = bool((p_V0 >= 0).all())
    # bracket do H-block em r_H = lo e hi (com p_V do equilíbrio V aproximado)
    for r_H in (1e-9, (1.0 / rho_HH - 1.0) * 0.999):
        M = I_H - (1.0 + r_H) * econ["A_HH"]
        try:
            p_H = np.linalg.solve(M.T, (1.0 + r_H) * (p_V0 @ econ["A_VH"]
                                                      + econ["l_H"]))
            ph = p_H @ (econ["b_min"] + econ["pi_H"] * econ["alpha_H"]
                        * econ["eta_compose"])
            diag[f"f(rH={r_H:.2e})"] = float(ph - 1.0)
        except np.linalg.LinAlgError:
            diag[f"f(rH={r_H:.2e})"] = "singular"
    return diag


def probe_basket_perp():
    """Rota (b): cesta b = b_min + c*eta_c com (b_min, eta_c) projetados em
    perp(vT de Bhat). Varre a fração de projeção ortogonal t de 0 a 1."""
    out = []
    econ = base_econ()
    sol0 = solve_or_none(econ)
    rho, u, vT = perron_data(
        f1.effective_objects(sol0, econ, 0.15)["Bhat"])
    # projetor em perp(vT)
    P = np.eye(2) - np.outer(vT, vT) / float(vT @ vT)
    b_min0 = econ["b_min"].copy()
    eta0 = econ["eta_compose"].copy()
    for t in [0.0, 0.3, 0.6, 0.9, 0.99, 0.999, 0.9999, 1.0]:
        e2 = dict(econ)
        e2["b_min"] = (1 - t) * b_min0 + t * (P @ b_min0)
        e2["b_min"] = np.maximum(e2["b_min"], 1e-4)
        e2["eta_compose"] = (1 - t) * eta0 + t * (P @ eta0)
        nrm = e2["eta_compose"].sum()
        if nrm <= 0:
            e2["eta_compose"] = P @ eta0 + 1e-6
            nrm = e2["eta_compose"].sum()
        e2["eta_compose"] = e2["eta_compose"] / nrm
        sol = solve_or_none(e2)
        if sol is None:
            out.append(dict(label=f"bperp t={t:.4f}", solved=False,
                            death=death_diagnosis(e2)))
            continue
        r = full_report(sol, e2, 0.15, f"bperp t={t:.4f}")
        out.append(r)
    return out


def probe_lH_perp_u():
    """Rota (a): l_H -> perp(u) e l_H -> 0 (ambas as direções de colapso)."""
    out = []
    econ = base_econ()
    sol0 = solve_or_none(econ)
    rho, u, vT = perron_data(
        f1.effective_objects(sol0, econ, 0.15)["Bhat"])
    P = np.eye(2) - np.outer(u, u) / float(u @ u)
    l0 = econ["l_H"].copy()
    for t in [0.0, 0.3, 0.6, 0.9, 0.99, 0.999, 0.9999]:
        e2 = dict(econ)
        e2["l_H"] = (1 - t) * l0 + t * (P @ l0)
        e2["l_H"] = np.maximum(e2["l_H"], 1e-6)
        sol = solve_or_none(e2)
        if sol is None:
            out.append(dict(label=f"lperp t={t:.4f}", solved=False,
                            death=death_diagnosis(e2)))
            continue
        r = full_report(sol, e2, 0.15, f"lperp t={t:.4f}")
        out.append(r)
    for s in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]:
        e2 = dict(econ)
        e2["l_H"] = s * l0
        sol = solve_or_none(e2)
        if sol is None:
            out.append(dict(label=f"lscale s={s}", solved=False,
                            death=death_diagnosis(e2)))
            continue
        r = full_report(sol, e2, 0.15, f"lscale s={s}")
        out.append(r)
    return out


def probe_eta_scale():
    """Rota eta_c -> 0: a c-direction colapsa; margem ~ t*bracket, rho_s
    tende ao quociente assintótico — o limite mais afiado da dominância."""
    out = []
    econ = base_econ()
    eta0 = econ["eta_compose"].copy()
    for t in [1.0, 0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001]:
        e2 = dict(econ)
        e2["eta_compose"] = t * eta0
        sol = solve_or_none(e2)
        if sol is None:
            out.append(dict(label=f"etascale t={t:.4f}", solved=False,
                            death=death_diagnosis(e2)))
            continue
        r = full_report(sol, e2, 0.15, f"etascale t={t:.4f}")
        out.append(r)
    return out


def rank1_prediction(sol, econ, eps):
    """Predição assintótica rank-1 de rho_s a partir dos dados de Perron."""
    obj = f1.effective_objects(sol, econ, eps)
    ob = f3.lemmaB_objects(sol, econ, eps)
    p_H, r_H = sol["p_H"], sol["r_H"]
    Bhat = obj["Bhat"]
    rho, u, vT = perron_data(Bhat)
    delta = 1.0 - (1.0 + r_H) * rho
    t = 1.0 + r_H
    lu = float(econ["l_H"] @ u)
    vb = float(vT @ sol["b_H"])
    vu = float(vT @ u)
    if delta <= 0 or abs(lu) < 1e-12 or abs(vu) < 1e-12:
        return None
    W = obj["Wdg"]
    Mtil = obj["Mtil"]
    m = econ["tilde_A_HV"] @ obj["R_V"] @ np.ones(econ["A_VV"].shape[0])
    g = sol["p_V"] @ econ["A_VV"] @ obj["R_V"]
    ge = float(g.sum())
    # numeraires F3/F4 impostos na escala
    u1_as = (t / delta ** 2) * lu * vb / vu ** 2
    phm_as = (t / delta ** 2) * lu * float(vT @ m) / vu ** 2
    s_b_as = float(g @ econ["A_VH"] @ u) * vb / (delta * vu)
    s_m_as = float(g @ econ["A_VH"] @ u) * float(vT @ m) / (delta * vu)
    u2_as = float(g @ econ["A_VH"] @ u) * vb / (delta * vu)
    kappa_as = eps * t * s_m_as + ge
    D2_as = u1_as * kappa_as - t * u2_as * eps * phm_as
    Om_b_as = (t / delta ** 2) * lu * float(vT @ W @ Mtil @ sol["b_H"]) / vu ** 2
    term_pos_as = eps * phm_as * float(g @ econ["A_VH"] @ Mtil @ sol["b_H"])
    term_neg_as = -ge * Om_b_as
    Delta_as = term_pos_as + term_neg_as
    v_as = (t / delta) * lu * float(vT @ econ["eta_compose"]) / vu
    Ttil_as = float(econ["l_H"] @ Mtil @ econ["eta_compose"])
    Om_eta_as = (t / delta) * lu * float(vT @ W @ Mtil
                                         @ econ["eta_compose"]) / vu
    base_as = Ttil_as + Om_eta_as
    rho_s_as = v_as * Delta_as / (D2_as * base_as) if base_as > 0 else np.nan
    return dict(delta=delta, D2_as=D2_as, Delta_as=Delta_as, v_as=v_as,
                Ttil_as=Ttil_as, Om_eta_as=Om_eta_as, rho_s_as=rho_s_as)


def main():
    results = dict(
        sweep_AHH=sweep_AHH(),
        probe_basket_perp=probe_basket_perp(),
        probe_lH_perp_u=probe_lH_perp_u(),
        probe_eta_scale=probe_eta_scale(),
    )
    # predição rank-1 nos pontos viáveis do sweep + escalas profundas
    r1 = []
    econ = base_econ()
    for lam in [0.6, 0.8, 0.9, 0.98, 0.995, 1.0]:
        e2 = dict(econ)
        e2["A_HH"] = lam * econ["A_HH"]
        sol = solve_or_none(e2)
        if sol is None:
            continue
        pr = rank1_prediction(sol, e2, 0.15)
        act = full_report(sol, e2, 0.15, f"lam={lam:.3f}")
        if pr is not None:
            r1.append(dict(lam=lam, actual=act["rho_s"], pred=pr["rho_s_as"],
                           Delta_act=act["Delta"], Delta_pred=pr["Delta_as"],
                           D2_act=act["D2"], D2_pred=pr["D2_as"]))
    for s in [0.2, 0.05, 0.01, 0.002, 0.001]:
        e2 = dict(econ)
        e2["l_H"] = s * econ["l_H"]
        sol = solve_or_none(e2)
        if sol is None:
            continue
        pr = rank1_prediction(sol, e2, 0.15)
        act = full_report(sol, e2, 0.15, f"lscale s={s}")
        if pr is not None:
            r1.append(dict(lam=f"s={s}", actual=act["rho_s"], pred=pr["rho_s_as"],
                           Delta_act=act["Delta"], Delta_pred=pr["Delta_as"],
                           D2_act=act["D2"], D2_pred=pr["D2_as"],
                           v_act=act["v"], Om_b_act=act["Omega_b"]))
    results["rank1_check"] = r1

    out_path = HERE / "46-round5-perron-limit-results.json"
    out_path.write_text(json.dumps(results, indent=2))
    # print compacto
    for sec in ("sweep_AHH", "probe_basket_perp", "probe_lH_perp_u",
                "probe_eta_scale"):
        print(f"== {sec}")
        for row in results[sec]:
            if not row.get("solved", True):
                print(f"  {row['label']}: NAO SOLVE {row.get('death', '')}")
                continue
            print(f"  {row['label']}: delta={row['delta']:.5f} "
                  f"rho_s={row['rho_s']:.4f} margin={row['margin']:.4f} "
                  f"D2={row['D2']:.2f} Delta={row['Delta']:.2f} "
                  f"chi={row['chi']:.4f} rV={row['r_V']:.4f} "
                  f"v={row['v']:.3f} Om_b={row['Omega_b']:.2f} "
                  f"Ttil={row['Ttil']:.4f} Om_eta={row['Om_eta']:.4f}")
    print("== rank1_check")
    for row in r1:
        print(f"  {row['lam']}: rho_s actual={row['actual']:.4f} "
              f"pred={row['pred']:.4f} | Delta act={row['Delta_act']:.2f} "
              f"pred={row['Delta_pred']:.2f} | D2 act={row['D2_act']:.2f} "
              f"pred={row['D2_pred']:.2f}")


if __name__ == "__main__":
    main()
