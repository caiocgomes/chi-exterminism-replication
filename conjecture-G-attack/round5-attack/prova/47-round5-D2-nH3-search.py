r"""
Round 5, atk-prova — busca dirigida de D2 <= 0 em n_V=1, n_H >= 3 (T7).

Teorema (memo 43): em n_V=1, n_H=2, D2/g = u1 + eps(1+r_H) det[(p_H S_B;
A_VH S_B)](b, m) com a estrutura duplo-numéraire (p_H b = 1 = eps p_H m) ->
D2/g >= 1 - (1+r_H) rho(A_HH) > 0. Em n_H >= 3 o determinante vira soma de
menores 2x2 (fórmula de Cauchy-Binet) e a rota de adjunta do teorema n_H=2
não generaliza direto; o caminho do coord é a fatoração de Gram + duplo
numéraire.

Aqui: evidência computacional dirigida n_H in {3,4} (famílias near-boundary
rho(A_HH) ate 0.98, acoplamento assimétrico, cesta concentrada, l_H assimétrico)
+ verificação numérica da fatoração D2/g = u1 + eps(1+r_H)*det2x2 na base.

Também: causa-raiz da morte do bperp t>=0.9 do script 46 — f(r_H) = p_H b - 1
com p_V(r_H) resolvido (não congelado) num grid, para ver se o bracket
[lo, hi] com f(lo)<0<f(hi) tem raiz real que o bisector perde.

Run: .venv/bin/python 47-round5-D2-nH3-search.py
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
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")

rng = np.random.default_rng(20260816)


def sample_nV1(n_H, rho_max=0.95):
    """n_V=1 dirigido near-boundary. Duas familias:
    (a) receita do script 45 (rho em [0.5, 0.95], l, b fixos);
    (b) boundary-consistent: rho em [0.7, 0.98] com l_H, b_min E c*eta_c
    escalados por s = 0.3*(1-rho)/(l0*b0 + c0) — o numeraire
    p_H(0)*b ~ (l*s)(I-A)^-1 (b_min*s + c*eta_c) exige a escala nos tres
    (o termo c*eta_c fica O(0.08) e nao escala com b_min -> f(0) > 0 mata)."""
    A_VV = np.array([[rng.uniform(0.05, 0.5)]])
    if rng.uniform() < 0.4 and n_H >= 3:
        # familia rank-1 Perron: A_HH = rho*(u vT)/(vT u) + ruido pequeno
        # (concentra a fronteira numa direção; factível com a escala abaixo)
        u = rng.uniform(0.1, 1.0, size=n_H)
        vT = rng.uniform(0.1, 1.0, size=n_H)
        rho_draw = rng.uniform(0.8, min(rho_max, 0.985))
        A_HH = rho_draw * np.outer(u, vT) / float(vT @ u)
        A_HH += rng.uniform(0.0, 0.02, size=(n_H, n_H))
    else:
        A_HH = rng.uniform(0.05, 1.0, size=(n_H, n_H))
        rho_draw = rng.uniform(0.5, rho_max)
        A_HH *= rho_draw / f0.spectral_radius(A_HH)
    A_VH = rng.uniform(0.05, 1.0, size=(1, n_H))
    if rng.uniform() < 0.5:
        A_VH *= rng.uniform(1.0, 30.0)
        A_VH[:, 0] /= rng.uniform(1.0, 10.0)
    tilde_A_HV = rng.uniform(0.05, 1.0, size=(n_H, 1))
    l_H = rng.uniform(0.01, 1.0, size=n_H)
    if rng.uniform() < 0.4:
        l_H *= rng.uniform(1.0, 10.0)
        l_H[0] /= rng.uniform(1.0, 10.0)
    b_min = rng.uniform(0.05, 0.5, size=n_H)
    if rng.uniform() < 0.5:
        b_min[rng.integers(0, n_H)] *= rng.uniform(2.0, 6.0)
    eta_c = rng.uniform(0.1, 1.0, size=n_H)
    eta_c /= eta_c.sum()
    alpha_H = float(rng.uniform(0.05, 1.5))
    pi_H = float(rng.uniform(0.05, 0.9))
    if rho_draw > 0.7:                       # familia boundary-consistent
        c0 = float(alpha_H * pi_H * eta_c.sum())
        l0, b0 = float(l_H.sum()), float(b_min.sum())
        s = 0.3 * (1.0 - rho_draw) / max(l0 * b0 + c0, 1e-9)
        s = min(max(s, 1e-4), 1.0)
        l_H = l_H * s
        b_min = b_min * s
        alpha_H = alpha_H * s
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta_c,
                alpha_H=alpha_H, pi_H=pi_H, L_H=1.0)


def check_D2(sol, econ, eps):
    """D2, razao D2/g, u1, e a fatoracao do memo 43 (n_H=2 so como sanity)."""
    ob = f3.lemmaB_objects(sol, econ, eps)
    obj = f1.effective_objects(sol, econ, eps)
    p_H = sol["p_H"]
    n_H = econ["A_HH"].shape[0]
    A_VH = econ["A_VH"]
    b_H = sol["b_H"]
    m = obj["m"]
    S_B = obj["S_B"]
    g = (sol["p_V"] @ econ["A_VV"] @ obj["R_V"]).item()
    ge = g
    # det2x2: com n_V=1, A_VH e linha 1 x n_H; o "det" do memo 43 usa as
    # linhas (p_H S_B) e (A_VH S_B) — para n_H=2 apenas.
    det2 = None
    if n_H == 2:
        P1 = p_H @ S_B
        P2 = A_VH[0] @ S_B
        det2 = P1[0] * P2[1] - P1[1] * P2[0]
        lhs = ob["D2"] / ge
        rhs = ob["u1"] + eps * (1.0 + sol["r_H"]) * det2
        det2 = dict(value=float(det2), rel=float(abs(lhs - rhs) / max(abs(lhs), 1e-12)))
    return dict(D2=ob["D2"], D2_over_g=ob["D2"] / ge if ge > 0 else None,
                u1=ob["u1"], kappa=ob["kappa"], delta_rho_HH=(
                    1.0 - (1.0 + sol["r_H"])
                    * f0.spectral_radius(obj["Bhat"])),
                det2=det2, chi=sol["chi"])


def search(n_H, n_target=1500, eps_list=(0.10, 0.15, 0.20)):
    n_viable = n_D2neg = n_attempts = 0
    worst_rel = 0.0
    worst_margin = None
    for _ in range(30000):
        if n_viable >= n_target:
            break
        n_attempts += 1
        econ = sample_nV1(n_H)
        for eps in eps_list:
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0.0 < sol["chi"] < 1.0):
                continue
            n_viable += 1
            chk = check_D2(sol, econ, eps)
            if chk["D2"] <= 0:
                n_D2neg += 1
            if chk["det2"] is not None:
                worst_rel = max(worst_rel, chk["det2"]["rel"])
            if worst_margin is None or chk["D2_over_g"] < worst_margin:
                worst_margin = chk["D2_over_g"]
    return dict(n_H=n_H, n_viable=n_viable, n_attempts=n_attempts,
                n_D2_negative=n_D2neg, worst_factor_rel=worst_rel,
                min_D2_over_g=worst_margin)


def bperp_death_probe():
    """f(r_H) = p_H b - 1 com p_V(r_H) resolvido, na cesta bperp t=0.9.
    Inclui tentativa com max_outer=500 (artefato de convergência do fixed
    point externo vs infeasibilidade estrutural)."""
    eps = 0.15
    econ = dict(
        A_VV=np.array([[0.343724, 0.008496], [0.009779, 0.226943]]),
        A_HH=np.array([[0.813377, 0.315216], [0.283341, 0.122655]]),
        A_VH=np.array([[0.000672, 0.001482], [0.239893, 0.365692]]),
        tilde_A_HV=np.array([[0.016585, 0.123490], [0.051443, 0.021181]]),
        l_H=np.array([0.044700, 0.479141]),
        b_min=np.array([0.050766, 0.093591]),
        eta_compose=np.array([0.391543, 0.605835]),
        alpha_H=0.613740, pi_H=0.255820, L_H=1.0,
    )
    sol0 = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econ)
    _, _, vT = _perron(econ, sol0)
    P = np.eye(2) - np.outer(vT, vT) / float(vT @ vT)
    e2 = dict(econ)
    e2["b_min"] = np.maximum(0.1 * econ["b_min"] + 0.9 * (P @ econ["b_min"]), 1e-4)
    eta_p = P @ econ["eta_compose"] + 1e-6
    e2["eta_compose"] = eta_p / eta_p.sum()

    n_V, n_H = 2, 2
    rho_HH = f0.spectral_radius(e2["A_HH"])
    rH_max = 1.0 / rho_HH - 1.0
    grid = np.linspace(1e-6, 0.999 * rH_max, 200)
    rV_min = 1.0 / f0.spectral_radius(e2["A_VV"]) - 1.0
    I_V = np.eye(n_V)
    I_H = np.eye(n_H)
    b_H = e2["b_min"] + e2["pi_H"] * e2["alpha_H"] * e2["eta_compose"]
    fs = []
    for r_H in grid:
        t = 1.0 + r_H
        # fixed point p_V = normalize(eps p_H(p_V) A~_HV R_V(r_V(p_H))),
        # com r_V pinado pela soma (bisseccao a cada iteracao).
        try:
            p_V = np.ones(n_V) / n_V
            for _ in range(30):
                M_H = I_H - t * e2["A_HH"]
                p_H = np.linalg.solve(M_H.T, t * (p_V @ e2["A_VH"] + e2["l_H"]))
                lo, hi = 0.0, 0.999 * rV_min
                for _ in range(60):
                    rV = 0.5 * (lo + hi)
                    R_V = np.linalg.solve(I_V - (1.0 + rV) * e2["A_VV"], I_V)
                    s = float((eps * (p_H @ e2["tilde_A_HV"]) @ R_V).sum())
                    if s > 1.0:
                        hi = rV
                    else:
                        lo = rV
                rV = 0.5 * (lo + hi)
                R_V = np.linalg.solve(I_V - (1.0 + rV) * e2["A_VV"], I_V)
                pV = eps * (p_H @ e2["tilde_A_HV"]) @ R_V
                pV = pV / pV.sum()
                if np.abs(pV - p_V).max() < 1e-9:
                    p_V = pV
                    break
                p_V = pV
            M_H = I_H - t * e2["A_HH"]
            p_H = np.linalg.solve(M_H.T, t * (p_V @ e2["A_VH"] + e2["l_H"]))
            fs.append(float(p_H @ b_H - 1.0))
        except np.linalg.LinAlgError:
            fs.append(np.nan)
    fs = np.array(fs)
    signs = np.sign(fs)
    n_cross = int(np.sum(np.diff(signs) != 0))
    # solver real com mais iteracoes do fixed point externo
    sol_extra = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                                  max_outer=500, **e2)
    # gates no ponto de cruzamento (sistema convergido do probe)
    gate = None
    try:
        idx = np.where(np.diff(signs) != 0)[0][0]
        r_H_star = 0.5 * (grid[idx] + grid[idx + 1])
        t = 1.0 + r_H_star
        # reconverge p_V no r_H_star (mesmo fixed point do grid)
        p_V = np.ones(n_V) / n_V
        for _ in range(60):
            M_H = I_H - t * e2["A_HH"]
            p_H = np.linalg.solve(M_H.T, t * (p_V @ e2["A_VH"] + e2["l_H"]))
            lo, hi = 0.0, 0.999 * rV_min
            for _ in range(80):
                rV = 0.5 * (lo + hi)
                R_V = np.linalg.solve(I_V - (1.0 + rV) * e2["A_VV"], I_V)
                if float((eps * (p_H @ e2["tilde_A_HV"]) @ R_V).sum()) > 1.0:
                    hi = rV
                else:
                    lo = rV
            rV = 0.5 * (lo + hi)
            R_V = np.linalg.solve(I_V - (1.0 + rV) * e2["A_VV"], I_V)
            pV = eps * (p_H @ e2["tilde_A_HV"]) @ R_V
            pV = pV / pV.sum()
            if np.abs(pV - p_V).max() < 1e-10:
                p_V = pV
                break
            p_V = pV
        W_Vb = np.linalg.solve(I_V - e2["A_VV"], I_V)
        Btil = e2["A_HH"] + eps * e2["tilde_A_HV"] @ W_Vb @ e2["A_VH"]
        rho_Btil = f0.spectral_radius(Btil)
        q_H = np.linalg.solve(I_H - Btil, b_H * 1.0)
        q_V = W_Vb @ (e2["A_VH"] @ q_H)
        SigV = float(p_V @ e2["A_VH"] @ q_H) - eps * float(p_H @ e2["tilde_A_HV"] @ q_V)
        SigH = (r_H_star / (1.0 + r_H_star)) * float(p_H @ q_H)
        chi_v = SigV / (SigV + SigH) if SigV + SigH > 0 else -1.0
        gate = dict(r_H_star=r_H_star, p_H_nonneg=bool((p_H >= 0).all()),
                    p_V_nonneg=bool((p_V >= 0).all()),
                    rho_Btil=rho_Btil, q_H_nonneg=bool((q_H >= 0).all()),
                    res_H=float(np.max(np.abs(
                        p_H @ (I_H - t * e2["A_HH"])
                        - t * (p_V @ e2["A_VH"] + e2["l_H"])))),
                    res_numeraire=float(abs(float(p_H @ b_H) - 1.0)),
                    res_Vsum=float(abs(float(p_V.sum()) - 1.0)),
                    SigmaV=SigV, SigmaH=SigH, chi=chi_v)
    except Exception as exc:                      # pragma: no cover
        gate = dict(error=str(exc))
    return dict(rH_max=rH_max,
                f_min=float(np.nanmin(fs)), f_max=float(np.nanmax(fs)),
                n_crossings=n_cross,
                at_rH_min=float(fs[0]), at_rH_max=float(fs[-1]),
                solver_maxouter500=(sol_extra is not None),
                gate_at_crossing=gate)


def _perron(econ, sol):
    obj = f1.effective_objects(sol, econ, 0.15)
    Bhat = obj["Bhat"]
    evals, evecs = np.linalg.eig(Bhat)
    k = int(np.argmax(np.abs(evals)))
    rho = float(np.real(evals[k]))
    u = np.abs(np.real(evecs[:, k])); u = u / u.sum()
    evalsL, evecsL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evalsL)))
    vT = np.abs(np.real(evecsL[:, kL])); vT = vT / vT.sum()
    return rho, u, vT


def diagnose_nH4():
    """Qual gate mata a viabilidade em n_H=4 near-boundary? (uma amostra)."""
    n_H = 4
    for _ in range(50):
        econ = sample_nV1(n_H, rho_max=0.98)
        if f0.spectral_radius(econ["A_HH"]) < 0.93:
            continue
        A_VV, A_HH = econ["A_VV"], econ["A_HH"]
        A_VH, tAHV = econ["A_VH"], econ["tilde_A_HV"]
        l_H, b_min, eta_c = econ["l_H"], econ["b_min"], econ["eta_compose"]
        n_V = 1
        I_V, I_H = np.eye(n_V), np.eye(n_H)
        rho_VV = f0.spectral_radius(A_VV)
        rH_max = 1.0 / f0.spectral_radius(A_HH) - 1.0
        # passo 1: H-block em r_H=0 com p_V = e (aproximação)
        p_V = np.ones(n_V)
        p_H0 = np.linalg.solve(I_H - A_HH, (p_V @ A_VH + l_H))
        b_H = b_min + econ["pi_H"] * econ["alpha_H"] * eta_c
        f0v = float(p_H0 @ b_H) - 1.0
        # V-bracket: f(0)
        p_V0 = np.linalg.solve(I_V - A_VV, 0.15 * (np.ones(n_H) @ tAHV))
        fV0 = float(p_V0.sum()) - 1.0
        q_H = np.linalg.solve(I_H - (A_HH + 0.15 * tAHV @ W_V0(A_VV) @ A_VH),
                              b_H)
        return dict(rho_HH=float(f0.spectral_radius(A_HH)),
                    f_H_at_0=f0v, f_V_at_0=fV0, q_H_nonneg=bool((q_H >= 0).all()))
    return dict(note="nenhuma amostra com rho>=0.93")


def W_V0(A_VV):
    return np.linalg.solve(np.eye(A_VV.shape[0]) - A_VV, np.eye(A_VV.shape[0]))


def main():
    results = dict(nH3=search(3), nH4=search(4))
    results["nH4_diag"] = diagnose_nH4()
    results["bperp_t09_death"] = bperp_death_probe()
    (HERE / "47-round5-D2-nH3-results.json").write_text(
        json.dumps(results, indent=2))
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
