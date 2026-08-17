r"""
r5-07-D2-nV1-symbolic.py -- T7: certificacao simbolica do teorema D2 > 0
em n_V = 1, n_H = 2 (apoio ao atk-prova, C3 / Lemma B n_V=1 incondicional).

Cadeia completa (memo 30 / 43 do atk-prova, com os objetos do round 4):

  Objetos (29-round4-F3-lemmaB.py + 26-round4-F1-identities.py, n_V=1):
    R = (1-(1+r_V)a)^{-1}  (a = A_VV escalar)
    Bhat = A_HH + eps*R*AHV*A_VH          (AHV = tilde_A_HV, coluna 2x1;
                                            A_VH linha 1x2)
    M  = I - (1+r_H)*Bhat
    S_B = M^{-1}                          (resolvente Sraffa de Bhat)
    g = p_V*a*R > 0 escalar
    m = AHV*R  (2x1; = AHV R_V e em n_V=1)
    u1 = p_H*S_B*b ; phm = p_H*S_B*m
    u2 = g*(A_VH*S_B*b) ; kappa = eps(1+r_H)*g*(A_VH*S_B*m) + g
    D2 = u1*kappa - (1+r_H)*u2*eps*phm

  Part A (fatoracao, algebra livre):
    D2 = g*[u1 + eps(1+r_H)*det2x2],  det2x2 = (p_H S_B b)(A_VH S_B m)
                                               - (p_H S_B m)(A_VH S_B b)

  Part B (Cauchy-Binet, algebra livre):
    det2x2 = det(Z)*det(S_B)*(b1 m2 - b2 m1),  Z = [[p_H],[A_VH]]

  Part C (identidade-E, no equilibrio F1+F2+F3+F4; probes numericos
    mostraram que EXIGE: p_H de equilibrio (F2), p_H b = 1 (F3),
    eps p_H m = 1 (F4+D1); l_H livre):
    Dtil*det(M) = 1 + (1+r_H)*B,  B = p_H1 b2 c12 + p_H2 b1 c21
                                      - p_H2 b2 c11 - p_H1 b1 c22
    Substituicoes: p_H = (1+r_H)*l_H*S_B  (F2), b2 = (1-p_H1 b1)/p_H2,
    m2 = (1-eps*p_H1 m1)/(eps*p_H2)  (numeraires).

  Part D (formas reduzidas, numeraires):
    (b,m) = (b1 - eps*m1)/(eps*p_H2);  Dtil = u1 + (1+r_H)det(Z)det(S_B)
                                            *(x-y)/(eps*p_H1*p_H2),
    x = p_H1 b1, y = eps p_H1 m1.

  Part E (sinal, bound):
    rho = (c11+c22+sqrt((c11-c22)^2+4 c12 c21))/2  (Perron n=2 exato);
    rho >= c11, c22 (bound diagonal de Perron);
    B + rho = p_H1 b2 c12 + p_H2 b1 c21 + p_H2 b2 (rho-c11)
            + p_H1 b1 (rho-c22) >= 0  (com p_H1 b1 + p_H2 b2 = 1);
    E >= 1 - (1+r_H) rho(A_HH) > 0  (rho(A_HH) <= rho(Bhat) por Perron
    monotono + existencia do resolvente rho((1+r_H)Bhat) < 1).

  Part F (familia A_HH = 0, Sherman-Morrison; memo 30 sec. 2):
    Bhat = t*u*v^T, t = eps*R, T = (1+r_H)*t*(A_VH*AHV):
    S_B = I + lambda*u*v^T, lambda = (1+r_H)*t/(1-T):
    Dtil = 1/(1-T) > 0.
    Hipoteses (probe numerico 2026-08-16, 2000 draws): SO o numeraire
    p_H b = 1; m DEFINICIONAL (m = R u). O numeraire eps p_H m = 1 NAO e
    hipotese: impo-lo (m2 := (1-eps p_H1 m1)/(eps p_H2)) QUEBRA m = R u e
    invalida o claim (Dtil*det(M) = 1.0056 != 1). pH livre.

  Part G (censo): D2 > 0, E > 0, E >= bound com margem, rel_E,
    D2 = g*E/det(M), witness det2x2 < 0 com D2 > 0 (2-forma indefinida).

Run: .venv/bin/python r5-07-D2-nV1-symbolic.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "r5-07-D2-nV1-results.json"

N = 2


def row(name, n):
    return sp.Matrix(1, n, lambda i, j: sp.Symbol(f"{name}{j}"))


def col(name, n):
    return sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"{name}{i}"))


def sym(name, n):
    return sp.Matrix(n, n, lambda i, j: sp.Symbol(f"{name}{i}{j}"))


def cancel_zero(name, expr, results, label, bucket="checks"):
    e = sp.expand(expr)
    flat = ([sp.cancel(x) for x in e]
            if isinstance(e, sp.MatrixBase) else [sp.cancel(e)])
    bad = [x for x in flat if x != 0]
    results[bucket].append((name, "OK" if not bad else "FAIL",
                            len(flat), len(bad), label))
    return not bad


def main():
    t0 = time.time()
    results = {"checks": [], "notes": []}
    ok = True

    # ------------------------------------------------------------------
    # simbolos (n_V = 1, n_H = 2)
    # ------------------------------------------------------------------
    a, rV, rH, eps = sp.symbols("a rV rH eps")
    c = sym("c", N)            # A_HH
    u = col("u", N)            # tilde_A_HV (2x1)
    v = row("v", N)            # A_VH (1x2)
    b = col("b", N)            # cesta (p_H b = 1 no equilibrio)
    lH = row("lH", N)          # trabalho vivo (livre; parametriza p_H)
    pH = row("pH", N)          # preco H (livre na Part A/B; equilibrio na C)
    pV = sp.Matrix(1, 1, [sp.Symbol("pV0")])
    I = sp.eye(N)

    R = 1 / (1 - (1 + rV) * a)                      # R_V escalar (n_V = 1)
    Bhat = c + eps * R * (u * v)                     # 2x2 (u*v: 2x1 x 1x2)
    M = I - (1 + rH) * Bhat
    S_B = M.inv()
    g = (pV * sp.Matrix([[a]]) * sp.Matrix([[R]]))[0]   # p_V*a*R escalar
    m = u * R                                          # 2x1

    u1 = (pH * S_B * b)[0]
    phm = (pH * S_B * m)[0]
    u2 = (g * (v * S_B * b))[0]
    kappa = eps * (1 + rH) * (g * (v * S_B * m))[0] + g
    D2 = u1 * kappa - (1 + rH) * u2 * eps * phm
    det2x2 = (pH * S_B * b)[0] * (v * S_B * m)[0] \
        - (pH * S_B * m)[0] * (v * S_B * b)[0]
    Dtil = u1 + eps * (1 + rH) * det2x2

    # ------------------------------------------------------------------
    # Part A: D2 = g * Dtil  (algebra livre)
    # ------------------------------------------------------------------
    ok &= cancel_zero("A_D2_factor", D2 - g * Dtil, results,
                      "A: D2 = g*[u1 + eps(1+rH) det2x2] (fatoracao exata)")

    # ------------------------------------------------------------------
    # Part B: Cauchy-Binet  det2x2 = det(Z) det(S_B) (b1 m2 - b2 m1)
    # ------------------------------------------------------------------
    Z = sp.Matrix([[pH[0], pH[1]], [v[0], v[1]]])
    det2x2_CB = Z.det() * S_B.det() * (b[0] * m[1] - b[1] * m[0])
    ok &= cancel_zero("B_cauchy_binet", det2x2 - det2x2_CB, results,
                      "B: det2x2 = det(Z) det(S_B) (b,m) (Cauchy-Binet exata)")

    # ------------------------------------------------------------------
    # Part C: identidade-E no equilibrio
    #   p_H = (1+r_H) l_H S_B (F2);  b2, m2 pelos numeraires
    # ------------------------------------------------------------------
    pH0 = (1 + rH) * (lH * S_B)[0]
    pH1 = (1 + rH) * (lH * S_B)[1]
    b2 = (1 - pH0 * b[0]) / pH1
    m2 = (1 - eps * pH0 * m[0]) / (eps * pH1)
    b_eq = sp.Matrix([b[0], b2])
    m_eq = sp.Matrix([m[0], m2])
    pH_eq = sp.Matrix([[pH0, pH1]])

    u1_eq = (pH_eq * S_B * b_eq)[0]
    det2x2_eq = (pH_eq * S_B * b_eq)[0] * (v * S_B * m_eq)[0] \
        - (pH_eq * S_B * m_eq)[0] * (v * S_B * b_eq)[0]
    Dtil_eq = u1_eq + eps * (1 + rH) * det2x2_eq
    E_eq = sp.expand(Dtil_eq * M.det())
    B = pH0 * b2 * c[0, 1] + pH1 * b[0] * c[1, 0] \
        - pH1 * b2 * c[0, 0] - pH0 * b[0] * c[1, 1]
    tC = time.time()
    ok &= cancel_zero("C_E_identity", E_eq - (1 + (1 + rH) * B), results,
                      "C: Dtil*det(M) = 1 + (1+rH) B no equilibrio "
                      "(F2 + numeraires; l_H livre)")
    results["notes"].append(("C_runtime_s", round(time.time() - tC, 1)))

    # ------------------------------------------------------------------
    # Part D: formas reduzidas (numeraires: pH1 b1 + pH2 b2 = 1,
    #          eps(pH1 m1 + pH2 m2) = 1), pH livre
    #   b[0] = b1, b[1] = b2;  pH[0] = p_H1, pH[1] = p_H2
    # ------------------------------------------------------------------
    b2f = (1 - pH[0] * b[0]) / pH[1]      # b2 := (1 - p_H1 b1)/p_H2
    m2f = (1 - eps * pH[0] * m[0]) / (eps * pH[1])   # m2 := (1 - eps p_H1 m1)/(eps p_H2)
    lhs = b[0] * m[1] - b[1] * m[0]
    ok &= cancel_zero("D_wedge_reduction",
                      lhs.subs({b[1]: b2f, m[1]: m2f})
                      - (b[0] - eps * m[0]) / (eps * pH[1]),
                      results,
                      "D: (b,m) = (b1 - eps m1)/(eps pH2) sob numeraires")
    # forma reduzida de Dtil (o eps da 2-forma cancela com o eps do
    # numerario: (b,m) = (x-y)/(eps pH1 pH2), x = p_H1 b1, y = eps p_H1 m1)
    x = pH[0] * b[0]
    y = eps * pH[0] * m[0]
    Dtil_red = u1 + (1 + rH) * Z.det() * S_B.det() * (x - y) / (pH[0] * pH[1])
    ok &= cancel_zero("D_Dtil_reduced",
                      (Dtil - Dtil_red).subs({b[1]: b2f, m[1]: m2f}),
                      results,
                      "D: Dtil = u1 + (1+rH) det(Z) det(S_B) (x-y)/(pH1 pH2)")

    # ------------------------------------------------------------------
    # Part E: sinal -- bound de Perron diagonal + decomposicao de B
    # ------------------------------------------------------------------
    d = c[0, 0] - c[1, 1]
    t4 = c[0, 1] * c[1, 0]
    rho = (c[0, 0] + c[1, 1] + sp.sqrt(d ** 2 + 4 * t4)) / 2
    # (i) rho satisfaz o polinomio caracteristico (quadrado do Perron)
    ok &= cancel_zero("E_perron_sq",
                      (2 * rho - c[0, 0] - c[1, 1]) ** 2
                      - ((c[0, 0] - c[1, 1]) ** 2 + 4 * c[0, 1] * c[1, 0]),
                      results,
                      "E: (2 rho - tr)^2 = (c11-c22)^2 + 4 c12 c21 "
                      "(rho = Perron n=2 exato)")
    # (ii) rho - c11 e rho - c22 tem a forma (sqrt(d^2+4t) -/+ d)/2;
    #   sqrt(d^2+4t) >= |d| porque (sqrt)^2 - d^2 = 4 c12 c21 >= 0
    ok &= cancel_zero("E_sqrt_sq",
                      (sp.sqrt(d ** 2 + 4 * t4)) ** 2 - d ** 2 - 4 * t4,
                      results,
                      "E: (sqrt)^2 - d^2 = 4 c12 c21 >= 0 (c12, c21 >= 0)")
    ok &= cancel_zero("E_rho_minus_c11",
                      2 * (rho - c[0, 0]) - (sp.sqrt(d ** 2 + 4 * t4) - d),
                      results,
                      "E: 2(rho-c11) = sqrt(d^2+4t) - d >= 0")
    ok &= cancel_zero("E_rho_minus_c22",
                      2 * (rho - c[1, 1]) - (sp.sqrt(d ** 2 + 4 * t4) + d),
                      results,
                      "E: 2(rho-c22) = sqrt(d^2+4t) + d >= 0")
    # (iii) decomposicao B + rho em termos >= 0 (com p_H1 b1 + p_H2 b2 = 1)
    B_expr = pH[0] * b[1] * c[0, 1] + pH[1] * b[0] * c[1, 0] \
        - pH[1] * b[1] * c[0, 0] - pH[0] * b[0] * c[1, 1]
    B_decomp = pH[0] * b[1] * c[0, 1] + pH[1] * b[0] * c[1, 0] \
        + pH[1] * b[1] * (rho - c[0, 0]) + pH[0] * b[0] * (rho - c[1, 1])
    ok &= cancel_zero("E_B_plus_rho",
                      B_expr + rho - B_decomp
                      - rho * (1 - pH[0] * b[0] - pH[1] * b[1]),
                      results,
                      "E: B + rho = p_H1 b2 c12 + p_H2 b1 c21 + "
                      "p_H2 b2 (rho-c11) + p_H1 b1 (rho-c22) "
                      "(so com p_H b = 1; cada termo >= 0)")

    # ------------------------------------------------------------------
    # Part F: familia A_HH = 0 (Sherman-Morrison): Dtil = 1/(1-T)
    # ------------------------------------------------------------------
    u0, u1 = u[0], u[1]
    v0, v1 = v[0], v[1]
    t = eps * R
    mu = v0 * u0 + v1 * u1               # A_VH * AHV
    T = (1 + rH) * t * mu
    lam = (1 + rH) * t / (1 - T)
    # Bhat = t u v^T;  S_B = I + lam u v^T;  pH livre, b livre
    S_B_SM = sp.eye(N) + lam * (u * v)
    u1_SM = (pH * S_B_SM * b)[0]
    det2x2_SM = (pH * S_B_SM * b)[0] * (v * S_B_SM * m)[0] \
        - (pH * S_B_SM * m)[0] * (v * S_B_SM * b)[0]
    Dtil_SM = u1_SM + eps * (1 + rH) * det2x2_SM
    b2s = (1 - pH[0] * b[0]) / pH[1]
    # SO o numeraire p_H b = 1; m fica definicional (m = R u). Impor
    # eps p_H m = 1 quebra m = R u e invalida o claim (ver docstring).
    Dtil_SM_sub = Dtil_SM.subs({b[1]: b2s})
    ok &= cancel_zero(
        "F_AHH0_Dtil", Dtil_SM_sub - 1 / (1 - T),
        results,
        "F: A_HH=0: Dtil = 1/(1-T) (p_H b = 1; m = R u definicional; pH livre)")

    # ------------------------------------------------------------------
    # Part G: censo numerico (r5_common, n_V = 1, n_H = 2)
    # ------------------------------------------------------------------
    import r5_common as rc

    def f_(x):
        aa = np.asarray(x)
        return float(aa.item()) if aa.size == 1 else float(aa)

    rng = np.random.default_rng(2026)
    n_ok = 0
    worst_relE = 0.0
    worst_relD2 = 0.0
    min_E = np.inf
    min_margin = np.inf
    min_D2 = np.inf
    n_neg_det2x2 = 0
    worst_resolv = 0.0
    min_rho_gap = np.inf
    while n_ok < 1500:
        econ = dict(
            A_VV=np.array([[rng.uniform(0.05, 0.7)]]),
            A_HH=rng.uniform(0.0, 0.7, size=(2, 2)),
            A_VH=rng.uniform(0.0, 0.6, size=(1, 2)),
            tilde_A_HV=rng.uniform(0.0, 0.6, size=(2, 1)),
            l_H=rng.uniform(0.05, 1.5, size=2),
            b_min=rng.uniform(0.01, 0.5, size=2),
            eta_compose=rng.uniform(0.1, 1.0, size=2),
            alpha_H=float(rng.uniform(0.2, 1.5)),
            pi_H=float(rng.uniform(0.05, 0.95)),
            L_H=1.0)
        rho0 = rc.spectral_radius(econ["A_HH"])
        if rho0 < 1e-12:
            continue
        econ["A_HH"] *= rng.uniform(0.05, 0.9) / rho0
        econ["eta_compose"] /= econ["eta_compose"].sum()
        sol = rc.solve_econ(econ, 0.15, 0.0)
        if sol is None:
            continue
        n_ok += 1
        A_VV, A_HH = econ["A_VV"], econ["A_HH"]
        A_VH, AHV = econ["A_VH"], econ["tilde_A_HV"]
        n_V, n_H = 1, 2
        I_V, I_H = np.eye(n_V), np.eye(n_H)
        r_V, r_H = sol["r_V"], sol["r_H"]
        R_V = np.linalg.solve(I_V - (1.0 + r_V) * A_VV, I_V)
        Bhat = A_HH + 0.15 * AHV @ R_V @ A_VH
        S_B = np.linalg.solve(I_H - (1.0 + r_H) * Bhat, I_H)
        M = I_H - (1.0 + r_H) * Bhat
        p_H, b = sol["p_H"], sol["b_H"]
        m = (AHV @ R_V @ np.ones(n_V)).flatten()
        p_V = sol["p_V"]
        g = f_(p_V @ A_VV @ R_V)
        u1 = f_(p_H @ S_B @ b)
        phm = f_(p_H @ S_B @ m)
        u2 = f_(g * (A_VH @ S_B @ b))
        kappa = 0.15 * (1.0 + r_H) * f_(g * (A_VH @ S_B @ m)) + g
        D2_direct = u1 * kappa - (1.0 + r_H) * u2 * 0.15 * phm
        a_ = p_H @ S_B
        cc = (A_VH @ S_B).flatten()
        det2x2 = (a_[0] * cc[1] - a_[1] * cc[0]) * (b[0] * m[1] - b[1] * m[0])
        Dtil = u1 + 0.15 * (1.0 + r_H) * det2x2
        detM = float(np.linalg.det(M))
        E_obj = Dtil * detM
        c11, c12, c21, c22 = A_HH[0, 0], A_HH[0, 1], A_HH[1, 0], A_HH[1, 1]
        B = p_H[0] * b[1] * c12 + p_H[1] * b[0] * c21 \
            - p_H[1] * b[1] * c11 - p_H[0] * b[0] * c22
        E_th = 1.0 + (1.0 + r_H) * B
        rho_AHH = rc.spectral_radius(A_HH)
        E_bound = 1.0 - (1.0 + r_H) * rho_AHH
        worst_relE = max(worst_relE, abs(E_obj - E_th) / max(abs(E_th), 1e-12))
        worst_relD2 = max(worst_relD2,
                          abs(D2_direct - g * E_th / detM) / max(abs(D2_direct), 1e-12))
        min_E = min(min_E, E_th)
        min_margin = min(min_margin, E_th - E_bound)
        min_D2 = min(min_D2, D2_direct)
        if det2x2 < 0:
            n_neg_det2x2 += 1
        rho_Bhat = rc.spectral_radius((1.0 + r_H) * Bhat)
        worst_resolv = max(worst_resolv, rho_Bhat)
        min_rho_gap = min(min_rho_gap, rho_Bhat - rho_AHH)

    results["census"] = dict(
        n_ok=n_ok, worst_relE=worst_relE, worst_relD2=worst_relD2,
        min_E=min_E, min_margin=min_margin, min_D2=min_D2,
        n_neg_det2x2=n_neg_det2x2, worst_rho_resolvent=worst_resolv,
        min_rho_Bhat_minus_rho_AHH=min_rho_gap)
    # witness: det2x2 < 0 mas D2 > 0 (2-forma indefinida)
    results["notes"].append(("G_indefinite_witness",
                             n_neg_det2x2 > 0 and min_D2 > 0))

    results["GATE_PASS"] = bool(ok)
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    n_fail = sum(1 for x in results["checks"] if x[1] == "FAIL")
    print(f"checks: {len(results['checks'])}  FAIL: {n_fail}  "
          f"runtime {results['runtime_s']}s")
    if "census" in results:
        cc_ = results["census"]
        print(f"census: n={cc_['n_ok']} worst_relE={cc_['worst_relE']:.2e} "
              f"min_E={cc_['min_E']:.6f} min_margin={cc_['min_margin']:.2e} "
              f"min_D2={cc_['min_D2']:.6f} neg_det2x2={cc_['n_neg_det2x2']}")
    print(f"GATE {'PASS' if ok else 'FAIL'} -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
