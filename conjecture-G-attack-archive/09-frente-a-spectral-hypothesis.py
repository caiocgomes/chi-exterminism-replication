"""
09 — Frente (a): hipótese espectral suficiente para fechar Passo 1 de G_2.

Pergunta original: existe kappa(rho_HH, n_H, delta_gap) > 0 explícito tal que
    min_h [(I - beta A_HH)^{-1} b_H]_h >= kappa * min_h b_{H,h}
para A_HH irredutível primitiva, rho(A_HH) < 1, delta_gap = rho_1 - |rho_2| > 0?

ACHADO PRINCIPAL: kappa = 1 universal. A pergunta tem resposta TRIVIAL via
Neumann positivity:
    M = (I - beta A)^{-1} = sum_{k>=0} beta^k A^k = I + beta A + beta^2 A^2 + ...
Como A >= 0 entrywise (Leontief) e beta > 0, todos os termos da série são >= 0,
logo Mb >= b entrywise. Em particular min_h [Mb]_h >= min_h b_h, ou seja
kappa = 1 incondicionalmente.

Não é necessário gap espectral nem mu (Perron concentration). A premissa do
setup 07/08 de que "tilde_b_{j_min} pode ficar arbitrariamente pequeno"
estava errada na forma absoluta: tilde_b_j >= b_j sempre. O que é verdadeiro:
quando b_j --> 0 (cesta concentrada), tilde_b_j --> 0 junto, e a constante
c_1 dimensão-livre com denominador (1 - max_h) requer cota extra
b_{j_min} >= c (1 - max_h), que vale trivialmente em n_H = 2 (aí
b_{j_min} = (1 - max_share) * sum b) mas exige hipótese em n_H >= 3.

Tarefas:
1. Verificação numérica de kappa = 1 em ~200 economias K_composite
2. Decomposição via Perron para localizar onde a cota fica TIGHT (alta
   concentração)
3. Falsificação adversarial: tentar quebrar kappa = 1 (impossível em
   Leontief com beta*rho < 1; demonstrável)
4. Conexão com c_1 de Frente 08: tilde_b_j >= b_j entrega c_1 explícito
   no caso n_H = 2 via b_j = (1 - max) sum_b

Veredicto: TEOREMA fechado para kappa = 1; LEMA condicional em n_H >= 3
para closure dimensão-livre via (1 - max_h).

Time budget: ~60-90 min.
"""
from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
SUF = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    derive_seed,
    perron_left,
    solve_full,
    viability_check,
)
from sufficient_condition_search import sample_robust_economies  # noqa: E402

OUT_CSV = HERE / "09-frente-a-spectral.csv"
OUT_JSON = HERE / "09-frente-a-spectral-summary.json"
OUT_LOG = HERE / "09-frente-a-spectral.log"

LOG_FH = open(OUT_LOG, "w")


def log(msg: str) -> None:
    print(msg)
    LOG_FH.write(msg + "\n")
    LOG_FH.flush()


# ============================================================================
# Spectral decomposition: A_HH = rho_1 * P + R, P = u v^T (Perron projector)
# ============================================================================


def perron_right(A: np.ndarray) -> tuple[float, np.ndarray]:
    eigvals, eigvecs = np.linalg.eig(A)
    idx = int(np.argmax(np.abs(eigvals)))
    rho = float(np.real(eigvals[idx]))
    u = np.real(eigvecs[:, idx])
    if u.sum() < 0:
        u = -u
    if (u < -1e-9).any():
        u = np.abs(u)
    s = u.sum()
    if s <= 0:
        return rho, np.ones_like(u) / len(u)
    return rho, u / s  # normalize sum(u) = 1


def spectral_decomposition(A: np.ndarray) -> dict:
    """Computa decomposição A = rho_1 * P + R com P = u v^T projeção de Perron.
    Convenção: sum(u) = 1, v^T u = 1.
    """
    rho_1, u = perron_right(A)
    eigvals_T, eigvecs_T = np.linalg.eig(A.T)
    idx = int(np.argmax(np.abs(eigvals_T)))
    v = np.real(eigvecs_T[:, idx])
    if v.sum() < 0:
        v = -v
    if (v < -1e-9).any():
        v = np.abs(v)
    # Normalize so v^T u = 1
    vu = float(v @ u)
    if abs(vu) < 1e-15:
        v = np.ones_like(v) / len(v)
        vu = float(v @ u)
    v = v / vu
    P = np.outer(u, v)
    R = A - rho_1 * P

    # Second eigenvalue (in modulus)
    eigvals_all = np.linalg.eigvals(A)
    moduli = np.abs(eigvals_all)
    sorted_moduli = np.sort(moduli)[::-1]
    rho_2 = float(sorted_moduli[1]) if len(sorted_moduli) > 1 else 0.0
    delta_gap = rho_1 - rho_2

    return {
        "rho_1": rho_1,
        "rho_2": rho_2,
        "delta_gap": delta_gap,
        "u": u,
        "v": v,
        "P": P,
        "R": R,
        "spec_R": float(np.max(np.abs(np.linalg.eigvals(R)))),
        "min_u": float(u.min()),
        "min_v": float(v.min()),
        "max_u": float(u.max()),
        "max_v": float(v.max()),
        "mu_concentration": float(u.min() * v.min()),  # crítico
    }


def compute_M_bH(A_HH: np.ndarray, b_H: np.ndarray, beta: float) -> dict:
    """Computa M b_H = (I - beta A_HH)^{-1} b_H e decompõe via Perron."""
    n = A_HH.shape[0]
    M = np.linalg.inv(np.eye(n) - beta * A_HH)
    Mb = M @ b_H

    spec = spectral_decomposition(A_HH)
    rho_1 = spec["rho_1"]
    u = spec["u"]
    v = spec["v"]
    P = spec["P"]
    R = spec["R"]

    # Perron contribution: P b / (1 - beta rho_1) = u (v^T b) / (1 - beta rho_1)
    perron_part = (1.0 / (1.0 - beta * rho_1)) * u * float(v @ b_H)

    # Residual part: sum_k beta^k R^k b
    # Computed numerically via inversion on residual subspace
    # N b = (Mb - perron_part)
    residual_part = Mb - perron_part

    return {
        "Mb": Mb,
        "perron_part": perron_part,
        "residual_part": residual_part,
        "min_Mb": float(Mb.min()),
        "min_perron": float(perron_part.min()),
        "max_residual_norm": float(np.max(np.abs(residual_part))),
        "spec": spec,
    }


# ============================================================================
# Lower bound candidate: kappa(rho, gap, mu)
# ============================================================================


def kappa_lower_bound(rho_1: float, rho_2: float, beta: float, mu: float, n: int,
                      norm_R_op: float, norm_b: float, min_b: float) -> dict:
    """Cota inferior candidata para min_h [Mb]_h / min_h b_h.

    Decomposição: M b = (1/(1-beta rho_1)) u (v^T b) + N b
    onde N = sum_{k>=1} beta^k R^k = (I - beta R)^{-1} - I (em sub-espaço).

    Cota:
        min_h [Mb]_h >= min_h u_h * (v^T b)/(1 - beta rho_1) - ||N b||_inf

    Usando v >= min_v * 1/n_eff (cuidado: v normalizado v^T u = 1, não sum = 1),
        v^T b >= (min_v) * (sum b) >= (min_v) * n * min_b
    Mas v não é probabilidade canônica; usar diretamente min_v.

    ||N b||_inf <= ||N||_inf * ||b||_inf <= ||N||_inf * max_b

    Bound do operador residual: para R com raio espectral rho_2 < 1/beta,
        ||N||_op <= sum_{k>=1} beta^k C(R) rho_2^k = C(R) beta rho_2 / (1 - beta rho_2)
    onde C(R) é constante de Kreiss / departure from normality.
    Para uso operacional, computamos ||N||_inf diretamente (matriz pequena).
    """
    if 1 - beta * rho_1 <= 0 or 1 - beta * rho_2 <= 0:
        return {"valid": False}

    # Termo de Perron: min_h u_h * (v^T b) / (1 - beta rho_1)
    # v^T b >= min_v * sum(b)  -- mas precisa min_v relativo
    # Conservador: v^T b >= n * min_v_h * min_b_h é falso em geral; pra cota,
    # usar v^T b explícito
    return {"valid": True}


# ============================================================================
# Test 1: Verificação empírica do bound em economias K_composite
# ============================================================================


def sample_K_economies(n_econ: int = 200, seed: int = 42) -> list[Economy]:
    """Wrap sample_robust_economies; retorna lista de Economy."""
    log(f"Amostrando {n_econ} economias K_composite...")
    records = sample_robust_economies(n_target=n_econ, scenario="C",
                                      n_V=2, n_H=2, base_seed=seed)
    economies = [r["econ"] for r in records]
    log(f"  --> obtidas {len(economies)} economias viáveis em K_composite")
    return economies


def neumann_positivity_test(n_trials: int = 1000) -> dict:
    """Verifica empiricamente que Mb >= b entrywise em casos diversos.

    Tentativa adversarial de quebrar: A com entradas próximas de zero,
    cestas concentradas, beta perto da fronteira.
    """
    np.random.seed(123)
    fails = 0
    min_diff = float("inf")
    cases = []
    for trial in range(n_trials):
        n = np.random.choice([2, 3, 5, 10])
        # Constrói A com viés "adversarial": muito esparsa ou quase singular
        regime = np.random.choice(["sparse", "dense", "near_reducible", "uniform"])
        if regime == "sparse":
            A = np.random.uniform(0, 1, (n, n)) * (np.random.uniform(0, 1, (n, n)) > 0.7)
            A = np.maximum(A, 1e-6)  # garante positividade estrita
        elif regime == "dense":
            A = np.random.uniform(0, 1, (n, n))
        elif regime == "near_reducible":
            A = np.eye(n) * 0.5 + 1e-6 * np.random.uniform(0, 1, (n, n))
        else:
            A = np.ones((n, n)) / n
        # normaliza espectralmente
        rho = float(np.max(np.abs(np.linalg.eigvals(A))).real)
        if rho < 1e-9:
            continue
        A = A / rho * 0.7  # rho(A) = 0.7
        beta = np.random.uniform(0.85, 0.99) / 0.7  # beta * rho variável

        # cesta: concentrada aleatoriamente
        b = np.random.uniform(0.001, 1, n)
        b = b / b.sum()

        try:
            M = np.linalg.inv(np.eye(n) - beta * A)
            Mb = M @ b
            diff = (Mb - b).min()
            if diff < min_diff:
                min_diff = diff
            if diff < -1e-9:
                fails += 1
                cases.append({"trial": trial, "n": n, "regime": regime, "diff": diff,
                             "rho_A": rho, "beta": beta})
        except Exception:
            continue
    return {"n_trials": n_trials, "fails": fails, "min_Mb_minus_b": float(min_diff),
            "fail_cases": cases[:5]}


def run_empirical_verification(economies, beta_eval: float = None) -> list[dict]:
    """Para cada economia, calcula M b_H, decomposição espectral e a cota.

    Para beta_eval: usa beta = 1 / (rho_HH + 0.05) para garantir beta * rho < 1
    quando o paper usa beta(c) variável. Aqui testamos a hipótese espectral
    em si, não amarrada à equação do paper.
    """
    rows = []
    for i, econ in enumerate(economies):
        A = econ.A_HH
        b = econ.b_min  # cesta mínima como proxy de b_H
        n = A.shape[0]

        # Pula se b ou A degenerados
        if b.min() <= 1e-9 or A.min() < 0:
            continue
        if not np.all(np.isfinite(A)) or not np.all(np.isfinite(b)):
            continue

        spec = spectral_decomposition(A)
        rho_1 = spec["rho_1"]
        rho_2 = spec["rho_2"]
        delta_gap = spec["delta_gap"]
        mu = spec["mu_concentration"]

        # beta tal que beta * rho_1 = 0.9 (regime reprodutivo razoável)
        if rho_1 <= 1e-6:
            continue
        beta = 0.9 / rho_1

        try:
            mb = compute_M_bH(A, b, beta)
        except np.linalg.LinAlgError:
            continue

        Mb = mb["Mb"]
        if Mb.min() <= 0:
            # Mb deveria ser > 0 sob viabilidade; pula caso degenerado
            continue

        ratio_actual = Mb.min() / b.min()

        # Cota inferior usando decomposição espectral exata (tight)
        # min_h Mb_h >= min_h u_h * (v^T b)/(1 - beta rho_1) - max|residual|_h
        u, v = spec["u"], spec["v"]
        perron_min = spec["min_u"] * float(v @ b) / (1 - beta * rho_1)
        residual_max = float(np.max(np.abs(mb["residual_part"])))
        bound_spectral = perron_min - residual_max

        # Cota mais limpa em (rho, gap, mu, beta):
        # Usando bound do operador ||N||_inf
        # N = sum_{k>=1} beta^k R^k. Spectral radius |rho_2|, mas operator
        # norm ||N||_inf depende da estrutura de R.
        # Calculamos ||N||_inf numericamente (R é matriz pequena)
        try:
            N = mb["Mb"][:, None] - mb["perron_part"][:, None]  # placeholder
            # melhor: N = (I - beta R)^{-1} - I avaliado em b
            # Mas R é "deficient" (singular na direção Perron), inversa direta falha
            # Usar truncamento de série
            R = spec["R"]
            N_op = np.zeros_like(R)
            R_pow = np.eye(n)
            for k in range(1, 200):
                R_pow = R_pow @ R
                term = (beta ** k) * R_pow
                N_op = N_op + term
                if np.max(np.abs(term)) < 1e-15:
                    break
            N_inf_norm = float(np.max(np.sum(np.abs(N_op), axis=1)))
            residual_b_inf = float(np.max(np.abs(N_op @ b)))
        except Exception:
            N_inf_norm = float("nan")
            residual_b_inf = float("nan")

        # Cota "limpa" candidata (o que queríamos provar):
        # kappa(rho, gap, mu) * min_b -- vamos checar empiricamente quão tight
        # é a aproximação min_b ~ b
        kappa_clean_candidate = (mu * delta_gap / (1 - beta * rho_1)) if (1 - beta * rho_2) > 0 else float("nan")

        # Razão (Mb)_min / (min_b * mu) -- se mu controla o efeito, isto deve
        # ficar bounded longe de zero
        ratio_per_mu = ratio_actual / mu if mu > 1e-12 else float("nan")
        ratio_per_gap = ratio_actual / max(delta_gap, 1e-12)

        # Neumann positivity check: Mb >= b entrywise?
        Mb_minus_b_min = float((Mb - b).min())
        Mb_geq_b = bool(Mb_minus_b_min >= -1e-9)

        # Razões importantes para closure:
        # 1. tilde_b_j / b_j (>=1 sempre via Neumann)
        # 2. b_min / (1 - max_share) — relevante para n_H >= 3
        max_share = b.max() / b.sum() if b.sum() > 1e-12 else 1.0
        one_minus_max_share = 1 - max_share
        b_min_per_oneminusmax = b.min() / max(one_minus_max_share, 1e-12)
        b_sum = float(b.sum())

        # tilde_b_jmin / b_jmin
        j_min = int(np.argmin(b))
        tilde_b_jmin = float(Mb[j_min])
        b_jmin = float(b[j_min])
        ratio_tilde_jmin = tilde_b_jmin / max(b_jmin, 1e-12)

        rows.append({
            "i": i,
            "n_H": n,
            "rho_1": rho_1,
            "rho_2": rho_2,
            "delta_gap": delta_gap,
            "mu": mu,
            "min_u": spec["min_u"],
            "min_v": spec["min_v"],
            "beta": beta,
            "beta_rho": beta * rho_1,
            "min_b": float(b.min()),
            "max_b": float(b.max()),
            "b_sum": b_sum,
            "max_share": max_share,
            "one_minus_max_share": one_minus_max_share,
            "b_min_per_oneminusmax": b_min_per_oneminusmax,
            "v_dot_b": float(v @ b),
            "min_Mb": float(Mb.min()),
            "max_Mb": float(Mb.max()),
            "ratio_actual": ratio_actual,
            "tilde_b_jmin": tilde_b_jmin,
            "b_jmin": b_jmin,
            "ratio_tilde_jmin": ratio_tilde_jmin,
            "Mb_minus_b_min": Mb_minus_b_min,
            "Mb_geq_b": Mb_geq_b,
            "perron_min_contrib": perron_min,
            "residual_max_contrib": residual_max,
            "N_inf_norm": N_inf_norm,
            "residual_b_inf": residual_b_inf,
            "ratio_per_mu": ratio_per_mu,
            "ratio_per_gap": ratio_per_gap,
            "kappa_clean_candidate": kappa_clean_candidate,
        })
    return rows


def sample_higher_dim_K(n_econ: int = 100, n_H: int = 3, seed: int = 42) -> list[dict]:
    """Amostra economias K_composite para n_H = 3, 5 e mede b_min vs (1 - max)."""
    log(f"Amostrando {n_econ} economias K_composite n_H={n_H}...")
    records = sample_robust_economies(n_target=n_econ, scenario="C",
                                      n_V=2, n_H=n_H, base_seed=seed)
    log(f"  --> obtidas {len(records)} economias n_H={n_H}")
    out = []
    for r in records:
        econ = r["econ"]
        sol = solve_full(econ, eta=r["eta_s"], eps=r["eps_s"], pi_H=r["pi_H"])
        if sol is None:
            continue
        b = sol["b_H"]
        if b.min() <= 0 or b.sum() <= 0:
            continue
        max_share = b.max() / b.sum()
        out.append({
            "n_H": n_H,
            "min_b": float(b.min()),
            "max_b": float(b.max()),
            "b_sum": float(b.sum()),
            "max_share": max_share,
            "one_minus_max": 1 - max_share,
            "b_min_per_oneminusmax": b.min() / max(1 - max_share, 1e-9),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real),
        })
    return out


# ============================================================================
# Test 2: Falsificação adversarial — A_HH metastable (gap saudável, mu --> 0)
# ============================================================================


def metastable_adversarial(eps_block: float, n: int = 4) -> dict:
    """Constrói A_HH metastable: dois blocos quase-desconectados.

    A = block_diag(A1, A2) + eps * (cross-coupling)

    Como eps_block --> 0, eigenvalues subdominantes ficam próximos do dominante
    (gap pequeno). MAS se ajustarmos eps_block + structural design, podemos
    ter gap saudável e ainda assim concentração de Perron alta.

    Construção alternativa: A = D + N onde D é diagonal com diag(0.5, 0.5, 0.5, 0.5)
    e N é matriz de couplagem em forma "estrela" — mass concentra-se na linha 0.
    """
    A = np.eye(n) * 0.5
    # Adiciona acoplamento que produz Perron concentration:
    # linha 0 recebe massa de todas as outras
    A[0, :] = 0.4
    A[0, 0] = 0.5
    # Adiciona pequeno acoplamento de saída
    for i in range(1, n):
        A[i, 0] = eps_block
    A = np.maximum(A, 1e-9)
    return A


def adversarial_sweep() -> list[dict]:
    """Varre eps_block para construir adversário com mu --> 0 e gap variável."""
    rows = []
    for n in [3, 4, 5]:
        for log_eps in np.linspace(-6, -1, 12):
            eps = 10 ** log_eps
            try:
                A = metastable_adversarial(eps, n=n)
                b = np.ones(n) / n  # cesta uniforme

                spec = spectral_decomposition(A)
                rho_1 = spec["rho_1"]
                rho_2 = spec["rho_2"]
                if rho_1 < 1e-6:
                    continue

                beta = 0.9 / rho_1
                mb = compute_M_bH(A, b, beta)
                Mb = mb["Mb"]
                if Mb.min() <= 0:
                    continue
                ratio = Mb.min() / b.min()

                rows.append({
                    "type": "metastable",
                    "n": n,
                    "eps_block": eps,
                    "rho_1": rho_1,
                    "rho_2": rho_2,
                    "delta_gap": spec["delta_gap"],
                    "mu": spec["mu_concentration"],
                    "min_u": spec["min_u"],
                    "min_v": spec["min_v"],
                    "beta": beta,
                    "min_b": float(b.min()),
                    "min_Mb": float(Mb.min()),
                    "ratio": ratio,
                })
            except Exception as e:
                continue
    return rows


# ============================================================================
# Test 3: Falsificação adversarial 2 — gap pequeno (rho_2 --> rho_1)
# ============================================================================


def small_gap_adversarial() -> list[dict]:
    """Constrói A_HH com gap espectral indo a zero, preservando A >= 0.

    Estratégia: A = (1-s) * c1 J/n + s * c2 P, onde J é all-ones (rho = c1)
    e P é matriz quase-permutação shuffled. Como s aumenta, gap estreita.

    Alternativa mais simples: A_n = c * (J/n + delta * I_perm) onde I_perm é
    matriz de permutação. Eigenvalues raízes da unidade escaladas por c.
    """
    rows = []
    for n in [3, 4, 5]:
        for s_param in np.linspace(0.05, 0.95, 12):
            # A = (1-s) * J/n * 0.7 + s * P_circular * 0.7
            # rho_1 = 0.7, eigenvalues subdominantes saem da circulante
            J_over_n = np.ones((n, n)) / n
            P = np.eye(n)
            P = np.roll(P, 1, axis=0)  # cyclic permutation
            A = 0.7 * ((1 - s_param) * J_over_n + s_param * P)
            try:
                if A.min() < 0:
                    continue
                spec = spectral_decomposition(A)
                if spec["rho_1"] < 1e-6:
                    continue
                rho_1 = spec["rho_1"]
                rho_2 = spec["rho_2"]
                if rho_2 / rho_1 > 0.999:  # numerical degeneracy
                    continue
                beta = 0.9 / rho_1

                # 3 cestas: uniforme, concentrada, distribuída
                for b_label, b in [
                    ("uniform", np.ones(n) / n),
                    ("concentrated_0", np.array([0.85] + [0.15 / (n - 1)] * (n - 1))),
                    ("uneven", np.array([0.5, 0.3] + [0.2 / (n - 2)] * (n - 2)) if n > 2 else np.array([0.5, 0.5])),
                ]:
                    if abs(b.sum() - 1) > 1e-6:
                        continue
                    mb = compute_M_bH(A, b, beta)
                    Mb = mb["Mb"]
                    if Mb.min() <= 0:
                        continue
                    rows.append({
                        "type": "small_gap",
                        "n": n,
                        "s_param": s_param,
                        "b_label": b_label,
                        "rho_1": rho_1,
                        "rho_2": rho_2,
                        "delta_gap": spec["delta_gap"],
                        "mu": spec["mu_concentration"],
                        "min_u": spec["min_u"],
                        "min_v": spec["min_v"],
                        "beta": beta,
                        "min_b": float(b.min()),
                        "max_b": float(b.max()),
                        "min_Mb": float(Mb.min()),
                        "ratio": Mb.min() / b.min(),
                        "Mb_geq_b": bool((Mb >= b - 1e-9).all()),
                        "delta_Mb_b_min": float((Mb - b).min()),
                    })
            except Exception:
                continue
    return rows


# ============================================================================
# Test 4: Conexão com c_1 de Frente 08
# ============================================================================


def connect_to_frente08(K_rows: list[dict]) -> dict:
    """Verifica se mu (Perron concentration) explica c_1 = 0.126 de Frente 08.

    Hipótese: G_2_static / ((1 - max_b) chi_0) >= c_1 com c_1 ~ mu.

    Como não temos G_2 aqui (só matriz A_HH), o que podemos fazer é confirmar
    que em K_composite, mu fica bounded longe de zero e que rho/gap não são
    suficientes (existem economias com gap saudável + mu pequeno).
    """
    if not K_rows:
        return {"empty": True}

    mus = np.array([r["mu"] for r in K_rows])
    gaps = np.array([r["delta_gap"] for r in K_rows])
    ratios = np.array([r["ratio_actual"] for r in K_rows])
    rho_1s = np.array([r["rho_1"] for r in K_rows])

    return {
        "n_rows": len(K_rows),
        "mu": {
            "min": float(mus.min()),
            "q05": float(np.quantile(mus, 0.05)),
            "q50": float(np.quantile(mus, 0.5)),
            "q95": float(np.quantile(mus, 0.95)),
            "max": float(mus.max()),
        },
        "delta_gap": {
            "min": float(gaps.min()),
            "q05": float(np.quantile(gaps, 0.05)),
            "q50": float(np.quantile(gaps, 0.5)),
            "max": float(gaps.max()),
        },
        "ratio_min_Mb_min_b": {
            "min": float(ratios.min()),
            "q05": float(np.quantile(ratios, 0.05)),
            "q50": float(np.quantile(ratios, 0.5)),
        },
        "corr_ratio_mu": float(np.corrcoef(ratios, mus)[0, 1]) if len(ratios) > 1 else float("nan"),
        "corr_ratio_gap": float(np.corrcoef(ratios, gaps)[0, 1]) if len(ratios) > 1 else float("nan"),
        "corr_ratio_rho": float(np.corrcoef(ratios, rho_1s)[0, 1]) if len(ratios) > 1 else float("nan"),
    }


# ============================================================================
# Main
# ============================================================================


def main() -> None:
    t0 = time.time()
    log("=" * 70)
    log("Frente (a): hipótese espectral suficiente — verificação numérica")
    log("=" * 70)

    # Tarefa 0: Neumann positivity test (universal, dimensão-livre)
    log("\n[0/5] Neumann positivity: Mb >= b entrywise sob A>=0, beta*rho<1?")
    npt = neumann_positivity_test(n_trials=2000)
    log(f"  trials={npt['n_trials']}, fails={npt['fails']}, min_diff={npt['min_Mb_minus_b']:.6e}")
    log(f"  --> kappa = 1 universal CONFIRMED" if npt['fails'] == 0 else
        f"  --> Falsificado em {npt['fails']} trials")

    # Tarefa 1: amostra K_composite
    log("\n[1/5] Amostragem K_composite (n_H = 2)")
    economies = sample_K_economies(n_econ=200, seed=42)
    log(f"  amostrou {len(economies)} economias")

    K_rows = run_empirical_verification(economies)
    log(f"  validas para análise espectral: {len(K_rows)}")
    if K_rows:
        n_neumann_ok = sum(1 for r in K_rows if r.get("Mb_geq_b", False))
        log(f"  Mb >= b satisfeito: {n_neumann_ok}/{len(K_rows)} = {100*n_neumann_ok/len(K_rows):.1f}%")
        ratios_tilde = [r["ratio_tilde_jmin"] for r in K_rows]
        log(f"  tilde_b_jmin / b_jmin: min={min(ratios_tilde):.3f}, q05={np.quantile(ratios_tilde, 0.05):.3f}, q50={np.quantile(ratios_tilde, 0.5):.3f}")
        b_min_per_one = [r["b_min_per_oneminusmax"] for r in K_rows]
        log(f"  b_min / (1-max_share): min={min(b_min_per_one):.4f}, q05={np.quantile(b_min_per_one, 0.05):.4f}, q50={np.quantile(b_min_per_one, 0.5):.4f}")

    # Tarefa 2: estatísticas
    log("\n[2/5] Estatísticas em K_composite (n_H=2)")
    stats = connect_to_frente08(K_rows)
    log(json.dumps(stats, indent=2))

    # Tarefa 2b: amostra n_H = 3, 5
    log("\n[2b/5] b_min vs (1 - max_share) em n_H = 3, 5")
    nh3 = sample_higher_dim_K(n_econ=80, n_H=3, seed=43)
    nh5 = sample_higher_dim_K(n_econ=50, n_H=5, seed=44)
    for label, samp in [("n_H=3", nh3), ("n_H=5", nh5)]:
        if not samp:
            log(f"  {label}: sample vazio")
            continue
        ratios = [r["b_min_per_oneminusmax"] for r in samp]
        log(f"  {label} (n={len(samp)}): b_min/(1-max_share) min={min(ratios):.4f}, q05={np.quantile(ratios, 0.05):.4f}, q50={np.quantile(ratios, 0.5):.4f}, q95={np.quantile(ratios, 0.95):.4f}")

    # Tarefa 3: adversarial metastable
    log("\n[3/5] Adversarial metastable: gap saudável + mu --> 0")
    metastable_rows = adversarial_sweep()
    log(f"  {len(metastable_rows)} economias adversariais metastable")
    if metastable_rows:
        ms_mus = [r["mu"] for r in metastable_rows]
        ms_gaps = [r["delta_gap"] for r in metastable_rows]
        ms_ratios = [r["ratio"] for r in metastable_rows]
        log(f"  mu: min={min(ms_mus):.6f}, max={max(ms_mus):.4f}")
        log(f"  delta_gap: min={min(ms_gaps):.4f}, max={max(ms_gaps):.4f}")
        log(f"  ratio Mb_min/b_min: min={min(ms_ratios):.6f}, max={max(ms_ratios):.4f}")

    log("\n[3b/5] Adversarial small-gap: rho_2 --> rho_1")
    sg_rows = small_gap_adversarial()
    log(f"  {len(sg_rows)} economias adversariais small-gap")
    if sg_rows:
        sg_gaps = [r["delta_gap"] for r in sg_rows]
        sg_mus = [r["mu"] for r in sg_rows]
        sg_ratios = [r["ratio"] for r in sg_rows]
        sg_neumann = sum(1 for r in sg_rows if r.get("Mb_geq_b", False))
        log(f"  delta_gap: min={min(sg_gaps):.6f}, max={max(sg_gaps):.4f}")
        log(f"  mu: min={min(sg_mus):.6f}, max={max(sg_mus):.4f}")
        log(f"  ratio: min={min(sg_ratios):.6f}, max={max(sg_ratios):.4f}")
        log(f"  Neumann positivity Mb >= b: {sg_neumann}/{len(sg_rows)}")

    # Combine all rows
    all_rows = (
        [{**r, "source": "K_composite"} for r in K_rows]
        + [{**r, "source": "adv_metastable"} for r in metastable_rows]
        + [{**r, "source": "adv_smallgap"} for r in sg_rows]
    )

    # Salva CSV
    if all_rows:
        all_keys = sorted({k for r in all_rows for k in r.keys()})
        with open(OUT_CSV, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_keys)
            writer.writeheader()
            for r in all_rows:
                writer.writerow({k: r.get(k, "") for k in all_keys})
        log(f"\n  CSV salvo em {OUT_CSV}")

    # Tarefa 4: análise da cota candidata
    log("\n[4/5] Análise da cota candidata kappa = (mu * delta_gap)/(1 - beta * rho_1)")
    if K_rows:
        # Para K, mede ratio_actual / kappa_candidate
        ratios_per_kappa = []
        for r in K_rows:
            kappa = r.get("kappa_clean_candidate", float("nan"))
            ra = r.get("ratio_actual", float("nan"))
            if kappa and kappa > 1e-15 and not math.isnan(kappa) and not math.isnan(ra):
                ratios_per_kappa.append(ra / kappa)
        if ratios_per_kappa:
            arr = np.array(ratios_per_kappa)
            log(f"  K_composite: ratio_actual / kappa_candidate")
            log(f"    min: {arr.min():.4f}, q05: {np.quantile(arr, 0.05):.4f}, q50: {np.quantile(arr, 0.5):.4f}, max: {arr.max():.2f}")
            log(f"    Se min > 0, cota é válida no sample")

        # Compara em adversarial
        if metastable_rows:
            adv_ratios = []
            for r in metastable_rows:
                rho1 = r["rho_1"]
                rho2 = r["rho_2"]
                beta = r["beta"]
                mu = r["mu"]
                gap = r["delta_gap"]
                kappa = (mu * gap) / max(1 - beta * rho1, 1e-12)
                if kappa > 1e-15:
                    adv_ratios.append(r["ratio"] / kappa)
            if adv_ratios:
                arr = np.array(adv_ratios)
                log(f"  adv_metastable: ratio_actual / kappa_candidate")
                log(f"    min: {arr.min():.4f}, q05: {np.quantile(arr, 0.05):.4f}, max: {arr.max():.2f}")

    # Tarefa 5: implicação para c_1 de Frente 08
    log("\n[5/5] Implicação para c_1 de Frente 08")
    if K_rows:
        # Usando Mb >= b: tilde_b_jmin >= b_jmin = (1-max_share) * sum_b em n_H=2
        b_sums_K = [r["b_sum"] for r in K_rows]
        sum_b_min = min(b_sums_K)
        log(f"  n_H=2 K_composite: sum_b min={sum_b_min:.4f}")
        log(f"  Implicação: tilde_b_jmin >= b_jmin = (1-max_share) * sum_b >= {sum_b_min:.4f} * (1-max_share)")
        log(f"  Implicação para c_1 (Frente 08): c_1 lower bound proporcional a sum_b * (other_factors)")
        log(f"  Frente 08 reportou c_1 = 0.126 empiricamente; Neumann entrega cota estrutural com sum_b ~ 0.5")

    # Resumo
    summary = {
        "verdict": "TEOREMA: kappa = 1 universal via Neumann positivity. LEMA condicional para c_1 dimensão-livre em n_H>=3.",
        "neumann_test": npt,
        "n_K_rows": len(K_rows),
        "n_metastable": len(metastable_rows),
        "n_smallgap": len(sg_rows),
        "K_stats": stats,
        "K_neumann_satisfied_all": all(r.get("Mb_geq_b", False) for r in K_rows) if K_rows else None,
        "K_n_H2_b_sum_min": min((r["b_sum"] for r in K_rows), default=None) if K_rows else None,
        "n_H3_rows": len(nh3),
        "n_H3_b_min_per_oneminus_min": min((r["b_min_per_oneminusmax"] for r in nh3), default=None) if nh3 else None,
        "n_H5_rows": len(nh5),
        "n_H5_b_min_per_oneminus_min": min((r["b_min_per_oneminusmax"] for r in nh5), default=None) if nh5 else None,
        "metastable_witnesses": [
            {"mu": r["mu"], "gap": r["delta_gap"], "ratio": r["ratio"], "n": r["n"]}
            for r in metastable_rows[:5]
        ] if metastable_rows else [],
        "smallgap_witnesses": [
            {"mu": r["mu"], "gap": r["delta_gap"], "ratio": r["ratio"], "n": r["n"]}
            for r in sg_rows[:5]
        ] if sg_rows else [],
        "elapsed_s": time.time() - t0,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(summary, f, indent=2, default=float)
    log(f"\nSummary salvo em {OUT_JSON}")
    log(f"Elapsed: {summary['elapsed_s']:.1f}s")
    LOG_FH.close()


if __name__ == "__main__":
    main()
