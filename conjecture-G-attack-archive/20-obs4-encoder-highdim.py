r"""
Frente Obstaculo 4: encoder de alta dimensionalidade para Q8 sob K_composite.

Problema: encoder herdado de n_H=2 (sufficient-condition/) com rescaling b_min
por 2/n_H (dimensional-scaling/) admite 0/11902 economias em n_H=20.

Diagnostico (registrado em 20-obs4-encoder-highdim.md):
1. b_min escalado por 2/n_H -> sum_b colapsa (0.05 em n_H=20). p_H @ b_min < 1
   mesmo a r_H proximo do tecnico maximo -> 1a chamada de solve_H_prices
   retorna r_H gigante.
2. Sigma_H = (r_H/(1+r_H)) * p_H @ q_H escala com n_H pq sum(q_H) ~ n_H * 1.
3. Inner loop bumpa b_H em pi_H*alpha_H*(Sigma_H/L_H)*eta_compose; com
   Sigma_H/L_H = O(n_H/n_H) = O(1), o bump por componente eh O(1)/n_H mas
   se eta_compose nao normalizado, eh O(1).
4. Apos 1-2 inner iters, b_H estoura sum >> 1 -> p_H @ b_H >> 1 a r=0 ->
   solver patched retorna lo=1e-10 -> Sigma_H = O(0) -> presa em atrator
   degenerado.

Fix dimensional (Dirichlet + 1/n scaling):
- A_VV, A_HH: linhas Dirichlet(alpha=1) -> row-sums uniformes em (0,1); rho alvo
  via escala global (matrix * rho_target). Em qualquer n, autovalor maximo
  bem-controlado.
- A_VH, A_HV: per-elemento sigmoid(theta) * a_max / n_H -> coluna-soma O(a_max).
- b_min: Dirichlet(alpha) com alpha buscavel em log-uniforme [0.05, 5];
  alpha alto -> cesta uniforme (max_share ~ 1/n_H); alpha baixo -> concentrada.
  Sum_b fixado em 0.5 (mantem norma do paper n=2).
- q_H: Dirichlet(alpha=2) * sum_target; sum_target = n_H_ref = 2 (fixo) -> evita
  Sigma_H crescer com n_H.
- l_H: Dirichlet(alpha=3) * sum_target; sum tal que L_H ~ Sigma_H_typical.
- tilde_l_V: idem com sum bounded.
- eta_compose: sample irrestrito mas normalizado por sum -> mean = 1.
- alpha_H, lambda_V, rho_VV, rho_HH, pi_H, eta_strength, eps_strength: como
  no encoder original (escalares).

Tambem aplicamos sub-relaxacao no solver inner loop (w=0.3) como hedge contra
overshoot residual.

Saida: economias com solver convergente, r_V e r_H estritamente positivos,
chi_0 em (0,1), sob K_composite estrutural (max_share <= 0.85, chi_0 >= 0.40).

USO:
  python 20-obs4-encoder-highdim.py --mode diagnostic    # diagnose old encoder
  python 20-obs4-encoder-highdim.py --mode admission     # test admission rates
  python 20-obs4-encoder-highdim.py --mode sweep         # full G2 + Channel B sweep
  python 20-obs4-encoder-highdim.py --mode all           # everything
"""
from __future__ import annotations

import argparse
import csv
import dataclasses
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV_DIR = ROOT / "adversarial-search"
SUF_DIR = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV_DIR))
sys.path.insert(0, str(SUF_DIR))

from adversarial_search import (  # noqa: E402
    Economy, derive_seed, perron_left, sigmoid, softplus,
)
import adversarial_search as _adv

PENALTY = 1e6
MAX_SHARE_THR = 0.85
CHI0_THR = 0.40


# ============================================================================
# SOLVER PATCHES (sub-relaxacao no inner loop, floor numerico mais permissivo)
# ============================================================================

def solve_H_prices_robust(
    A_HH: np.ndarray,
    p_V_AVH: np.ndarray,
    l_H: np.ndarray,
    b_H: np.ndarray,
):
    """Patched solve_H_prices: lo=1e-10 + fallback se f(lo)>0 (limite numerico)."""
    n_H = A_HH.shape[0]
    rho_HH = float(np.max(np.abs(np.linalg.eigvals(A_HH))).real)
    if rho_HH <= 0 or rho_HH >= 1:
        return None, None
    r_max = 1.0 / rho_HH - 1.0

    def p_H_of(r_H):
        M = np.eye(n_H) - (1.0 + r_H) * A_HH
        try:
            return np.linalg.solve(M.T, p_V_AVH + l_H)
        except np.linalg.LinAlgError:
            return None

    def f(r_H):
        p = p_H_of(r_H)
        if p is None or (p < 0).any():
            return np.nan
        return float(p @ b_H) - 1.0

    lo, hi = 1e-10, r_max * 0.999
    f_lo, f_hi = f(lo), f(hi)
    if np.isnan(f_lo) or np.isnan(f_hi):
        return None, None
    if f_lo > 0:
        # Limite numerico: nem com r_H=0 da pra ter custo da cesta <= 1 (cesta cara demais)
        return None, None
    if f_hi < 0:
        # Cesta barata demais: nem r_H -> r_max satisfaz
        return None, None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        f_mid = f(mid)
        if np.isnan(f_mid):
            return None, None
        if abs(f_mid) < 1e-12:
            lo = hi = mid
            break
        if f_mid < 0:
            lo = mid
        else:
            hi = mid
    r_H = 0.5 * (lo + hi)
    return p_H_of(r_H), r_H


def solve_full_relaxed(
    econ: Economy,
    eta: float,
    eps: float,
    pi_H: float,
    max_outer: int = 80,
    max_inner: int = 60,
    tol: float = 1e-10,
    relax_w: float = 0.1,
):
    """solve_full com sub-relaxacao na atualizacao de b_H (estabiliza fixed-point
    em alta dim).
    """
    n_H = econ.A_HH.shape[0]
    L_H = float(econ.l_H @ econ.q_H)
    if L_H <= 0:
        return None

    p_H = np.ones(n_H)
    p_V, r_V, r_H = None, None, None
    b_H = econ.b_min.copy()

    for outer in range(max_outer):
        p_V_new, r_V_new = _adv.solve_V_prices_given_pH(
            econ.A_VV, econ.lambda_V, eta, econ.tilde_l_V, eps, p_H, econ.tilde_A_HV,
        )
        if p_V_new is None:
            return None

        p_V_AVH = p_V_new @ econ.A_VH
        p_H_new, r_H_new = None, None
        b_H_loc = b_H.copy()
        for inner in range(max_inner):
            p_H_try, r_H_try = solve_H_prices_robust(econ.A_HH, p_V_AVH, econ.l_H, b_H_loc)
            if p_H_try is None:
                return None
            Sigma_H_try = (r_H_try / (1.0 + r_H_try)) * float(p_H_try @ econ.q_H)
            b_H_target = (
                econ.b_min
                + pi_H * econ.alpha_H * (Sigma_H_try / max(L_H, 1e-12)) * econ.eta_compose
            )
            # Sub-relaxacao: hedge contra overshoot do fixed-point
            b_H_next = (1.0 - relax_w) * b_H_loc + relax_w * b_H_target
            db = float(np.linalg.norm(b_H_next - b_H_loc))
            b_H_loc = b_H_next
            p_H_new, r_H_new = p_H_try, r_H_try
            if db < tol:
                break

        dp_V = np.linalg.norm(p_V_new - p_V) if p_V is not None else np.inf
        dp_H = np.linalg.norm(p_H_new - p_H) if p_H is not None else np.inf
        p_V = p_V_new
        p_H = p_H_new
        r_V = r_V_new
        r_H = r_H_new
        b_H = b_H_loc
        if dp_V < tol and dp_H < tol:
            break

    if p_V is None or p_H is None or r_V is None or r_H is None:
        return None

    revenue_V = float(p_V @ econ.A_VH @ econ.q_H)
    wage_V = eta * float(econ.tilde_l_V @ econ.q_V)
    cost_V_from_H = eps * float(p_H @ econ.tilde_A_HV @ econ.q_V)
    Sigma_V = revenue_V - wage_V - cost_V_from_H
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ econ.q_H)
    if not np.isfinite(Sigma_V) or not np.isfinite(Sigma_H):
        return None
    if Sigma_V + Sigma_H <= 0:
        return None
    chi = Sigma_V / (Sigma_V + Sigma_H)
    if not np.isfinite(chi):
        return None

    return {
        "p_V": p_V, "p_H": p_H, "r_V": r_V, "r_H": r_H,
        "Sigma_V": Sigma_V, "Sigma_H": Sigma_H, "L_H": L_H, "chi": chi,
        "b_H": b_H, "revenue_V": revenue_V,
        "wage_V": wage_V, "cost_V_from_H": cost_V_from_H,
    }


# ============================================================================
# DIRICHLET-BASED HIGH-DIM ENCODER
# ============================================================================

@dataclasses.dataclass
class HighDimParams:
    """Parametros do encoder dimensional. Calibrados para admitir K_composite
    em n_H em {2, 5, 10, 20}.
    """
    rho_VV: float          # in (0, 1)
    rho_HH: float          # in (0, 1)
    lambda_V: float        # >= 1
    alpha_H: float         # in (0, 0.3)
    pi_H: float            # in (0.05, 0.95)
    a_vh_max: float        # in (0, 1.5)
    a_hv_max: float        # in (0, 0.5)
    # Dirichlet concentrations (controlam shape de samples por linha/simplex)
    dir_AVV_alpha: float   # row Dirichlet, AVV[i,:] ~ Dir(alpha)
    dir_AHH_alpha: float
    dir_b_alpha: float     # b_min ~ Dir(alpha) * sum_b. alpha baixo -> concentrado
    dir_lH_alpha: float    # l_H simplex shape
    dir_lV_alpha: float
    dir_qH_alpha: float
    sum_b: float           # = 0.5 (mantem padrao n=2 do paper)
    mean_lH: float         # mean per-component (sum = n_H * mean)
    mean_lV: float
    mean_qH: float         # mean per-component; sum = n_H * mean_qH escala com n_H
    sum_etacomp: float     # = n_H_ref (sera reescalado)
    eta_strength: float    # in [0, 0.20]
    eps_strength: float    # in [0, 0.20]


def encoder_high_dim(
    n_V: int,
    n_H: int,
    params: HighDimParams,
    rng: np.random.Generator,
) -> Economy | None:
    """Constroi uma Economy com priors dimensionalmente calibrados.

    Estrutura key:
      - A_VV, A_HH: linhas Dirichlet -> row-sums em (0,1); escala global -> rho.
      - A_VH, A_HV: per-element sigmoid * a_max / n_H -> col-sums O(a_max).
      - b_min: Dirichlet * sum_b (fixo em 0.5).
      - q_H: Dirichlet * sum_qH (FIXO em ~2.0, NAO escala com n_H).
      - l_H: Dirichlet * sum_lH (calibrado).
      - tilde_l_V: Dirichlet * sum_lV.
      - eta_compose: irrelevante aggregate -> normalizado para mean=1.

    Retorna None se primitivos invalidos (rho fora, q_V negativo, etc.).
    """
    # ---- A_VV, A_HH via Dirichlet ----
    AVV_rows = rng.dirichlet([params.dir_AVV_alpha] * n_V, size=n_V)  # n_V x n_V, row-sums = 1
    AHH_rows = rng.dirichlet([params.dir_AHH_alpha] * n_H, size=n_H)

    # rho: para matriz row-stochastic, rho = 1. Escalamos por rho_target.
    # mas para evitar matriz exatamente reducible se Dirichlet sortear zeros,
    # adicionamos pequenissimo floor.
    AVV_raw = AVV_rows + 1e-6
    AHH_raw = AHH_rows + 1e-6
    rho_VV_raw = float(np.max(np.abs(np.linalg.eigvals(AVV_raw))).real)
    rho_HH_raw = float(np.max(np.abs(np.linalg.eigvals(AHH_raw))).real)
    if rho_VV_raw <= 1e-8 or rho_HH_raw <= 1e-8:
        return None
    A_VV = AVV_raw * (params.rho_VV / rho_VV_raw)
    A_HH = AHH_raw * (params.rho_HH / rho_HH_raw)

    # ---- A_VH, A_HV: scaled by 1/n_H (cross-sector intensity per output) ----
    # Per-element sigmoid * a_max / n_H. Em n_H pequeno (n=2), nao quebra n=2 do paper
    # se ajustado: para n=2, isso vira a_max/2 ~ 0.4 -> compativel com encoder original.
    AVH_raw = rng.uniform(0, 1, (n_V, n_H))
    AHV_raw = rng.uniform(0, 1, (n_H, n_V))
    A_VH = AVH_raw * (params.a_vh_max / n_H)
    tilde_A_HV = AHV_raw * (params.a_hv_max / n_H)

    # ---- b_min via Dirichlet ----
    # Em alta dim com dir_b_alpha < 1, Dirichlet sortea coordenadas ~ 0
    # frequentemente. Para evitar reject rate alto, fazemos clip + renorm,
    # preservando max_share aproximadamente.
    b_raw = rng.dirichlet([params.dir_b_alpha] * n_H)
    b_floor = 1e-6
    b_clipped = np.maximum(b_raw, b_floor)
    b_min = b_clipped / b_clipped.sum() * params.sum_b
    if b_min.max() / max(b_min.sum(), 1e-12) > 0.999:
        return None

    # ---- q_H: per-component O(1), sum = n_H * mean_qH escala com n_H ----
    # (Dirichlet * n_H * mean_qH preserva mean nominal independente de n_H)
    q_H = rng.dirichlet([params.dir_qH_alpha] * n_H) * (n_H * params.mean_qH)
    if q_H.min() < 1e-6:
        return None

    # ---- l_H: per-component O(1), sum = n_H * mean_lH ----
    l_H = rng.dirichlet([params.dir_lH_alpha] * n_H) * (n_H * params.mean_lH)
    if l_H.min() < 1e-6:
        return None

    # ---- tilde_l_V: per-component O(1) ----
    tilde_l_V = rng.dirichlet([params.dir_lV_alpha] * n_V) * (n_V * params.mean_lV)
    if tilde_l_V.min() < 1e-6:
        return None

    # ---- eta_compose: media 1 (mantem norma do paper) ----
    raw_eta = rng.uniform(0.5, 1.5, n_H)
    eta_compose = raw_eta / raw_eta.mean()

    # ---- q_V derivado material ----
    try:
        q_V = np.linalg.solve(np.eye(n_V) - A_VV, A_VH @ q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V <= 0).any() or not np.isfinite(q_V).all():
        return None

    return Economy(
        A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
        tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
        alpha_H=params.alpha_H, q_H=q_H, q_V=q_V, lambda_V=params.lambda_V,
    )


def sample_params_high_dim(
    rng: np.random.Generator,
    scenario: str = "C",
    n_H: int = 5,
    boost_concentration: bool = False,
    boost_low_pi: bool = False,
    boost_high_rho_VV: bool = False,
    boost_high_chi0: bool = False,
) -> HighDimParams:
    """Sortea parametros estocasticos para encoder high-dim.

    Calibracao:
      - rho_VV in [0.30, 0.95] (mesmo do paper)
      - rho_HH in [0.20, 0.70]
      - lambda_V in [1.05, 3.55]
      - alpha_H in [0.02, 0.22]
      - pi_H in [0.05, 0.95]
      - a_vh_max in [0.10, 1.5]
      - a_hv_max in [0.10, 0.5]
      - dir_b_alpha em log-uniforme [0.05, 5]: cobre concentracao
        de extrema (alpha=0.05 -> max_share -> 0.85+) ate uniforme (alpha=5).
      - sum_qH = 2.0 (FIXO, independente de n_H)
      - sum_lH ajustado pra Sigma_H/L_H em escala razoavel (sum_qH=2 dada)

    boost_*: knobs adversariais para empurrar regioes especificas.
    """
    rho_VV = rng.uniform(0.30, 0.95)
    rho_HH = rng.uniform(0.20, 0.70)
    lambda_V = rng.uniform(1.05, 3.55)
    alpha_H = rng.uniform(0.02, 0.22)
    pi_H = rng.uniform(0.05, 0.95)
    a_vh_max = rng.uniform(0.10, 1.50)
    a_hv_max = rng.uniform(0.10, 0.50)

    # Dirichlet concentrations
    # log-uniforme em [0.05, 5] para basket cobrir max_share de [1/n, 0.85]
    dir_b_alpha = float(np.exp(rng.uniform(np.log(0.05), np.log(5.0))))

    if boost_concentration:
        dir_b_alpha = float(np.exp(rng.uniform(np.log(0.05), np.log(0.5))))
    if boost_low_pi:
        pi_H = rng.uniform(0.05, 0.30)
    if boost_high_rho_VV:
        rho_VV = rng.uniform(0.85, 0.95)
    if boost_high_chi0:
        # mais a_vh_max + lambda_V alto -> Sigma_V relativo maior
        a_vh_max = rng.uniform(0.80, 1.50)
        lambda_V = rng.uniform(2.50, 3.55)

    # Aggregate sums - calibrados pra Sigma_H/L_H = O(1) em qualquer n_H:
    #   L_H = sum(l_H * q_H). Com q_H per-comp ~ mean_qH e l_H per-comp ~ mean_lH:
    #   L_H ~ n_H * mean_lH * mean_qH (escala com n_H).
    #   Sigma_H = (r_H/(1+r_H)) * p_H @ q_H ~ (r/(1+r)) * n_H * p_H_mean * mean_qH.
    #   Razao: Sigma_H/L_H ~ (r/(1+r)) * p_H_mean / mean_lH = O(1) porque r in (0, r_max).
    # Em n=2, com mean_qH=1.0 -> sum_qH = 2.0 (igual ao default original sum_qH=2 por escala).
    sum_b = 0.5  # mantem norma do paper n=2
    mean_qH = 1.0  # per-component, FIXO
    mean_lH = rng.uniform(0.30, 1.0)  # bracket razoavel
    mean_lV = rng.uniform(0.10, 0.50)
    sum_etacomp = float(n_H)  # eta_compose mean=1 -> sum=n_H

    eta_strength = 0.20 * rng.uniform(0, 1) if scenario in ("B", "D") else 0.0
    eps_strength = 0.20 * rng.uniform(0, 1) if scenario in ("C", "D") else 0.0

    return HighDimParams(
        rho_VV=rho_VV, rho_HH=rho_HH, lambda_V=lambda_V,
        alpha_H=alpha_H, pi_H=pi_H, a_vh_max=a_vh_max, a_hv_max=a_hv_max,
        dir_AVV_alpha=1.0, dir_AHH_alpha=1.0,
        dir_b_alpha=dir_b_alpha,
        dir_lH_alpha=2.0, dir_lV_alpha=2.0, dir_qH_alpha=2.0,
        sum_b=sum_b, mean_lH=mean_lH, mean_lV=mean_lV, mean_qH=mean_qH,
        sum_etacomp=sum_etacomp,
        eta_strength=eta_strength, eps_strength=eps_strength,
    )


# ============================================================================
# K_COMPOSITE CHECK
# ============================================================================

def m_max_share(econ: Economy) -> float:
    s = float(np.sum(econ.b_min))
    if s <= 1e-15:
        return float("nan")
    return float(np.max(econ.b_min) / s)


def K_composite_check(econ: Economy, eta: float, eps: float, pi_H: float):
    """Retorna (ok, info_dict). K_composite = max_share <= 0.85 AND chi_0 >= 0.40
    AND solver convergente com r_V, r_H, Sigma_V, Sigma_H estritamente positivos
    e chi em (0.001, 0.999).
    """
    ms = m_max_share(econ)
    if not np.isfinite(ms) or ms > MAX_SHARE_THR:
        return False, {"reason": f"max_share>{MAX_SHARE_THR}", "max_share": ms}
    sol = solve_full_relaxed(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol is None:
        return False, {"reason": "solver_None"}
    if sol["r_V"] <= 1e-6 or sol["r_H"] <= 1e-6:
        return False, {"reason": "r_degenerate", "r_V": sol["r_V"], "r_H": sol["r_H"]}
    if sol["Sigma_V"] <= 0 or sol["Sigma_H"] <= 0:
        return False, {"reason": "Sigma_neg"}
    chi_0 = sol["chi"]
    if chi_0 <= 0.001 or chi_0 >= 0.999:
        return False, {"reason": "chi_degenerate", "chi": chi_0}
    if chi_0 < CHI0_THR:
        return False, {"reason": f"chi_0<{CHI0_THR}", "chi": chi_0}
    return True, {"sol": sol, "max_share": ms, "chi_0": chi_0}


def compute_dchi_dpi(econ: Economy, eta: float, eps: float, pi_H: float, h: float = 1e-4):
    if pi_H - h < 1e-9 or pi_H + h > 1 - 1e-9:
        h = max(min(h, pi_H, 1.0 - pi_H) * 0.5, 1e-9)
        if h < 1e-9:
            return None
    sol_p = solve_full_relaxed(econ, eta=eta, eps=eps, pi_H=pi_H + h)
    sol_m = solve_full_relaxed(econ, eta=eta, eps=eps, pi_H=pi_H - h)
    if sol_p is None or sol_m is None:
        return None
    d = (sol_p["chi"] - sol_m["chi"]) / (2.0 * h)
    return float(d) if np.isfinite(d) else None


# ============================================================================
# UNIFORM SAMPLING
# ============================================================================

def sample_uniform_K_high_dim(
    n_target: int,
    n_V: int,
    n_H: int,
    base_seed: int,
    max_attempts: int = 20000,
    timeout_s: float = 600.0,
    boost_concentration_frac: float = 0.5,
    scenario: str = "C",
):
    """Amostra economias dentro de K_composite com encoder novo. Retorna
    samples + stats com diagnostico de razoes de rejeicao.
    """
    rng = np.random.default_rng(derive_seed("hd_unif", n_V, n_H, base_seed))

    samples = []
    n_tried = 0
    n_econ_None = 0
    n_max_share = 0
    n_solver = 0
    n_r_deg = 0
    n_sigma = 0
    n_chi_low = 0
    n_chi_deg = 0
    n_dchi_fail = 0

    t_start = time.time()
    while len(samples) < n_target and n_tried < max_attempts:
        n_tried += 1
        if time.time() - t_start > timeout_s:
            break
        u = rng.random()
        # Mistura: 30% concentration boost, 30% high_chi0 boost (aumenta admission),
        # 20% combo, 20% plain
        if u < 0.30:
            params = sample_params_high_dim(rng, scenario=scenario, n_H=n_H,
                                              boost_concentration=True)
        elif u < 0.60:
            params = sample_params_high_dim(rng, scenario=scenario, n_H=n_H,
                                              boost_high_chi0=True)
        elif u < 0.80:
            params = sample_params_high_dim(rng, scenario=scenario, n_H=n_H,
                                              boost_concentration=True,
                                              boost_high_chi0=True)
        else:
            params = sample_params_high_dim(rng, scenario=scenario, n_H=n_H)
        econ = encoder_high_dim(n_V, n_H, params, rng)
        if econ is None:
            n_econ_None += 1
            continue

        ms = m_max_share(econ)
        if not np.isfinite(ms) or ms > MAX_SHARE_THR:
            n_max_share += 1
            continue

        sol0 = solve_full_relaxed(econ, eta=params.eta_strength,
                                    eps=params.eps_strength, pi_H=params.pi_H)
        if sol0 is None:
            n_solver += 1
            continue
        if sol0["r_V"] <= 1e-6 or sol0["r_H"] <= 1e-6:
            n_r_deg += 1
            continue
        if sol0["Sigma_V"] <= 0 or sol0["Sigma_H"] <= 0:
            n_sigma += 1
            continue
        chi_0 = sol0["chi"]
        if chi_0 <= 0.001 or chi_0 >= 0.999:
            n_chi_deg += 1
            continue
        if chi_0 < CHI0_THR:
            n_chi_low += 1
            continue

        # K_composite ok -> compute dchi/dpi_H em h=1e-4 (escolha h padrao)
        d = compute_dchi_dpi(econ, eta=params.eta_strength,
                              eps=params.eps_strength, pi_H=params.pi_H, h=1e-4)
        if d is None:
            n_dchi_fail += 1
            continue

        rho_VV_act = float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real)
        rho_HH_act = float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real)

        rec = {
            "n_V": n_V, "n_H": n_H,
            "max_share": float(ms),
            "chi_0": float(chi_0),
            "epsilon": float(params.eps_strength),
            "eta": float(params.eta_strength),
            "rho_VV": rho_VV_act,
            "rho_HH": rho_HH_act,
            "lambda_V": float(econ.lambda_V),
            "alpha_H": float(econ.alpha_H),
            "pi_H": float(params.pi_H),
            "a_vh_max": float(params.a_vh_max),
            "a_hv_max": float(params.a_hv_max),
            "dir_b_alpha": float(params.dir_b_alpha),
            "Sigma_V": float(sol0["Sigma_V"]),
            "Sigma_H": float(sol0["Sigma_H"]),
            "r_V": float(sol0["r_V"]),
            "r_H": float(sol0["r_H"]),
            "L_H": float(sol0["L_H"]),
            "dchi_dpiH": d,
        }
        samples.append(rec)

    elapsed = time.time() - t_start
    stats = {
        "n_target": n_target, "n_attempted": n_tried,
        "n_accepted": len(samples),
        "n_econ_None": n_econ_None,
        "n_max_share_violated": n_max_share,
        "n_solver_None": n_solver,
        "n_r_degenerate": n_r_deg,
        "n_sigma_negative": n_sigma,
        "n_chi_below_floor": n_chi_low,
        "n_chi_degenerate": n_chi_deg,
        "n_dchi_fail": n_dchi_fail,
        "acceptance_rate": (len(samples) / max(n_tried, 1)),
        "elapsed_s": elapsed,
        "timed_out": elapsed > timeout_s and len(samples) < n_target,
    }
    return samples, stats


# ============================================================================
# CHANNEL B SEARCH (high-rho_VV + low-pi_H em alta dim)
# ============================================================================

def channel_B_search(
    n_V: int,
    n_H: int,
    n_samples: int,
    base_seed: int,
    timeout_s: float = 300.0,
    scenario: str = "C",
):
    """Adversarial sampling em zona Channel B: rho_VV in [0.85, 0.95], pi_H low
    (in [0.05, 0.30]), buscando dchi/dpi_H < 0.
    """
    rng = np.random.default_rng(derive_seed("hd_chB", n_V, n_H, base_seed))
    samples = []
    n_tried = 0
    n_K_ok = 0
    n_violation_strict = 0
    t_start = time.time()
    min_dchi = float("inf")

    while len(samples) < n_samples and n_tried < n_samples * 50:
        n_tried += 1
        if time.time() - t_start > timeout_s:
            break
        params = sample_params_high_dim(rng, scenario=scenario, n_H=n_H,
                                          boost_concentration=True,
                                          boost_low_pi=True,
                                          boost_high_rho_VV=True)
        econ = encoder_high_dim(n_V, n_H, params, rng)
        if econ is None:
            continue

        ok, info = K_composite_check(econ, params.eta_strength,
                                       params.eps_strength, params.pi_H)
        if not ok:
            continue
        n_K_ok += 1
        d = compute_dchi_dpi(econ, eta=params.eta_strength,
                              eps=params.eps_strength, pi_H=params.pi_H, h=1e-4)
        if d is None:
            continue
        if d < min_dchi:
            min_dchi = d
        if d < 0:
            n_violation_strict += 1
        rho_VV_act = float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real)
        rec = {
            "rho_VV_target": params.rho_VV, "rho_VV_actual": rho_VV_act,
            "pi_H": params.pi_H, "max_share": info["max_share"],
            "chi_0": info["chi_0"], "dchi_dpiH": d,
            "epsilon": params.eps_strength,
            "eta": params.eta_strength,
            "alpha_H": params.alpha_H, "lambda_V": params.lambda_V,
        }
        samples.append(rec)

    elapsed = time.time() - t_start
    return samples, {
        "n_attempted": n_tried, "n_K_ok": n_K_ok,
        "n_samples": len(samples),
        "n_violation_strict": n_violation_strict,
        "min_dchi": min_dchi if len(samples) else None,
        "elapsed_s": elapsed,
    }


# ============================================================================
# DIAGNOSTIC: por que encoder OLD falha em n=20
# ============================================================================

def diagnose_old_encoder():
    """Confirma a falha do encoder herdado em n_H = 20 com diagnostico passo-a-passo."""
    sys.path.insert(0, str(ROOT / "dimensional-scaling"))
    from dimensional_sweep import (
        decode_rescaled, Encoding as Enc_old,
    )
    encoding = Enc_old(n_V=20, n_H=20, scenario="C")
    rng = np.random.default_rng(42)

    counts = {"decode_None": 0, "max_share>0.85": 0, "solver_None": 0,
              "r_low": 0, "Sigma_neg": 0, "chi0_low": 0, "ok": 0}
    N = 200
    for _ in range(N):
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = decode_rescaled(encoding, theta)
        if decoded is None:
            counts["decode_None"] += 1
            continue
        econ, eta_s, eps_s, pi_H = decoded
        ms = m_max_share(econ)
        if not np.isfinite(ms) or ms > 0.85:
            counts["max_share>0.85"] += 1
            continue
        sol = _adv.solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol is None:
            counts["solver_None"] += 1
            continue
        if sol["r_V"] <= 1e-6 or sol["r_H"] <= 1e-6:
            counts["r_low"] += 1
            continue
        if sol["Sigma_V"] <= 0 or sol["Sigma_H"] <= 0:
            counts["Sigma_neg"] += 1
            continue
        if sol["chi"] < 0.40:
            counts["chi0_low"] += 1
            continue
        counts["ok"] += 1
    return {"N": N, "counts": counts}


# ============================================================================
# MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", default="all",
                        choices=["diagnostic", "admission", "sweep", "channel_b", "all"])
    parser.add_argument("--out_dir", default=str(HERE))
    parser.add_argument("--n_target_n5", type=int, default=200)
    parser.add_argument("--n_target_n10", type=int, default=100)
    parser.add_argument("--n_target_n20", type=int, default=50)
    parser.add_argument("--n_chB_samples", type=int, default=200)
    parser.add_argument("--timeout_uniform", type=float, default=240.0)
    parser.add_argument("--timeout_chB", type=float, default=240.0)
    args = parser.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    log_lines = []

    def log(msg):
        print(msg, flush=True)
        log_lines.append(msg)

    t0 = time.time()
    log("=" * 78)
    log("FRENTE OBSTACULO 4 - HIGH-DIM ENCODER + Q8 SWEEP")
    log("=" * 78)

    # ----------------------------------------------------------------
    # DIAGNOSTIC
    # ----------------------------------------------------------------
    if args.mode in ("diagnostic", "all"):
        log("\n[1] DIAGNOSTIC: encoder OLD em n_H = 20")
        diag = diagnose_old_encoder()
        log(f"  {json.dumps(diag, indent=2)}")

    # ----------------------------------------------------------------
    # ADMISSION TESTS
    # ----------------------------------------------------------------
    if args.mode in ("admission", "all", "sweep"):
        log("\n[2] ADMISSION TESTS - encoder NEW")

        admission_results = {}
        for (n, n_target, timeout) in [
            (5, args.n_target_n5, args.timeout_uniform),
            (10, args.n_target_n10, args.timeout_uniform),
            (20, args.n_target_n20, args.timeout_uniform),
        ]:
            log(f"\n--- n_V = n_H = {n} ---")
            samples, stats = sample_uniform_K_high_dim(
                n_target=n_target, n_V=n, n_H=n,
                base_seed=42 + n, timeout_s=timeout,
            )
            log(f"  stats: {json.dumps(stats, indent=2)}")
            admission_results[n] = {"stats": stats, "samples": samples}

            if samples:
                dchi_vals = np.array([s["dchi_dpiH"] for s in samples])
                ms_vals = np.array([s["max_share"] for s in samples])
                chi0_vals = np.array([s["chi_0"] for s in samples])
                log(f"  dchi/dpi_H stats: n={len(dchi_vals)} "
                    f"min={dchi_vals.min():.4f} median={np.median(dchi_vals):.4f} "
                    f"max={dchi_vals.max():.4f} "
                    f"violations(<=0)={int(np.sum(dchi_vals <= 0))}")
                log(f"  max_share stats: min={ms_vals.min():.3f} "
                    f"median={np.median(ms_vals):.3f} max={ms_vals.max():.3f} "
                    f"frac>=0.5={(ms_vals >= 0.5).mean():.2%} "
                    f"frac>=0.7={(ms_vals >= 0.7).mean():.2%}")
                log(f"  chi_0 stats: min={chi0_vals.min():.3f} "
                    f"median={np.median(chi0_vals):.3f} max={chi0_vals.max():.3f}")

        # Persiste CSV com results
        csv_path = out / "20-obs4-results-n5-n10-n20.csv"
        all_records = []
        for n, res in admission_results.items():
            all_records.extend(res["samples"])
        if all_records:
            keys = list(all_records[0].keys())
            with csv_path.open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=keys)
                w.writeheader()
                for r in all_records:
                    w.writerow(r)
            log(f"\n  wrote {csv_path} ({len(all_records)} samples)")

        # Persiste JSON com admission stats
        adm_json = out / "20-obs4-admission-stats.json"
        with adm_json.open("w") as f:
            json.dump({n: res["stats"] for n, res in admission_results.items()},
                      f, indent=2, default=str)
        log(f"  wrote {adm_json}")

    # ----------------------------------------------------------------
    # CHANNEL B SEARCH
    # ----------------------------------------------------------------
    if args.mode in ("channel_b", "all"):
        log("\n[3] CHANNEL B SEARCH em n_V = n_H = 5")
        chB_samples, chB_stats = channel_B_search(
            n_V=5, n_H=5,
            n_samples=args.n_chB_samples,
            base_seed=99,
            timeout_s=args.timeout_chB,
        )
        log(f"  chB stats: {json.dumps(chB_stats, indent=2, default=str)}")
        if chB_samples:
            dchi = np.array([s["dchi_dpiH"] for s in chB_samples])
            log(f"  Channel B dchi/dpi_H: min={dchi.min():.4f} "
                f"median={np.median(dchi):.4f} max={dchi.max():.4f} "
                f"n_neg={int(np.sum(dchi < 0))} / {len(dchi)}")

        chB_path = out / "20-obs4-channelB-n5.json"
        with chB_path.open("w") as f:
            json.dump({"stats": chB_stats, "samples": chB_samples},
                      f, indent=2, default=str)
        log(f"  wrote {chB_path}")

    # ----------------------------------------------------------------
    # CONSOLIDATED LOG
    # ----------------------------------------------------------------
    log(f"\nTotal elapsed: {time.time() - t0:.1f}s")
    (out / "20-obs4-run.log").write_text("\n".join(log_lines))


if __name__ == "__main__":
    main()
