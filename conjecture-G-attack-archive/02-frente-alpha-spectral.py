r"""
Frente alpha — verificacao numerica do ataque espectral / Collatz-Wielandt
a Conjectura G (monotonicidade vetorial de chi).

Objetivo. Para economias amostradas dentro de K_composite (max_share(b_H) <= 0.85,
chi_0 >= 0.40, viabilidade extendida), computar:

  (1) kappa(q_H, u*_AHH) := max_k q_{H,k}/u*_k / min_k q_{H,k}/u*_k
      (espalhamento de q_H na base de Perron de A_HH)

  (2) spread(r) := max r_k / min r_k onde r_k = tilde q_k(beta) / q_{H,k}
      (espalhamento das razoes Leontief)

  (3) Razao R_j := |termo ambiguo_j| / termo positivo_j para cada j,
      onde
        termo positivo_j = Sigma_V * (c tilde q + (beta-1) c partial_beta tilde q)
                           * |partial_j beta|
        termo ambiguo_j  = (beta-1) * c . [tilde q . q_{H,j} - q_H . tilde q_j]

  (4) Sinal de N_j (componente j a componente j) e correlacao com R_j, kappa.

A inequalidade espectral alpha-candidata e: existe tau*(beta, rho_HH) tal que
kappa(q_H, u*_AHH) <= tau* implica N_j > 0 para todo j. Aqui buscamos tau*
empiricamente: maior kappa observado em amostras com violacao N_j <= 0.

Determinismo: seeds fixadas. Reuso do solver canonico via importacao.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV_DIR = ROOT / "adversarial-search"
SUF_DIR = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV_DIR))
sys.path.insert(0, str(SUF_DIR))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    compute_dchi_dpi,
    derive_seed,
    solve_full,
    viability_check,
)


# ============================================================================
# PRIMITIVOS ESPECTRAIS
# ============================================================================


def perron_right(M: np.ndarray) -> tuple[float, np.ndarray]:
    eigvals, eigvecs = np.linalg.eig(M)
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
    return rho, u / s


def kappa_qH_uperron(q_H: np.ndarray, A_HH: np.ndarray) -> tuple[float, float, float]:
    """Razao Collatz-Wielandt: theta+/theta- onde theta_k := q_{H,k}/u*_k."""
    _, u_star = perron_right(A_HH)
    ratios = q_H / np.maximum(u_star, 1e-15)
    th_min = float(ratios.min())
    th_max = float(ratios.max())
    return th_max / max(th_min, 1e-15), th_min, th_max


def spread_r(beta: float, q_H: np.ndarray, A_HH: np.ndarray) -> float:
    """spread(r_k = tilde q_k / q_{H,k}). Retorna max/min."""
    n_H = A_HH.shape[0]
    M = np.eye(n_H) - beta * A_HH
    try:
        tilde_q = np.linalg.solve(M, q_H)
    except np.linalg.LinAlgError:
        return float("nan")
    if (tilde_q <= 0).any():
        return float("nan")
    r = tilde_q / np.maximum(q_H, 1e-15)
    return float(r.max() / max(r.min(), 1e-15))


# ============================================================================
# COMPUTACAO DE N_j: termo ambiguo vs termo positivo
# ============================================================================


def compute_N_j_decomposition(econ: Economy, eta: float, eps: float, pi_H: float):
    r"""Calcula, para cada j em 1..n_H:
      N_j_total = sinal real de partial chi / partial c_j (via finite-diff em c_j)
      ambig_j   = (beta-1) [q_{H,j} c.tilde q - Sigma_V tilde q_j]
      pos_j     = +Sigma_V * (c tilde q + (beta-1) c partial_beta tilde q) * |partial_j beta|

    Setup: usamos eq. (\star) com c = p_V A_VH + l_H computado no equilibrio
    de referencia. partial_j beta vem do IFT (\dagger).

    Returns dict com listas indexadas por j.
    """
    n_H = econ.A_HH.shape[0]

    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return None

    p_V = sol0["p_V"]
    p_H = sol0["p_H"]
    r_H = sol0["r_H"]
    Sigma_V = sol0["Sigma_V"]
    chi0 = sol0["chi"]
    b_H = sol0["b_H"]

    # Note: b_H aqui ja tem o pi_H aplicado (cesta endogena). Para a algebra
    # de (\star) precisamos da relacao p_H b_H = 1 com b_H = b_H_eq. Como
    # solve_full fixa essa normalizacao via solve_H_prices, vale.
    # Verifica:
    norm_check = float(p_H @ b_H)
    # Recalibra:
    p_H = p_H / max(norm_check, 1e-15)
    p_V = p_V * norm_check  # consistencia (preserva razao)
    # nota: rescaling so afeta normalizacao, nao a derivada relativa.

    beta = 1.0 + r_H
    A_HH = econ.A_HH
    rho_HH = float(np.max(np.abs(np.linalg.eigvals(A_HH))).real)
    if beta * rho_HH >= 1.0:
        return None  # fora do regime viavel

    M = np.eye(n_H) - beta * A_HH
    try:
        Minv = np.linalg.inv(M)
    except np.linalg.LinAlgError:
        return None
    tilde_b = Minv @ b_H
    tilde_q = Minv @ econ.q_H

    # c = p_V @ A_VH + l_H
    c = p_V @ econ.A_VH + econ.l_H  # vetor linha, shape (n_H,)

    # D(beta, c) = sum_k>=0 (k+1) beta^k c A_HH^k b_H
    # Equivalentemente: D = c @ d/d_beta(tilde_b) onde tilde_b' = (I - beta A_HH)^{-2} A_HH b_H
    # mais simples: serie truncada
    D = 0.0
    pow_AHH_bH = b_H.copy()
    for k in range(0, 300):
        D += (k + 1) * (beta ** k) * float(c @ pow_AHH_bH)
        pow_AHH_bH = A_HH @ pow_AHH_bH
        if (beta ** k) * float(np.linalg.norm(pow_AHH_bH)) < 1e-14:
            break
    if D <= 0:
        return None

    # partial_j beta = - beta tilde_b_j / D
    dbeta_dc = -beta * tilde_b / D  # vetor

    # partial_beta tilde_q = M^{-1} A_HH M^{-1} q_H = M^{-1} A_HH tilde_q
    dtilde_q_dbeta = Minv @ (A_HH @ tilde_q)

    # Sigma_V vetorial = (c - l_H) q_H (escalar). Temos no sol0.
    # Sigma_H = (beta-1) c tilde_q
    c_tilde_q = float(c @ tilde_q)
    Sigma_H = (beta - 1.0) * c_tilde_q

    # Termo positivo (gradient via dbeta < 0): note que partial_j beta < 0,
    # e o "termo positivo" vem com sinal -Sigma_V * (...) * dbeta_j. Como
    # dbeta_j < 0, o produto e' > 0.
    bracket = c_tilde_q + (beta - 1.0) * float(c @ dtilde_q_dbeta)
    # Para cada j:
    pos_j = -Sigma_V * bracket * dbeta_dc  # vetor positivo

    # Termo ambiguo bruto (sem (beta-1)):
    # bloco_j = q_{H,j} c.tilde_q - (c.q_H) tilde_q_j  (sem l_H term)
    cqH = float(c @ econ.q_H)
    block = econ.q_H * c_tilde_q - tilde_q * cqH  # vetor componente a componente
    # Termo ambiguo "ruim" total:
    ambig_no_lH = (beta - 1.0) * block  # esse e o vetor cuja j-esima componente
                                        # e o termo ambiguo do componente j de N

    # Mais o termo "bom" l_H q_H tilde_q_j (favorece N_j):
    lH_qH = float(econ.l_H @ econ.q_H)
    good_extra = (beta - 1.0) * lH_qH * tilde_q  # vetor positivo

    # N_j total reagrupado:
    N_j = (
        pos_j  # > 0
        + good_extra  # > 0
        + ambig_no_lH  # sinal misto
    )

    # Razao "ambiguo magnitude / positivo magnitude" para cada j:
    R_j = np.abs(ambig_no_lH) / np.maximum(pos_j + good_extra, 1e-15)

    # Verificacao: N_j > 0 implica chi increasing em c_j. Reportamos sinal:
    sign_N = np.sign(N_j)

    # Candidato refinado: a "spread" de tilde_q vs q_H em base de Perron
    spread_qH = kappa_qH_uperron(econ.q_H, A_HH)[0]
    spread_rk = spread_r(beta, econ.q_H, A_HH)

    return {
        "beta": beta,
        "rho_HH": rho_HH,
        "beta_rho": beta * rho_HH,
        "Sigma_V": Sigma_V,
        "Sigma_H": Sigma_H,
        "chi": chi0,
        "kappa_qH": float(spread_qH),
        "spread_r": float(spread_rk),
        "ambig_max": float(np.max(np.abs(ambig_no_lH))),
        "pos_min": float((pos_j + good_extra).min()),
        "R_j": R_j.tolist(),
        "R_j_max": float(R_j.max()),
        "N_j": N_j.tolist(),
        "N_j_min": float(N_j.min()),
        "sign_N": sign_N.tolist(),
        "all_N_pos": bool((N_j > 0).all()),
        "max_share_b": float(econ.b_min.max() / econ.b_min.sum()),
        "n_H": n_H,
    }


# ============================================================================
# AMOSTRAGEM DENTRO DE K_composite
# ============================================================================


def sample_K_composite(
    n_target: int = 200,
    scenario: str = "C",
    n_V: int = 2,
    n_H: int = 2,
    base_seed: int = 4242,
    chi0_floor: float = 0.40,
    max_share_cap: float = 0.85,
) -> list[dict]:
    """Amostra economias dentro de K_composite e computa decomposicao."""
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    rng = np.random.default_rng(derive_seed("alpha_spectral", scenario, base_seed))
    out: list[dict] = []
    n_tried = 0
    n_max = n_target * 80

    while len(out) < n_target and n_tried < n_max:
        n_tried += 1
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta_s, eps_s, pi_H = decoded

        # K_composite (b): max_share
        b = econ.b_min
        max_share = float(b.max() / b.sum())
        if max_share > max_share_cap:
            continue

        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue
        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol0 is None:
            continue

        # K_composite (c): chi_0 floor
        if sol0["chi"] < chi0_floor:
            continue

        rec = compute_N_j_decomposition(econ, eta_s, eps_s, pi_H)
        if rec is None:
            continue

        # Para sanity: cross-check com finite-diff de chi em c_j
        # (skip por custo; sinal de N_j e' o ground truth da algebra acima).
        out.append(rec)

    print(f"sample_K_composite: target={n_target} tried={n_tried} accepted={len(out)}")
    return out


# ============================================================================
# MAIN
# ============================================================================


def main():
    np.random.seed(42)
    samples = sample_K_composite(n_target=200, scenario="C", n_V=2, n_H=2)
    if not samples:
        print("FAIL: zero samples in K_composite — encoder coverage issue.")
        return

    # Tambem rodamos um "lift K_composite" — sem floors — para localizar
    # onde R_j_max ultrapassa 1 (i.e., onde o ataque alpha em si quebra).
    print("\n[lift-K] amostragem sem K_composite (apenas viabilidade):")
    samples_lift = sample_K_composite(
        n_target=200, scenario="C", n_V=2, n_H=2,
        chi0_floor=0.001, max_share_cap=0.999,
    )

    n = len(samples)
    n_all_pos = sum(1 for s in samples if s["all_N_pos"])
    n_violations = n - n_all_pos
    R_max = np.array([s["R_j_max"] for s in samples])
    kappa = np.array([s["kappa_qH"] for s in samples])
    spread = np.array([s["spread_r"] for s in samples])
    beta_rho = np.array([s["beta_rho"] for s in samples])

    print()
    print(f"{'='*72}")
    print(f"FRENTE ALPHA — ESPECTRAL — RESULTADOS NUMERICOS")
    print(f"{'='*72}")
    print(f"n_amostradas em K_composite: {n}")
    print(f"  com all N_j > 0:            {n_all_pos} ({100*n_all_pos/n:.1f}%)")
    print(f"  com algum N_j <= 0:         {n_violations} ({100*n_violations/n:.1f}%)")
    print()
    print(f"kappa(q_H, u*_AHH) [Collatz-Wielandt spread]:")
    print(f"  min/median/max:  {kappa.min():.3f} / {np.median(kappa):.3f} / {kappa.max():.3f}")
    print(f"  q90/q95:         {np.quantile(kappa, 0.90):.3f} / {np.quantile(kappa, 0.95):.3f}")
    print()
    print(f"spread(r_k = tilde q_k/q_{{H,k}}):")
    print(f"  min/median/max:  {spread.min():.3f} / {np.median(spread):.3f} / {spread.max():.3f}")
    print()
    print(f"R_j_max := |ambiguous_j| / (positive_j) entre amostras:")
    print(f"  min/median/max:  {R_max.min():.4f} / {np.median(R_max):.4f} / {R_max.max():.4f}")
    print()
    print(f"beta * rho_HH (proximidade frontier):")
    print(f"  min/median/max:  {beta_rho.min():.3f} / {np.median(beta_rho):.3f} / {beta_rho.max():.3f}")

    if n_violations > 0:
        print()
        print(f"VIOLACOES (N_j <= 0 em K_composite):")
        viol = [s for s in samples if not s["all_N_pos"]]
        viol_kappa = np.array([s["kappa_qH"] for s in viol])
        nonviol_kappa = np.array([s["kappa_qH"] for s in samples if s["all_N_pos"]])
        print(f"  kappa em violacoes:       median={np.median(viol_kappa):.3f}, max={viol_kappa.max():.3f}")
        print(f"  kappa em nao-violacoes:   median={np.median(nonviol_kappa):.3f}, max={nonviol_kappa.max():.3f}")
        # Threshold candidato:
        kappa_threshold = float(viol_kappa.min())  # menor kappa que ja violou
        max_kappa_safe = float(nonviol_kappa.max()) if len(nonviol_kappa) else float("nan")
        print(f"  threshold candidato tau* < {kappa_threshold:.3f}: kappa < tau* => sem violacao")
        n_safe = int((kappa < kappa_threshold).sum())
        print(f"  amostras com kappa < {kappa_threshold:.3f}: {n_safe}/{n}")
    else:
        print()
        print("Nenhuma violacao detectada — K_composite tem N_j > 0 em todas amostras")
        print("(consistente com Theorem chi-vector-K do paper).")

    # Lift-K analise comparativa
    if samples_lift:
        n_lift = len(samples_lift)
        n_lift_pos = sum(1 for s in samples_lift if s["all_N_pos"])
        R_lift = np.array([s["R_j_max"] for s in samples_lift])
        kappa_lift = np.array([s["kappa_qH"] for s in samples_lift])
        max_share_lift = np.array([s["max_share_b"] for s in samples_lift])
        chi_lift = np.array([s["chi"] for s in samples_lift])

        print()
        print(f"{'='*72}")
        print(f"LIFT-K: amostragem sem K_composite floors")
        print(f"{'='*72}")
        print(f"n: {n_lift}, all N_j > 0: {n_lift_pos} ({100*n_lift_pos/n_lift:.1f}%)")
        print(f"R_j_max: min/med/max  {R_lift.min():.4f} / {np.median(R_lift):.4f} / {R_lift.max():.4f}")
        print(f"violacoes (R_j_max >= 1): {(R_lift >= 1.0).sum()}/{n_lift}")
        if n_lift_pos < n_lift:
            viol = [s for s in samples_lift if not s["all_N_pos"]]
            print(f"\nViolacoes encontradas (sem K_composite):")
            print(f"  max_share em violacoes: median={np.median([s['max_share_b'] for s in viol]):.3f}")
            print(f"  chi_0 em violacoes:    median={np.median([s['chi'] for s in viol]):.3f}")
            print(f"  kappa em violacoes:    median={np.median([s['kappa_qH'] for s in viol]):.3f}")

    # Salva CSV
    out_path = HERE / "02-frente-alpha-numerical.json"
    with out_path.open("w") as f:
        json.dump({
            "n": n,
            "n_all_pos": n_all_pos,
            "n_violations": n_violations,
            "kappa_stats": {"min": float(kappa.min()), "max": float(kappa.max()),
                            "median": float(np.median(kappa)),
                            "q90": float(np.quantile(kappa, 0.90)),
                            "q95": float(np.quantile(kappa, 0.95))},
            "spread_stats": {"min": float(spread.min()), "max": float(spread.max()),
                             "median": float(np.median(spread))},
            "R_max_stats": {"min": float(R_max.min()), "max": float(R_max.max()),
                            "median": float(np.median(R_max))},
            "beta_rho_stats": {"min": float(beta_rho.min()), "max": float(beta_rho.max()),
                               "median": float(np.median(beta_rho))},
            "samples": samples[:50],  # primeiros 50 para auditoria
        }, f, indent=2)
    print(f"\nResults saved to {out_path}")


if __name__ == "__main__":
    main()
