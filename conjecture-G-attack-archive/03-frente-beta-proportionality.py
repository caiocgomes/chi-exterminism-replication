r"""
Frente beta — proporcionalidade aproximada como cota perturbativa para
Conjectura G.

Estrategia (ver 01-simple-attempt.md, conjectura-vetorial-dualidade.md):
  - Theorem chi-vector-prop fecha o caso q_H = kappa * b_H.
  - Conjectura G permanece aberta no caso q_H arbitrario (com K_composite
    como inner approximation empirica certificada por busca adversarial).
  - Candidato perturbativo: se q_H esta L2-perto de kappa^* b_H, talvez
    N_j > 0 sobreviva por continuidade.

Testes:
  (R1) Resíduo de proporcionalidade com cesta:
       kappa_b^* = <q_H, b_H>/<b_H, b_H>;  delta_b = q_H - kappa_b^* b_H
       eps_b = ||delta_b|| / ||b_H||
  (R2) Resíduo de eigenvector de A_HH (a identidade-chave de 01):
       gamma^* = <tilde_q, q_H>/<q_H, q_H>;  delta_e = tilde_q - gamma^* q_H
       eps_e = ||delta_e|| / ||tilde_q||
  (R3) Resíduo c-ponderado: o termo ambíguo é
       c \cdot [tilde_q q_{H,j} - q_H tilde_q_j].
       Norma natural: ||tilde_q q_H^T - q_H tilde_q^T||_F (ou *projecao em c*).

Computamos N_j ANALITICAMENTE (nao via compute_dchi_dpi de adversarial_search,
que da partial chi/partial pi_H — direcao composta no espaco de c).
Formula (de 01-simple-attempt.md):

  N_j = (beta-1) [q_{H,j} c tilde_q  -  Sigma_V tilde_q_j]
        - Sigma_V [c tilde_q + (beta-1) c partial_beta tilde_q] * partial_j beta

  partial_j beta = - beta * tilde_b_j / D,   D = sum_k (k+1) beta^k c A_HH^k b_H

Saidas:
  - 03-frente-beta-proportionality.csv: por economia x componente j, registramos
    N_j, sinal, eps_b, eps_e e demais primitivos.
  - 03-frente-beta-proportionality.png: scatter eps_b vs N_j; mesmo para eps_e
    e a norma de Frobenius do "wedge" (tilde_q q_H^T - q_H tilde_q^T).
  - summary impresso com cota empirica eps^*.

OBSERVACAO IMPORTANTE:
  No solver canonico (adversarial_search), q_H e amostrado INDEPENDENTEMENTE
  de b_H. Logo eps_b ~ O(1) tipicamente. A hipotese literal "K_composite implica
  eps_b pequeno" e provavelmente falsa. Reportamos sem maquilagem.
"""
from __future__ import annotations

import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV_DIR = ROOT / "adversarial-search"
SC_DIR = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV_DIR))
sys.path.insert(0, str(SC_DIR))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    compute_dchi_dpi,
    derive_seed,
    solve_full,
    viability_check,
)
from sufficient_condition_search import all_k_metrics  # noqa: E402

RNG_SEED_GLOBAL = 4242
np.random.seed(RNG_SEED_GLOBAL)


def compute_ground_truth_dchi_dAVH(econ: Economy, eta: float, eps: float, pi_H: float,
                                    h: float = 1e-5) -> np.ndarray | None:
    r"""Ground truth: dchi/dA_VH[k,j] numerico via central difference.

    Em qualquer scenario (A, B, C, D), retorna matriz n_V x n_H.
    Conjectura G empirica: TODOS os (k, j) devem ter dchi/dA_VH[k,j] > 0.
    """
    n_V, n_H = econ.A_VH.shape
    out = np.zeros((n_V, n_H))
    for k in range(n_V):
        for j in range(n_H):
            eps_mat = np.zeros_like(econ.A_VH); eps_mat[k, j] = h
            econ_p = Economy(
                A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH + eps_mat,
                tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
                lambda_V=econ.lambda_V,
            )
            econ_m = Economy(
                A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH - eps_mat,
                tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
                lambda_V=econ.lambda_V,
            )
            sp = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
            sm = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
            if sp is None or sm is None:
                return None
            out[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    return out


# ===========================================================================
# Computo analitico de N_j a partir do equilibrio (econ, sol)
# ===========================================================================

def compute_N_vector(econ: Economy, sol: dict) -> dict:
    r"""Computa N_j para j = 0,...,n_H-1, dada uma economia em equilibrio.

    CONVENCAO DE PRECO H (do solver canonico):
      p_H (I - beta A_HH) = c    =>   p_H = c (I - beta A_HH)^{-1}
      (NAO p_H (I - beta A_HH) = beta c, como aparece em algumas releituras)

    Sob esta convencao, fechamento p_H b_H = 1 vira:
      Phi(beta, c) = c (I - beta A_HH)^{-1} b_H = c tilde_b = 1
    e Sigma_H = (r_H / (1 + r_H)) p_H q_H = ((beta-1)/beta) c tilde_q.

    Derivadas:
      partial_j beta: Phi = 1 => partial_j Phi = tilde_b_j + c (partial_beta tilde_b) partial_j beta = 0
        => partial_j beta = - tilde_b_j / (c partial_beta tilde_b)
        (NAO -beta tilde_b_j / D do framing alternativo)

      partial Sigma_H / partial c_j:
        Sigma_H = ((beta-1)/beta) c tilde_q
        d/dc_j = ((beta-1)/beta) tilde_q_j + d/d_beta[((beta-1)/beta) c tilde_q] * partial_j beta
        d/d_beta = (1/beta^2) c tilde_q + ((beta-1)/beta) c partial_beta tilde_q
    """
    A_HH = econ.A_HH
    # FIX: usar b_H DE EQUILIBRIO (sol['b_H']), nao b_min, porque a fechadura
    # p_H b_H = 1 que pina beta usa o b_H endogeno em pi_H > 0.
    # Em pi_H = 0, sol['b_H'] = b_min (verificavel).
    b_H = sol.get("b_H", econ.b_min)
    if b_H is None or len(np.asarray(b_H).shape) == 0:
        b_H = econ.b_min
    q_H = econ.q_H
    l_H = econ.l_H
    n_H = A_HH.shape[0]

    p_V = sol["p_V"]
    p_H = sol["p_H"]
    r_H = sol["r_H"]
    Sigma_V = float(sol["Sigma_V"])
    Sigma_H = float(sol["Sigma_H"])

    beta = 1.0 + r_H
    c = p_V @ econ.A_VH + l_H  # vetor linha (n_H,)
    M = np.eye(n_H) - beta * A_HH
    try:
        Minv = np.linalg.inv(M)
    except np.linalg.LinAlgError:
        return None

    tilde_b = Minv @ b_H
    tilde_q = Minv @ q_H

    # partial_beta tilde_b = Minv A_HH tilde_b (derivada de (I-beta A) X = b em beta)
    partial_beta_tilde_b = Minv @ (A_HH @ tilde_b)
    c_partial_beta_tilde_b = float(c @ partial_beta_tilde_b)

    # partial_j beta = - tilde_b_j / (c partial_beta tilde_b)
    partial_beta_j = -tilde_b / max(c_partial_beta_tilde_b, 1e-30)

    # partial_beta tilde_q = Minv A_HH tilde_q
    partial_beta_tilde_q = Minv @ (A_HH @ tilde_q)
    c_tilde_q = float(c @ tilde_q)
    c_partial_beta_tilde_q = float(c @ partial_beta_tilde_q)

    # Sigma_H = ((beta-1)/beta) c tilde_q
    # d Sigma_H / d c_j (total)
    direct_dSH = ((beta - 1.0) / beta) * tilde_q
    # d/d_beta[(beta-1)/beta] = 1/beta^2
    # d/d_beta[c tilde_q] = c partial_beta tilde_q (nao depende de c_j)
    # CUIDADO: aqui c entra como parametro tambem; partial total /partial c_j tem
    # parte direta (acima) E parte via beta (abaixo)
    factor_inside_beta = (1.0 / beta**2) * c_tilde_q + ((beta - 1.0) / beta) * c_partial_beta_tilde_q
    indirect_dSH = factor_inside_beta * partial_beta_j
    dSH_dc = direct_dSH + indirect_dSH  # (n_H,)

    # partial Sigma_V/partial c_j = q_{H,j}  (Sigma_V = (c - l_H) q_H em scenario A)
    dSV_dc = q_H.copy()

    N = dSV_dc * Sigma_H - Sigma_V * dSH_dc

    # Verificacao de signo: dchi/dc_j = N_j / (Sigma_V + Sigma_H)^2
    denom2 = (Sigma_V + Sigma_H) ** 2
    dchi_dc = N / max(denom2, 1e-30)
    # D auxiliar (para reportar)
    D = c_partial_beta_tilde_b

    # ---- Residuos ----
    # R1: kappa_b^* = <q_H, b_H>/<b_H, b_H>
    qb = float(q_H @ b_H)
    bb = float(b_H @ b_H)
    kappa_b_star = qb / max(bb, 1e-30)
    delta_b = q_H - kappa_b_star * b_H
    eps_b = float(np.linalg.norm(delta_b) / max(np.linalg.norm(b_H), 1e-30))
    eps_b_q = float(np.linalg.norm(delta_b) / max(np.linalg.norm(q_H), 1e-30))

    # R2: tilde_q vs q_H proporcionalidade (eigenvetor de A_HH)
    tq_q = float(tilde_q @ q_H)
    qq = float(q_H @ q_H)
    gamma_star = tq_q / max(qq, 1e-30)
    delta_e = tilde_q - gamma_star * q_H
    eps_e = float(np.linalg.norm(delta_e) / max(np.linalg.norm(tilde_q), 1e-30))
    eps_e_q = float(np.linalg.norm(delta_e) / max(np.linalg.norm(q_H), 1e-30))

    # R3: wedge norm — captura que a identidade-chave do bloco ambiguo e
    # exatamente sobre o gap entre tilde_q e q_H.
    wedge = np.outer(tilde_q, q_H) - np.outer(q_H, tilde_q)
    wedge_frob = float(np.linalg.norm(wedge, "fro"))
    # Normalizado por ||q_H|| ||tilde_q||
    wedge_norm = wedge_frob / max(np.linalg.norm(q_H) * np.linalg.norm(tilde_q), 1e-30)

    # R3': norma c-ponderada do bloco ambiguo
    # bloco_j = c [tilde_q q_{H,j} - q_H tilde_q_j]
    # = (c tilde_q) q_{H,j} - (c q_H) tilde_q_j
    cqh = float(c @ q_H)
    bloco_amb = c_tilde_q * q_H - cqh * tilde_q  # vetor de tamanho n_H, j-th component
    bloco_amb_norm = float(np.linalg.norm(bloco_amb))
    # Normalizado por |Sigma_V| (escala natural)
    bloco_amb_normalized = bloco_amb_norm / max(abs(Sigma_V), 1e-30)

    # ----- GROUND TRUTH: dchi/dA_VH[k,j] numerico (valido em qualquer scenario) -----
    # Conjectura G: chi crescente em A_VH componente-wise.
    # Ground truth: dchi/dA_VH[k,j] > 0 para todo (k, j).
    h_num = 1e-5
    dchi_dAVH = np.zeros((econ.A_VV.shape[0], n_H))
    pertubation_succeeded = True
    sol_dict = sol  # solve_full chama com eta, eps embutido — recuperar de fora se preciso
    # Os valores eta, eps usados nao estao em sol; passamos via attribute? Nao.
    # Simplificacao: scenario decidido por presenca de tilde_A_HV (eps) ou tilde_l_V (eta).
    # Para sanity: assumiremos que o sol veio com mesmo eta, eps. O caller passa.
    return {
        "n_H": n_H,
        "beta": beta,
        "Sigma_V": Sigma_V,
        "Sigma_H": Sigma_H,
        "c": c,
        "tilde_b": tilde_b,
        "tilde_q": tilde_q,
        "D": D,
        "partial_beta_j": partial_beta_j,
        "N": N,
        "N_min": float(N.min()),
        "N_max": float(N.max()),
        "all_N_pos": bool((N > 0).all()),
        "any_N_neg": bool((N < 0).any()),
        "dchi_dc": dchi_dc,
        # Residuos
        "kappa_b_star": kappa_b_star,
        "eps_b": eps_b,
        "eps_b_q": eps_b_q,
        "delta_b_max": float(np.max(np.abs(delta_b))),
        "gamma_star": gamma_star,
        "eps_e": eps_e,
        "eps_e_q": eps_e_q,
        "delta_e_max": float(np.max(np.abs(delta_e))),
        "wedge_frob": wedge_frob,
        "wedge_norm": wedge_norm,
        "bloco_amb_norm": bloco_amb_norm,
        "bloco_amb_normalized": bloco_amb_normalized,
    }


# ===========================================================================
# Sampling broad — NAO filtra por dchi positivo
# ===========================================================================

def sample_economies_broad(
    n_target: int,
    scenario: str = "C",
    n_V: int = 2,
    n_H: int = 2,
    base_seed: int = 7777,
    chi_0_band: tuple[float, float] = (0.05, 0.95),
    enforce_K_composite: bool = True,
    max_attempts_factor: int = 80,
) -> list[dict]:
    """Amostra economias viaveis no scenario C. Sem filtro por dchi.

    Se enforce_K_composite=True, mantem APENAS economias com max_share<=0.85
    e chi_0>=0.40 (cláusulas (b)-(c) de K_composite). Cláusula (a) — extended
    viability — e validada apenas pelo viability_check (proxy).
    """
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    rng = np.random.default_rng(derive_seed("frente_beta_broad", scenario, base_seed))
    accepted: list[dict] = []
    n_tried = 0
    n_max = n_target * max_attempts_factor

    while len(accepted) < n_target and n_tried < n_max:
        n_tried += 1
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta_s, eps_s, pi_H = decoded
        if scenario == "A":
            eta_s = eps_s = 0.0
        # Frente beta opera em pi_H=0 (b_H exogeneo, sem feedback de basket).
        # Conjectura G e a derivada parcial estatica.
        pi_H = 0.0
        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue
        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol0 is None:
            continue

        chi0 = sol0["chi"]
        if not (chi_0_band[0] <= chi0 <= chi_0_band[1]):
            continue

        if enforce_K_composite:
            p = econ.b_min / max(econ.b_min.sum(), 1e-30)
            if p.max() > 0.85:
                continue
            if chi0 < 0.40:
                continue

        rec = {
            "econ": econ,
            "eta_s": eta_s,
            "eps_s": eps_s,
            "pi_H": pi_H,
            "scenario": scenario, "n_V": n_V, "n_H": n_H,
            "chi_0": chi0,
            "Sigma_V_sol": sol0["Sigma_V"],
            "Sigma_H_sol": sol0["Sigma_H"],
            "r_V": sol0["r_V"],
            "r_H": sol0["r_H"],
            "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real),
            "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real),
            "max_share_b": float(p.max()) if 'p' in dir() else float(econ.b_min.max() / econ.b_min.sum()),
        }
        if 'p' not in dir() or rec.get("max_share_b") is None:
            p = econ.b_min / max(econ.b_min.sum(), 1e-30)
            rec["max_share_b"] = float(p.max())
        rec["sol"] = sol0
        accepted.append(rec)

    return accepted


# ===========================================================================
# Plots
# ===========================================================================

def make_plots(rows: list[dict], rows_outside: list[dict],
               rows_contra: list[dict], out_dir: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(2, 3, figsize=(16, 9))

    def scatter_in_out(ax, key_x, key_y, title, xscale="linear", yscale="symlog"):
        for rows_, color, label, marker, size in [
            (rows, "steelblue", "in K_comp", "o", 12),
            (rows_outside, "salmon", "outside K_comp", "o", 12),
            (rows_contra, "black", "contraexemplo", "*", 200),
        ]:
            xs = [r[key_x] for r in rows_ if key_x in r and key_y in r]
            ys = [r[key_y] for r in rows_ if key_x in r and key_y in r]
            ax.scatter(xs, ys, s=size, alpha=0.7, color=color, label=label, marker=marker)
        ax.axhline(0, color="black", linewidth=0.6)
        try:
            ax.set_xscale(xscale); ax.set_yscale(yscale)
        except Exception:
            ax.set_yscale("linear")
        ax.set_xlabel(key_x); ax.set_ylabel(key_y)
        ax.set_title(title, fontsize=10)
        ax.legend(fontsize=7, loc="best")

    scatter_in_out(axs[0, 0], "eps_b", "N_min", "R1: eps_b vs N_min (worst component)")
    scatter_in_out(axs[0, 1], "eps_e", "N_min", "R2: eps_e (eigvec residual) vs N_min")
    scatter_in_out(axs[0, 2], "wedge_norm", "N_min",
                   "R3: ||tilde_q q^T - q tilde_q^T||/||q||||tilde_q|| vs N_min")
    scatter_in_out(axs[1, 0], "eps_b", "all_N_pos_int",
                   "R1: eps_b vs all_N_pos (1=ok)", yscale="linear")
    scatter_in_out(axs[1, 1], "max_share_b", "eps_b",
                   "max_share_b vs eps_b", yscale="linear")
    scatter_in_out(axs[1, 2], "chi_0", "eps_b",
                   "chi_0 vs eps_b", yscale="linear")

    plt.tight_layout()
    plt.savefig(out_dir / "03-frente-beta-proportionality.png", dpi=150, bbox_inches="tight")
    plt.savefig(out_dir / "03-frente-beta-proportionality.pdf", bbox_inches="tight")
    plt.close()


# ===========================================================================
# MAIN
# ===========================================================================

def main():
    import argparse
    p = argparse.ArgumentParser()
    p.add_argument("--n_in", type=int, default=250,
                   help="Economias dentro de K_composite")
    p.add_argument("--n_out", type=int, default=200,
                   help="Economias fora (chi_0 ou max_share violando)")
    p.add_argument("--out_dir", default=str(HERE))
    args = p.parse_args()
    out_dir = Path(args.out_dir); out_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    log_lines: list[str] = []
    def log(s):
        print(s); log_lines.append(s)

    log("=" * 78)
    log("FRENTE BETA — proporcionalidade aproximada (Conjectura G)")
    log("=" * 78)

    # ---- 0) Carrega contraexemplo conhecido (near_miss_C_2x2.json) ----
    contra_path = ADV_DIR / "near_miss_C_2x2.json"
    contra_rec = None
    if contra_path.exists():
        log(f"\n[0] Carregando contraexemplo {contra_path.name}...")
        with contra_path.open() as f:
            d = json.load(f)
        econ_c = Economy(
            A_VV=np.array(d["A_VV"]),
            A_HH=np.array(d["A_HH"]),
            A_VH=np.array(d["A_VH"]),
            tilde_A_HV=np.array(d["tilde_A_HV"]),
            tilde_l_V=np.array(d["tilde_l_V"]),
            l_H=np.array(d["l_H"]),
            b_min=np.array(d["b_min"]),
            eta_compose=np.array(d["eta_compose"]),
            alpha_H=float(d["alpha_H"]),
            q_H=np.array(d["q_H"]),
            q_V=np.array(d["q_V"]),
            lambda_V=float(d["lambda_V"]),
        )
        eta_c = float(d["eta"]); eps_c = float(d["eps"]); pi_c = float(d["pi_H_decoded"])
        sol_c = solve_full(econ_c, eta=eta_c, eps=eps_c, pi_H=pi_c)
        if sol_c is not None:
            p_share = float(econ_c.b_min.max() / max(econ_c.b_min.sum(), 1e-30))
            contra_rec = {
                "econ": econ_c, "sol": sol_c,
                "eta_s": eta_c, "eps_s": eps_c, "pi_H": pi_c,
                "scenario": "C", "n_V": 2, "n_H": 2,
                "chi_0": sol_c["chi"],
                "max_share_b": p_share,
                "Sigma_V_sol": sol_c["Sigma_V"],
                "Sigma_H_sol": sol_c["Sigma_H"],
                "r_V": sol_c["r_V"], "r_H": sol_c["r_H"],
                "rho_VV": float(np.max(np.abs(np.linalg.eigvals(econ_c.A_VV))).real),
                "rho_HH": float(np.max(np.abs(np.linalg.eigvals(econ_c.A_HH))).real),
            }
            log(f"  contraexemplo: chi_0={sol_c['chi']:.4f} max_share_b={p_share:.4f}")
            log(f"  K_composite verifica? max_share<=0.85: {p_share<=0.85}, "
                f"chi_0>=0.4: {sol_c['chi']>=0.40}")
        else:
            log("  *** falha ao resolver contraexemplo ***")

    # ---- 1) Sampling em K_composite (n=250) ----
    log(f"\n[1] Sampling N={args.n_in} em K_composite (chi_0>=0.4, max_share<=0.85)...")
    in_K = sample_economies_broad(
        n_target=args.n_in,
        enforce_K_composite=True,
        chi_0_band=(0.40, 0.95),
    )
    log(f"  obtidos: {len(in_K)} dentro de K_composite")

    log(f"\n[1b] Sampling N={args.n_out} fora de K_composite (chi_0 in [0.05,0.4) ou max_share>0.85)...")
    # Aproximacao: amostrar broad sem K, e MANTER apenas os que violam
    raw = sample_economies_broad(
        n_target=args.n_out * 4,  # over-amostra
        enforce_K_composite=False,
        chi_0_band=(0.05, 0.95),
        max_attempts_factor=120,
    )
    out_K = []
    for r in raw:
        p_share = r["max_share_b"]
        chi0 = r["chi_0"]
        if (p_share > 0.85) or (chi0 < 0.40):
            out_K.append(r)
            if len(out_K) >= args.n_out:
                break
    log(f"  obtidos: {len(out_K)} fora de K_composite")

    # ---- 2) Computo de N_j por economia ----
    log("\n[2] Computando N_j analitico em cada economia...")
    rows_in: list[dict] = []
    rows_out: list[dict] = []
    rows_contra: list[dict] = []
    contra_list = [contra_rec] if contra_rec is not None else []
    for label, lst, target in [("in_K", in_K, rows_in), ("out_K", out_K, rows_out),
                                ("contra", contra_list, rows_contra)]:
        for rec in lst:
            try:
                Nres = compute_N_vector(rec["econ"], rec["sol"])
            except Exception as e:
                continue
            if Nres is None:
                continue
            # Ground truth numerical: dchi/dA_VH (valido em qualquer scenario)
            try:
                gt_dchi_dAVH = compute_ground_truth_dchi_dAVH(
                    rec["econ"], eta=rec["eta_s"], eps=rec["eps_s"],
                    pi_H=rec["pi_H"], h=1e-5,
                )
            except Exception:
                gt_dchi_dAVH = None
            if gt_dchi_dAVH is not None:
                gt_min = float(gt_dchi_dAVH.min())
                gt_max = float(gt_dchi_dAVH.max())
                gt_all_pos = bool((gt_dchi_dAVH > 0).all())
            else:
                gt_min = float("nan"); gt_max = float("nan"); gt_all_pos = None

            row = {
                "label": label,
                "n_H": Nres["n_H"],
                "beta": Nres["beta"],
                "Sigma_V": Nres["Sigma_V"],
                "Sigma_H": Nres["Sigma_H"],
                "chi_0": rec["chi_0"],
                "max_share_b": rec["max_share_b"],
                "rho_HH": rec["rho_HH"],
                "rho_VV": rec["rho_VV"],
                "N_min": Nres["N_min"],
                "N_max": Nres["N_max"],
                "all_N_pos": Nres["all_N_pos"],
                "all_N_pos_int": int(Nres["all_N_pos"]),
                "any_N_neg": Nres["any_N_neg"],
                # Ground truth via dchi/dA_VH
                "gt_min": gt_min,
                "gt_max": gt_max,
                "gt_all_pos": gt_all_pos,
                "gt_all_pos_int": int(gt_all_pos) if gt_all_pos is not None else None,
                "kappa_b_star": Nres["kappa_b_star"],
                "eps_b": Nres["eps_b"],
                "eps_b_q": Nres["eps_b_q"],
                "delta_b_max": Nres["delta_b_max"],
                "gamma_star": Nres["gamma_star"],
                "eps_e": Nres["eps_e"],
                "eps_e_q": Nres["eps_e_q"],
                "delta_e_max": Nres["delta_e_max"],
                "wedge_frob": Nres["wedge_frob"],
                "wedge_norm": Nres["wedge_norm"],
                "bloco_amb_norm": Nres["bloco_amb_norm"],
                "bloco_amb_normalized": Nres["bloco_amb_normalized"],
                "D": Nres["D"],
            }
            target.append(row)
    log(f"  in_K processadas: {len(rows_in)} | out_K: {len(rows_out)} | "
        f"contra: {len(rows_contra)}")
    if rows_contra:
        c0 = rows_contra[0]
        log(f"  CONTRAEXEMPLO: N_min={c0['N_min']:.4f} N_max={c0['N_max']:.4f} "
            f"all_N_pos={c0['all_N_pos']} eps_b={c0['eps_b']:.4f} "
            f"eps_e={c0['eps_e']:.4f} wedge_norm={c0['wedge_norm']:.4f} "
            f"max_share_b={c0['max_share_b']:.4f} chi_0={c0['chi_0']:.4f}")
        log(f"  CONTRAEXEMPLO ground truth: gt_min={c0['gt_min']:.4f} gt_max={c0['gt_max']:.4f} "
            f"gt_all_pos={c0['gt_all_pos']}")
        # SANITY check da identidade p_H b_H = 1 no equilibrio do contra
        if contra_rec is not None:
            sol_c = contra_rec["sol"]
            b_eq = sol_c.get("b_H", contra_rec["econ"].b_min)
            ph_b = float(sol_c["p_H"] @ b_eq)
            log(f"  SANITY contraex: p_H b_H_eq = {ph_b:.6f} (deve ser 1)")
            log(f"     b_H_eq (do sol) = {b_eq}")
            log(f"     b_min original  = {contra_rec['econ'].b_min}")

    # ---- 3) Estatisticas ----
    log("\n[3] Estatisticas dos residuos:")
    def desc(rows, key, label):
        vals = np.array([r[key] for r in rows if key in r and np.isfinite(r[key])])
        if len(vals) == 0:
            log(f"  {label} ({key}): vazio")
            return
        log(f"  {label} ({key}): min={vals.min():.4f} p25={np.percentile(vals,25):.4f} "
            f"med={np.median(vals):.4f} p75={np.percentile(vals,75):.4f} "
            f"max={vals.max():.4f} mean={vals.mean():.4f}")

    log("\n  --- IN K_composite ---")
    desc(rows_in, "eps_b", "eps_b (R1: residuo proporcionalidade com b_H)")
    desc(rows_in, "eps_b_q", "eps_b_q (normalizado por ||q_H||)")
    desc(rows_in, "eps_e", "eps_e (R2: residuo eigenvetor de A_HH)")
    desc(rows_in, "eps_e_q", "eps_e_q (normalizado por ||q_H||)")
    desc(rows_in, "wedge_norm", "wedge_norm (||tq qT - q tqT||/||q||||tq||)")
    desc(rows_in, "bloco_amb_normalized", "bloco_amb / |Sigma_V|")
    desc(rows_in, "N_min", "N_min (analitico, exato em scenario A)")
    desc(rows_in, "gt_min", "gt_min (numerico via dchi/dA_VH, ground truth)")
    n_pos_in = sum(r["all_N_pos"] for r in rows_in)
    n_gt_pos_in = sum(1 for r in rows_in if r.get("gt_all_pos"))
    log(f"  Q8 (all_N_pos analitico): {n_pos_in}/{len(rows_in)} "
        f"({100*n_pos_in/max(len(rows_in),1):.1f}%)")
    log(f"  Q8 (gt_all_pos numerico): {n_gt_pos_in}/{len(rows_in)} "
        f"({100*n_gt_pos_in/max(len(rows_in),1):.1f}%)")

    log("\n  --- OUT K_composite ---")
    desc(rows_out, "eps_b", "eps_b")
    desc(rows_out, "eps_e", "eps_e")
    desc(rows_out, "wedge_norm", "wedge_norm")
    desc(rows_out, "N_min", "N_min (analitico)")
    desc(rows_out, "gt_min", "gt_min (numerico)")
    n_pos_out = sum(r["all_N_pos"] for r in rows_out)
    n_gt_pos_out = sum(1 for r in rows_out if r.get("gt_all_pos"))
    log(f"  Q8 (all_N_pos analitico): {n_pos_out}/{len(rows_out)} "
        f"({100*n_pos_out/max(len(rows_out),1):.1f}%)")
    log(f"  Q8 (gt_all_pos numerico): {n_gt_pos_out}/{len(rows_out)} "
        f"({100*n_gt_pos_out/max(len(rows_out),1):.1f}%)")

    # ---- 4) Threshold de eps^* — separa N>0 de N<0 ----
    log("\n[4] Threshold eps^*: existe limiar tal que eps_b <= eps^* => N_j>0?")
    all_rows = rows_in + rows_out + rows_contra

    def find_threshold(rows, key, label, status_key="gt_all_pos"):
        # Usa ground truth numerico se disponivel; senao fallback all_N_pos
        rows_use = [r for r in rows if r.get(status_key) is not None]
        if not rows_use:
            rows_use = rows; status_key = "all_N_pos"
        # Particiona em pos (status=True) e neg
        pos = sorted([r[key] for r in rows_use if r[status_key] and np.isfinite(r[key])])
        neg = sorted([r[key] for r in rows_use if not r[status_key] and np.isfinite(r[key])])
        if not pos or not neg:
            log(f"  {label}: insufficient data (pos={len(pos)}, neg={len(neg)})")
            return
        log(f"  {label}: |pos|={len(pos)} |neg|={len(neg)}")
        log(f"    pos: min={pos[0]:.4f} med={np.median(pos):.4f} max={pos[-1]:.4f}")
        log(f"    neg: min={neg[0]:.4f} med={np.median(neg):.4f} max={neg[-1]:.4f}")
        # Maior eps com 100% de positivos abaixo
        # Procura eps^* tal que (rows com key <= eps^*) sao TODOS positivos
        # Estrategia: ordena por key, varre.
        sorted_rows = sorted(rows_use, key=lambda r: r[key])
        eps_max_clean = None
        for r in sorted_rows:
            if r[status_key]:
                eps_max_clean = r[key]
            else:
                break
        if eps_max_clean is not None:
            n_under = sum(1 for r in sorted_rows if r[key] <= eps_max_clean)
            log(f"    eps^*_clean (maior {key} sem violacao abaixo): {eps_max_clean:.4f} "
                f"(n_under={n_under})")
        else:
            log(f"    eps^*_clean: nao existe (primeiro item ja viola)")
        # Cota soft: maior eps com >=99% de positivos abaixo
        for thresh in (0.99, 0.95, 0.90):
            n_total = len(sorted_rows)
            best_eps_soft = None
            for i in range(n_total):
                under = sorted_rows[: i + 1]
                frac_pos = sum(1 for r in under if r[status_key]) / len(under)
                if frac_pos >= thresh:
                    best_eps_soft = under[-1][key]
            if best_eps_soft is not None:
                log(f"    eps^*_soft({thresh*100:.0f}%): {best_eps_soft:.4f}")

    find_threshold(all_rows, "eps_b", "R1 eps_b")
    find_threshold(all_rows, "eps_e", "R2 eps_e")
    find_threshold(all_rows, "wedge_norm", "R3 wedge_norm")
    find_threshold(all_rows, "bloco_amb_normalized", "R3' bloco_amb / |Sigma_V|")

    # ---- 5) Correlacoes dentro de K_composite ----
    log("\n[5] Correlacoes dentro de K_composite (ja certificado):")
    if rows_in:
        for keyx in ("max_share_b", "chi_0", "rho_HH"):
            for keyy in ("eps_b", "eps_e", "wedge_norm"):
                xs = np.array([r[keyx] for r in rows_in if np.isfinite(r[keyx])])
                ys = np.array([r[keyy] for r in rows_in if np.isfinite(r[keyy])])
                if len(xs) > 5 and len(ys) > 5:
                    n_min = min(len(xs), len(ys))
                    corr = float(np.corrcoef(xs[:n_min], ys[:n_min])[0, 1])
                    log(f"  corr({keyx}, {keyy}) = {corr:+.3f}")

    # ---- 5b) Homotopia do contraexemplo: q_H = (1-t) q_H_contra + t * kappa* b_H ----
    if contra_rec is not None:
        log("\n[5b] Homotopia: deformando q_H do contraexemplo para proporcional.")
        log("    A cada t in [0,1], q_H(t) = (1-t) q_H_contra + t kappa^* b_H,")
        log("    medindo eps_b(t), N_min(t).")
        econ_c = contra_rec["econ"]
        sol_c = contra_rec["sol"]
        b_H = econ_c.b_min
        q_H_orig = econ_c.q_H.copy()
        kappa_target = float(q_H_orig @ b_H) / max(float(b_H @ b_H), 1e-30)
        target = kappa_target * b_H

        homo_rows = []
        ts = np.linspace(0.0, 1.0, 21)
        # ABORDAGEM: congelar p_V, p_H, beta, c do equilibrio original e variar
        # apenas q_H. N_j é polinomial em q_H quando os dados de preco estao fixos.
        # Isto isola a continuidade que o lemma item (iv) requer.
        log("    [modo congelado: p_V, p_H, beta fixos do equilibrio do contra]")
        p_V_fix = sol_c["p_V"]
        p_H_fix = sol_c["p_H"]
        r_H_fix = sol_c["r_H"]
        beta_fix = 1.0 + r_H_fix
        c_fix = p_V_fix @ econ_c.A_VH + econ_c.l_H
        Sigma_V_fn = lambda q: float((c_fix - econ_c.l_H) @ q)
        # Sigma_H_fn = (beta-1) c tilde_q
        n_h = econ_c.A_HH.shape[0]
        M_fix = np.eye(n_h) - beta_fix * econ_c.A_HH
        try:
            Minv_fix = np.linalg.inv(M_fix)
        except np.linalg.LinAlgError:
            Minv_fix = None

        # Tambem: derivada D, partial_beta_j (independem de q_H)
        # FIX: convencao do solver, partial_beta_j = -tilde_b/(c partial_beta tilde_b)
        if Minv_fix is not None:
            tilde_b_fix = Minv_fix @ b_H
            partial_beta_tilde_b_fix = Minv_fix @ (econ_c.A_HH @ tilde_b_fix)
            c_pb_tb = float(c_fix @ partial_beta_tilde_b_fix)
            partial_beta_j_fix = -tilde_b_fix / max(c_pb_tb, 1e-30)

        # q_V balanceado: q_V = (I - A_VV)^{-1} A_VH q_H (segundo bug fix do solver canonico)
        Mvv = np.eye(econ_c.A_VV.shape[0]) - econ_c.A_VV
        for t in ts:
            q_t = (1 - t) * q_H_orig + t * target
            try:
                q_V_t = np.linalg.solve(Mvv, econ_c.A_VH @ q_t)
            except np.linalg.LinAlgError:
                q_V_t = econ_c.q_V
            if (q_V_t < 0).any():
                # Skip if not feasible
                log(f"    t={t:.3f}: q_V infeasible (negative)")
                continue
            econ_t = Economy(
                A_VV=econ_c.A_VV, A_HH=econ_c.A_HH, A_VH=econ_c.A_VH,
                tilde_A_HV=econ_c.tilde_A_HV, tilde_l_V=econ_c.tilde_l_V,
                l_H=econ_c.l_H, b_min=econ_c.b_min, eta_compose=econ_c.eta_compose,
                alpha_H=econ_c.alpha_H, q_H=q_t, q_V=q_V_t,
                lambda_V=econ_c.lambda_V,
            )
            sol_t = solve_full(econ_t, eta=contra_rec["eta_s"], eps=contra_rec["eps_s"],
                               pi_H=contra_rec["pi_H"])

            # ----- modo CONGELADO (independente do solver) -----
            if Minv_fix is not None:
                tilde_q_t = Minv_fix @ q_t
                Sigma_V_t = Sigma_V_fn(q_t)
                c_tilde_q_t = float(c_fix @ tilde_q_t)
                # FIX: convencao do solver Sigma_H = ((beta-1)/beta) c tilde_q
                Sigma_H_t = ((beta_fix - 1.0) / beta_fix) * c_tilde_q_t
                # partial Sigma_V/c_j = q_t_j
                # partial Sigma_H/c_j = ((beta-1)/beta) tilde_q_j + factor * partial_j_beta
                partial_beta_tilde_q_t = Minv_fix @ (econ_c.A_HH @ tilde_q_t)
                c_partial_beta_tq_t = float(c_fix @ partial_beta_tilde_q_t)
                direct_dSH_t = ((beta_fix - 1.0) / beta_fix) * tilde_q_t
                factor_t = ((1.0 / beta_fix**2) * c_tilde_q_t
                             + ((beta_fix - 1.0) / beta_fix) * c_partial_beta_tq_t)
                indirect_dSH_t = factor_t * partial_beta_j_fix
                dSH_dc_t = direct_dSH_t + indirect_dSH_t
                N_t = q_t * Sigma_H_t - Sigma_V_t * dSH_dc_t
                # eps_b
                kappa_b_t = float(q_t @ b_H) / max(float(b_H @ b_H), 1e-30)
                delta_b_t = q_t - kappa_b_t * b_H
                eps_b_t = float(np.linalg.norm(delta_b_t) / max(np.linalg.norm(b_H), 1e-30))
                gamma_t = float(tilde_q_t @ q_t) / max(float(q_t @ q_t), 1e-30)
                delta_e_t = tilde_q_t - gamma_t * q_t
                eps_e_t = float(np.linalg.norm(delta_e_t) / max(np.linalg.norm(tilde_q_t), 1e-30))
                wedge_t = np.outer(tilde_q_t, q_t) - np.outer(q_t, tilde_q_t)
                wedge_norm_t = float(np.linalg.norm(wedge_t, "fro") /
                                      max(np.linalg.norm(q_t) * np.linalg.norm(tilde_q_t), 1e-30))
                homo_rows.append({
                    "t": float(t),
                    "eps_b": eps_b_t, "eps_e": eps_e_t, "wedge_norm": wedge_norm_t,
                    "N_min": float(N_t.min()), "N_max": float(N_t.max()),
                    "all_N_pos": bool((N_t > 0).all()),
                    "Sigma_V": Sigma_V_t, "Sigma_H": Sigma_H_t,
                    "chi_t": Sigma_V_t / max(Sigma_V_t + Sigma_H_t, 1e-30),
                    "solver_ok": sol_t is not None,
                })
                log(f"    t={t:.3f}: eps_b={eps_b_t:.4f} eps_e={eps_e_t:.4f} "
                    f"wedge={wedge_norm_t:.4f} N_min={float(N_t.min()):.4f} "
                    f"all_N_pos={bool((N_t > 0).all())} solver_ok={sol_t is not None}")
            else:
                if sol_t is None:
                    log(f"    t={t:.3f}: solver fail e Minv_fix indisponivel")
                    continue
                Nres_t = compute_N_vector(econ_t, sol_t)
                if Nres_t is None:
                    continue
                homo_rows.append({
                    "t": float(t),
                    "eps_b": Nres_t["eps_b"],
                    "eps_e": Nres_t["eps_e"],
                    "wedge_norm": Nres_t["wedge_norm"],
                    "N_min": Nres_t["N_min"],
                    "N_max": Nres_t["N_max"],
                    "all_N_pos": Nres_t["all_N_pos"],
                    "chi_0_t": float(sol_t["chi"]),
                    "Sigma_V": Nres_t["Sigma_V"], "Sigma_H": Nres_t["Sigma_H"],
                })
                log(f"    t={t:.3f}: eps_b={Nres_t['eps_b']:.4f} N_min={Nres_t['N_min']:.4f} "
                    f"all_N_pos={Nres_t['all_N_pos']} chi_0={sol_t['chi']:.4f}")
        # Onde N_min cruza zero?
        if homo_rows:
            sign_changes = []
            for i in range(1, len(homo_rows)):
                if homo_rows[i - 1]["N_min"] * homo_rows[i]["N_min"] < 0:
                    sign_changes.append((homo_rows[i - 1]["t"], homo_rows[i]["t"]))
            if sign_changes:
                log(f"  cross zero entre t intervals: {sign_changes}")
                for t_lo, t_hi in sign_changes:
                    # Interpolar para encontrar t crítico
                    r_lo = next(r for r in homo_rows if r["t"] == t_lo)
                    r_hi = next(r for r in homo_rows if r["t"] == t_hi)
                    log(f"    interpolacao linear: eps_b critico ~ entre "
                        f"{r_lo['eps_b']:.4f} e {r_hi['eps_b']:.4f}")
            else:
                log("  N_min nao cruza zero ao longo da homotopia "
                    "(provavelmente nao chega ao contraexemplo a t=0; "
                    "ou contraexemplo ja foi 'corrigido' por solver de equilibrio)")

        # Salvar homotopia
        if homo_rows:
            with (out_dir / "03-frente-beta-homotopy.csv").open("w", newline="") as f:
                fields = list(homo_rows[0].keys())
                w = csv.DictWriter(f, fieldnames=fields)
                w.writeheader()
                for r in homo_rows:
                    w.writerow(r)

    # ---- 6) Plots ----
    log("\n[6] Plots...")
    make_plots(rows_in, rows_out, rows_contra, out_dir)
    log(f"  saved {out_dir / '03-frente-beta-proportionality.png'}")

    # ---- 7) Persiste ----
    log("\n[7] Persistindo CSV...")
    csv_path = out_dir / "03-frente-beta-proportionality.csv"
    if rows_in or rows_out:
        all_rows_csv = rows_in + rows_out
        keys = [k for k, v in all_rows_csv[0].items()
                if isinstance(v, (int, float, bool, str, np.integer, np.floating))]
        with csv_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for row in all_rows_csv:
                w.writerow({k: row.get(k) for k in keys})
        log(f"  saved {csv_path}")

    summary = {
        "n_in_K": len(rows_in),
        "n_out_K": len(rows_out),
        "all_N_pos_in_K": n_pos_in,
        "all_N_pos_out_K": n_pos_out,
        "all_N_pos_in_K_frac": n_pos_in / max(len(rows_in), 1),
        "all_N_pos_out_K_frac": n_pos_out / max(len(rows_out), 1),
        "median_eps_b_in_K": float(np.median([r["eps_b"] for r in rows_in])) if rows_in else None,
        "median_eps_e_in_K": float(np.median([r["eps_e"] for r in rows_in])) if rows_in else None,
        "median_wedge_norm_in_K": float(np.median([r["wedge_norm"] for r in rows_in])) if rows_in else None,
        "elapsed_s": time.time() - t0,
    }
    with (out_dir / "03-frente-beta-summary.json").open("w") as f:
        json.dump(summary, f, indent=2, default=str)

    with (out_dir / "03-frente-beta-run.log").open("w") as f:
        f.write("\n".join(log_lines))

    log(f"\nTotal elapsed: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
