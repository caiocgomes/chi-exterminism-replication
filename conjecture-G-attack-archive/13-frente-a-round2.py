"""
13 — Frente (a) Round-2: resposta à crítica de Critic 1.

Round-1 declarou TEOREMA via Neumann ($\\kappa = 1$), recomendou substituir
$(1 - \\max_h)$ por $\\min_h b_h$ no denominador. Critic 1 julgou:
  (i) $\\kappa = 1$ é tautologia disfarçada — não fecha gap, apenas reloca.
  (ii) Reescrita $\\min_h b_h$ é relabeling — vai a zero igual a $(1 - \\max_h)$
       no regime adversarial.
  (iii) $c_1 = 0.126/0.50 \\approx 0.25$ depende de feature do encoder
        ($\\sum b \\approx 0.5$).
  (iv) H4: $G_{refined}^{(2)}$ pode estar mal-formulada — falta termo
       $\\varepsilon \\mathcal{S}_V$ explícito.

Frente (c) achou FALSIFIER em Canal B: $\\rho(A_{VV}) = 0.945$, low $\\pi_H$,
near-imprimitive $A_{VV}$. Counterex C2.0 está DENTRO de $K_{composite}$.

OBSERVAÇÃO DECISIVA (feita pelo advisor):
- Counterex C2.0 tem $n_H = 2$ com $b_{\\min} = (0.372, 0.128)$, $\\sum b = 0.5$.
- Em $n_H = 2$, $\\min_h b_h = (1 - \\max\\text{-share}) \\cdot \\sum b = 0.256 \\cdot 0.5 = 0.128$.
- Os dois denominadores **coincidem** em $n_H = 2$. Logo, em Canal B, a
  reformulação $\\min_h b_h$ vs $(1 - \\max_h)$ é vácua.
- Frente (a) só pode ser informativa em Canal B se separar slice estático
  ($\\varepsilon = \\eta = 0$) do operacional. Isso isola o efeito Sraffa-V
  ($\\rho(A_{VV}) \\to 1$) que é onde Canal B vive.

TESTES:
 (T1) C2.0 estático ($\\varepsilon = \\eta = 0$): $G_2^{static}$ positivo? Razão
      $G_2^{static} / (\\min_h b_h \\cdot \\chi_0)$ estável em ball $\\sigma=0.05$?
      Se SIM → Frente (a) sobrevive como bound de slice estático apenas;
      Canal B é evidência empírica forte de H4 (precisa $\\varepsilon \\mathcal{S}_V$
      explícito no operacional).
      Se NÃO → Frente (a) cai estruturalmente.
 (T2) Escala-livre: $G_2^{static}$ é homogêneo em $b_H$? Aplicar $b \\to \\alpha b$
      para $\\alpha \\in \\{0.5, 1, 2, 5\\}$ e medir homogeneidade. Identificar
      quantidade dimensão-livre E escala-livre.
 (T3) $n_H \\geq 3, 5$ com sample agressivo: ratio $\\min_h b_h / (1 - \\max_h)$
      é estrutural ou artefato do encoder?
 (T4) Teste H4: refatoração de $G_{refined}^{(2)}$ adicionando termo
      $\\varepsilon \\mathcal{S}_V$. No counterex C2.0, esse termo "absorve"
      a quebra?

VEREDICTO esperado: honestidade total — Frente (a) original era half-true.
Ou pivota como bound estático apenas, ou cai. Memo final reflete o que sobrevive.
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

# Reuse beta2 helpers
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
compute_G1_analytical = _beta2.compute_G1_analytical

OUT_LOG = HERE / "13-frente-a-round2.log"
OUT_JSON = HERE / "13-frente-a-round2-summary.json"
OUT_CSV = HERE / "13-frente-a-round2-detail.csv"

LOG_FH = open(OUT_LOG, "w")


def log(msg: str) -> None:
    print(msg)
    LOG_FH.write(msg + "\n")
    LOG_FH.flush()


COUNTEREX_JSON = HERE / "11-counterex-C2.0.json"


def load_counterex_C2() -> tuple[Economy, dict]:
    with COUNTEREX_JSON.open() as f:
        d = json.load(f)
    econ = Economy(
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
    return econ, d


# ============================================================================
# G_2 computation (FD over A_VH[k,j])
# ============================================================================


def perturb_AVH_solve(
    econ: Economy, k: int, j: int, delta: float,
    eta: float, eps: float, pi_H: float,
    freeze_basket: bool = False, freeze_pV: bool = False,
) -> dict | None:
    """Mirror de 08; perturba A_VH[k,j] e re-resolve."""
    A_VH_p = econ.A_VH.copy()
    A_VH_p[k, j] += delta
    nV = econ.A_VV.shape[0]
    try:
        q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
    except np.linalg.LinAlgError:
        return None
    if (q_V_p <= 0).any():
        return None
    econ_p = Economy(
        A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
        tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
        l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
        alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p, lambda_V=econ.lambda_V,
    )
    eta_use = 0.0 if freeze_pV else eta
    eps_use = 0.0 if freeze_pV else eps
    pi_use = 0.0 if freeze_basket else pi_H
    return solve_full(econ_p, eta=eta_use, eps=eps_use, pi_H=pi_use)


def compute_G2_static(econ: Economy, k: int, j: int, h: float = 1e-5) -> float:
    """G_2_static = dchi/dA_VH[k,j] em (eta=0, eps=0, pi_H=0)."""
    sp = perturb_AVH_solve(econ, k, j, +h, 0.0, 0.0, 0.0, True, True)
    sm = perturb_AVH_solve(econ, k, j, -h, 0.0, 0.0, 0.0, True, True)
    if sp is None or sm is None:
        return float("nan")
    return (sp["chi"] - sm["chi"]) / (2 * h)


def compute_G2_full(econ: Economy, k: int, j: int, eta: float, eps: float,
                    pi_H: float, h: float = 1e-5) -> float:
    sp = perturb_AVH_solve(econ, k, j, +h, eta, eps, pi_H, False, False)
    sm = perturb_AVH_solve(econ, k, j, -h, eta, eps, pi_H, False, False)
    if sp is None or sm is None:
        return float("nan")
    return (sp["chi"] - sm["chi"]) / (2 * h)


def compute_chi0_static(econ: Economy) -> float:
    sol = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol is None:
        return float("nan")
    return sol["chi"]


# ============================================================================
# T1: C2.0 estático — Frente (a) sobrevive como bound de slice estático?
# ============================================================================


def test_T1_static_on_C2(econ: Economy, d: dict) -> dict:
    """Compara G_2^static vs G_2^full no counterex C2.0.

    Pergunta: o ratio G_2_static / (min_h b_H * chi_0_static) é positivo
    e estável? Se SIM, Frente (a) vive no estático; Canal B é evidência de
    que algo no operacional (eps * S_V) é o canal de quebra.
    """
    log("=" * 60)
    log("T1: counterex C2.0 — estático vs operacional")
    log("=" * 60)

    n_V, n_H = econ.A_VV.shape[0], econ.A_HH.shape[0]
    b_H = econ.b_min  # estático: b_H = b_min
    min_b = float(b_H.min())
    max_share = float(b_H.max() / b_H.sum())
    one_minus_max = 1 - max_share
    sum_b = float(b_H.sum())

    log(f"  n_V={n_V}, n_H={n_H}")
    log(f"  b_min = {b_H.tolist()}")
    log(f"  sum(b) = {sum_b:.4f}")
    log(f"  min_h b_h = {min_b:.4f}")
    log(f"  1 - max_share = {one_minus_max:.4f}")
    log(f"  ratio min_b / (1-max_share) = {min_b / one_minus_max:.4f}")
    log(f"  IMPORTANTE: em n_H=2, min_b = (1-max_share)*sum_b SEMPRE."
        " Aqui: {:.4f} = {:.4f} * {:.4f} = {:.4f}".format(
            min_b, one_minus_max, sum_b, one_minus_max * sum_b))

    chi0_static = compute_chi0_static(econ)
    log(f"  chi_0^static = {chi0_static:.4f}")
    log(f"  chi_0^full (record) = {d.get('reverify', {}).get('K_ok', '?')} "
        f"-- chi do paper full = {d.get('reverify', {}).get('K_ok', '?')}")

    # G_2 by entry
    eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])
    log(f"  Operational: eta={eta}, eps={eps:.4f}, pi_H={pi_H:.4f}")

    rows = []
    for k in range(n_V):
        for j in range(n_H):
            g2_static = compute_G2_static(econ, k, j, h=1e-5)
            g2_full = compute_G2_full(econ, k, j, eta, eps, pi_H, h=1e-5)
            # ratios:
            denom_oneminusmax = one_minus_max * chi0_static
            denom_minb = min_b * chi0_static
            ratio_static_omx = g2_static / denom_oneminusmax if denom_oneminusmax > 0 else float("nan")
            ratio_static_minb = g2_static / denom_minb if denom_minb > 0 else float("nan")
            ratio_full_omx = g2_full / denom_oneminusmax if denom_oneminusmax > 0 else float("nan")
            ratio_full_minb = g2_full / denom_minb if denom_minb > 0 else float("nan")

            # G_2_static ~ p_V[k] G_1 expected analytically.
            # Sign-test: G_2_static > 0?
            log(f"  (k={k},j={j}): G_2_static = {g2_static:.5f}, "
                f"G_2_full = {g2_full:.5f}; "
                f"ratio_static/(min_b chi0) = {ratio_static_minb:.4f}, "
                f"ratio_full/(min_b chi0) = {ratio_full_minb:.4f}")
            rows.append({
                "k": k, "j": j,
                "g2_static": g2_static, "g2_full": g2_full,
                "ratio_static_minb": ratio_static_minb,
                "ratio_static_omx": ratio_static_omx,
                "ratio_full_minb": ratio_full_minb,
                "ratio_full_omx": ratio_full_omx,
            })

    # Frente (a) statement honesto:
    g2_static_min = min(r["g2_static"] for r in rows if math.isfinite(r["g2_static"]))
    g2_full_min = min(r["g2_full"] for r in rows if math.isfinite(r["g2_full"]))

    log(f"\n  g2_static_min = {g2_static_min:.5f} (entries do contraex)")
    log(f"  g2_full_min   = {g2_full_min:.5f} (entries do contraex)")

    static_alive = g2_static_min > 0
    if static_alive:
        log("  ==> Static G_2 POSITIVO em todas as entries do counterex.")
        log("  ==> Frente (a) statement de slice estático sobrevive.")
        log("  ==> Canal B falha por causa do componente operational"
            " (eps * S_V), não do passo estático.")
    else:
        log("  ==> Static G_2 NEGATIVO em alguma entry.")
        log("  ==> Frente (a) static-slice statement CAI no counterex.")

    return {
        "n_V": n_V, "n_H": n_H,
        "min_b": min_b, "max_share": max_share, "one_minus_max": one_minus_max,
        "sum_b": sum_b,
        "chi0_static": chi0_static,
        "denominators_coincide_at_nH2": math.isclose(min_b, one_minus_max * sum_b, rel_tol=1e-9),
        "rows": rows,
        "g2_static_min": g2_static_min,
        "g2_full_min": g2_full_min,
        "static_alive": static_alive,
    }


# ============================================================================
# T2: ball Gaussiana sigma=0.05 ao redor do counterex — ratio estático estável?
# ============================================================================


def test_T2_ball_around_C2(econ: Economy, d: dict, n_pert: int = 30,
                            sigma: float = 0.05, seed: int = 13031) -> dict:
    """Aplica perturbações Gaussianas multiplicativas (mesmo protocolo de
    Frente 11) ao counterex e mede G_2^static + ratios.
    """
    log("=" * 60)
    log(f"T2: ball Gaussiana sigma={sigma}, n={n_pert} ao redor de C2.0")
    log("=" * 60)
    rng = np.random.default_rng(seed)

    rows = []
    n_valid_static = 0
    n_static_pos = 0
    for t in range(n_pert):
        # Multiplicative perturbation on (A_VV, A_HH, A_VH, tilde_A_HV,
        # tilde_l_V, l_H, b_min, eta_compose, alpha_H)
        def pert(x):
            return x * (1.0 + sigma * rng.standard_normal(np.shape(x)))
        try:
            A_VV_p = pert(econ.A_VV); A_HH_p = pert(econ.A_HH)
            A_VH_p = pert(econ.A_VH); tilde_A_HV_p = pert(econ.tilde_A_HV)
            tilde_l_V_p = pert(econ.tilde_l_V); l_H_p = pert(econ.l_H)
            b_min_p = pert(econ.b_min); eta_compose_p = pert(econ.eta_compose)
            alpha_H_p = float(econ.alpha_H * (1.0 + sigma * rng.standard_normal()))
            # clip to non-negative
            for arr in [A_VV_p, A_HH_p, A_VH_p, tilde_A_HV_p, tilde_l_V_p,
                         l_H_p, b_min_p, eta_compose_p]:
                np.clip(arr, 1e-9, None, out=arr)
            alpha_H_p = max(alpha_H_p, 1e-9)
            # q_V from input-output identity
            nV = A_VV_p.shape[0]
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - A_VV_p, A_VH_p @ econ.q_H)
            except np.linalg.LinAlgError:
                continue
            if (q_V_p <= 0).any() or not np.all(np.isfinite(q_V_p)):
                continue
            econ_p = Economy(
                A_VV=A_VV_p, A_HH=A_HH_p, A_VH=A_VH_p,
                tilde_A_HV=tilde_A_HV_p, tilde_l_V=tilde_l_V_p,
                l_H=l_H_p, b_min=b_min_p, eta_compose=eta_compose_p,
                alpha_H=alpha_H_p, q_H=econ.q_H, q_V=q_V_p,
                lambda_V=econ.lambda_V,
            )
        except Exception:
            continue

        # Static slice: chi_0 + G_2_static for each (k,j)
        chi0_s = compute_chi0_static(econ_p)
        if not math.isfinite(chi0_s):
            continue

        b = econ_p.b_min
        if b.min() <= 0 or b.sum() <= 0:
            continue
        min_b = float(b.min())
        max_share = float(b.max() / b.sum())
        one_minus_max = 1 - max_share
        sum_b = float(b.sum())

        n_V, n_H = A_VV_p.shape[0], A_HH_p.shape[0]
        g2s_min = float("inf")
        g2s_all = []
        for k in range(n_V):
            for j in range(n_H):
                g = compute_G2_static(econ_p, k, j, h=1e-5)
                if math.isfinite(g):
                    g2s_all.append(g)
                    g2s_min = min(g2s_min, g)
        if not g2s_all:
            continue
        n_valid_static += 1
        if g2s_min > 0:
            n_static_pos += 1

        # Operational
        eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])
        g2f_min = float("inf")
        for k in range(n_V):
            for j in range(n_H):
                g = compute_G2_full(econ_p, k, j, eta, eps, pi_H, h=1e-5)
                if math.isfinite(g):
                    g2f_min = min(g2f_min, g)

        # Compute c1' candidate ratios:
        denom_minb = min_b * chi0_s
        denom_omx = one_minus_max * chi0_s
        ratio_minb = g2s_min / denom_minb if denom_minb > 0 else float("nan")
        ratio_omx = g2s_min / denom_omx if denom_omx > 0 else float("nan")

        rows.append({
            "trial": t,
            "min_b": min_b, "one_minus_max": one_minus_max, "sum_b": sum_b,
            "chi0_static": chi0_s,
            "g2s_min": g2s_min,
            "g2f_min": g2f_min if math.isfinite(g2f_min) else None,
            "ratio_static_minb": ratio_minb,
            "ratio_static_omx": ratio_omx,
            "static_pos": int(g2s_min > 0),
            "operational_pos": int(g2f_min > 0) if math.isfinite(g2f_min) else None,
        })

    log(f"  Validas: {n_valid_static}/{n_pert}")
    log(f"  Static-positive: {n_static_pos}/{n_valid_static}")
    if rows:
        ratios = [r["ratio_static_minb"] for r in rows
                   if math.isfinite(r.get("ratio_static_minb", float("nan")))]
        if ratios:
            ratios = np.array(ratios)
            log(f"  ratio_static / (min_b chi0): "
                f"min={ratios.min():.4f}, q25={np.percentile(ratios, 25):.4f}, "
                f"med={np.median(ratios):.4f}, q75={np.percentile(ratios, 75):.4f}, "
                f"max={ratios.max():.4f}")

    return {
        "n_pert": n_pert, "sigma": sigma,
        "n_valid_static": n_valid_static, "n_static_pos": n_static_pos,
        "rows": rows,
    }


# ============================================================================
# T3: Escala — G_2_static é homogêneo em b_H?
# ============================================================================


def test_T3_scale_invariance(econ: Economy) -> dict:
    """Aplica b_H -> alpha * b_H para alpha in {0.5, 1, 2, 5} e mede
    homogeneidade de G_2_static.

    Hipótese: G_2_static é invariante de escala em b_H (porque chi é razão).
    Se sim, c_1 = G_2 / (b_min * chi_0) escala como 1/alpha — não é invariante,
    é covariante. Identificar quantidade dimensão-livre E escala-livre.
    """
    log("=" * 60)
    log("T3: escalabilidade — b_H -> alpha * b_H")
    log("=" * 60)

    n_V, n_H = econ.A_VV.shape[0], econ.A_HH.shape[0]
    rows = []
    for alpha in [0.25, 0.5, 1.0, 2.0, 5.0]:
        b_scaled = alpha * econ.b_min
        # check feasibility (encoder may demand b_min sum < 1 etc.)
        econ_s = Economy(
            A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=econ.A_VH,
            tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
            l_H=econ.l_H, b_min=b_scaled, eta_compose=econ.eta_compose,
            alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=econ.q_V,
            lambda_V=econ.lambda_V,
        )
        chi0_s = compute_chi0_static(econ_s)
        if not math.isfinite(chi0_s):
            log(f"  alpha={alpha}: chi0 inválido")
            continue
        g2s_all = []
        for k in range(n_V):
            for j in range(n_H):
                g = compute_G2_static(econ_s, k, j, h=1e-5)
                if math.isfinite(g):
                    g2s_all.append(g)
        if not g2s_all:
            continue
        g2s_min = min(g2s_all)
        min_b = float(b_scaled.min())
        log(f"  alpha={alpha}: chi0={chi0_s:.4f}, g2s_min={g2s_min:.5f}, "
            f"min_b={min_b:.4f}, ratio = {g2s_min / (min_b * chi0_s):.4f}")
        rows.append({
            "alpha": alpha, "chi0": chi0_s, "g2s_min": g2s_min,
            "min_b": min_b,
            "ratio_g2_min_b_chi0": g2s_min / (min_b * chi0_s)
                                    if min_b * chi0_s > 0 else float("nan"),
            "ratio_g2_chi0": g2s_min / chi0_s if chi0_s > 0 else float("nan"),
            "g2_min_b_invariant": g2s_min / min_b if min_b > 0 else float("nan"),
        })

    # Empirical homogeneity test: g2s_min / min_b seria invariante se G_2 ~ b
    # (linear in b_H via Sraffa term); g2s_min / chi_0 seria invariante se G_2
    # depende só de quantidades intensivas (shares).
    if len(rows) >= 2:
        g2s_per_b = [r["g2_min_b_invariant"] for r in rows
                      if math.isfinite(r.get("g2_min_b_invariant", float("nan")))]
        g2s_per_chi = [r["ratio_g2_chi0"] for r in rows
                        if math.isfinite(r.get("ratio_g2_chi0", float("nan")))]
        if g2s_per_b and len(g2s_per_b) > 1:
            cv_per_b = np.std(g2s_per_b) / max(np.mean(np.abs(g2s_per_b)), 1e-12)
            log(f"\n  CV(g2/min_b)  = {cv_per_b:.4f} (zero=>linear em b)")
        if g2s_per_chi and len(g2s_per_chi) > 1:
            cv_per_chi = np.std(g2s_per_chi) / max(np.mean(np.abs(g2s_per_chi)), 1e-12)
            log(f"  CV(g2/chi_0)  = {cv_per_chi:.4f} (zero=>shares-only)")

    return {"rows": rows}


# ============================================================================
# T4: n_H >= 3 sample agressivo
# ============================================================================


def test_T4_higher_dim(n_target_3: int = 200, n_target_5: int = 200,
                        seed: int = 13042) -> dict:
    """Amostra economias K_composite n_H=3 e n_H=5 e mede ratio
    min_b / (1 - max_share). Confirma se ratio -> 0 é estrutural ou artefato
    do encoder em alta dim.
    """
    log("=" * 60)
    log(f"T4: n_H = 3, 5 com n_target = {n_target_3}, {n_target_5}")
    log("=" * 60)

    out = {}
    for n_H, n_target in [(3, n_target_3), (5, n_target_5)]:
        log(f"  Amostrando n_H={n_H}, target={n_target}...")
        try:
            records = sample_robust_economies(
                n_target=n_target, scenario="C", n_V=2, n_H=n_H,
                base_seed=seed,
            )
        except Exception as e:
            log(f"    erro: {e}")
            records = []
        log(f"    obtidas {len(records)} economias")

        rows = []
        for r in records:
            econ = r["econ"]
            try:
                sol = solve_full(econ, eta=r["eta_s"], eps=r["eps_s"],
                                  pi_H=r["pi_H"])
            except Exception:
                continue
            if sol is None:
                continue
            b_op = sol["b_H"]
            b_min_op = b_op.min()
            sum_b_op = b_op.sum()
            if b_min_op <= 0 or sum_b_op <= 0:
                continue
            max_share_op = b_op.max() / sum_b_op
            ratio_op = b_min_op / max(1 - max_share_op, 1e-12)

            # Static
            b_st = econ.b_min
            sum_b_st = b_st.sum()
            min_b_st = b_st.min()
            max_share_st = b_st.max() / sum_b_st if sum_b_st > 0 else 1.0
            ratio_st = min_b_st / max(1 - max_share_st, 1e-12)

            rows.append({
                "n_H": n_H,
                "min_b_static": float(min_b_st),
                "max_share_static": float(max_share_st),
                "sum_b_static": float(sum_b_st),
                "ratio_static": float(ratio_st),
                "min_b_op": float(b_min_op),
                "max_share_op": float(max_share_op),
                "sum_b_op": float(sum_b_op),
                "ratio_op": float(ratio_op),
            })

        if rows:
            ratios_st = np.array([r["ratio_static"] for r in rows])
            ratios_op = np.array([r["ratio_op"] for r in rows])
            sums_st = np.array([r["sum_b_static"] for r in rows])
            mins_st = np.array([r["min_b_static"] for r in rows])

            log(f"    ratio_static (min_b/(1-max_share)):")
            log(f"      min={ratios_st.min():.4f}, "
                f"q05={np.percentile(ratios_st, 5):.4f}, "
                f"q25={np.percentile(ratios_st, 25):.4f}, "
                f"med={np.median(ratios_st):.4f}, "
                f"q75={np.percentile(ratios_st, 75):.4f}, "
                f"max={ratios_st.max():.4f}")
            log(f"    sum(b)_static: med={np.median(sums_st):.4f}, "
                f"max-min={sums_st.max()-sums_st.min():.4f}")
            log(f"    min_b_static: med={np.median(mins_st):.4f}, "
                f"min={mins_st.min():.5f}")
            log(f"    ratio_op (operational basket): "
                f"med={np.median(ratios_op):.4f}, min={ratios_op.min():.4f}")

            out[f"n_H_{n_H}"] = {
                "n_economies": len(rows),
                "ratio_static_min": float(ratios_st.min()),
                "ratio_static_q05": float(np.percentile(ratios_st, 5)),
                "ratio_static_med": float(np.median(ratios_st)),
                "ratio_static_max": float(ratios_st.max()),
                "min_b_static_min": float(mins_st.min()),
                "min_b_static_med": float(np.median(mins_st)),
                "sum_b_static_med": float(np.median(sums_st)),
                "rows_sample": rows[:30],  # limit
            }
        else:
            out[f"n_H_{n_H}"] = {"n_economies": 0}

    return out


# ============================================================================
# T5 (H4): refatoração G_refined^(2),new = ... - C2 eps S_V align max_h
# ============================================================================


def test_T5_H4_eps_SV_term(econ: Economy, d: dict) -> dict:
    """Testa H4: G_refined^(2) precisa termo eps * S_V * align * max_h
    para absorver o canal B. No counterex, esse termo é grande.
    """
    log("=" * 60)
    log("T5 (H4): termo eps * S_V * align * max_h vale a pena?")
    log("=" * 60)

    sol_op = solve_full(econ, eta=float(d["eta"]), eps=float(d["eps"]),
                        pi_H=float(d["pi_H"]))
    if sol_op is None:
        log("  solve_full operacional falhou")
        return {"ok": False}

    Sigma_V = float(sol_op["Sigma_V"])
    Sigma_H = float(sol_op["Sigma_H"])
    chi_op = float(sol_op["chi"])
    eps = float(d["eps"])
    pi_H = float(d["pi_H"])

    # Sraffa-V norm: ||(I - (1+r_V) A_VV)^{-1}||_op
    n_V = econ.A_VV.shape[0]
    r_V = float(sol_op["r_V"])
    try:
        S_V_mat = np.linalg.inv(np.eye(n_V) - (1 + r_V) * econ.A_VV)
        S_V_op_norm = float(np.linalg.norm(S_V_mat, ord=2))
    except Exception:
        S_V_op_norm = float("nan")

    rho_AVV = float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real)

    # b_H operational and align
    b_op = sol_op["b_H"]
    max_share = float(b_op.max() / b_op.sum())
    one_minus_max = 1 - max_share

    # alignment cos(b_H, A_VH^T 1)
    direction = econ.A_VH.sum(axis=0)
    align = float(np.dot(b_op, direction) /
                   (np.linalg.norm(b_op) * np.linalg.norm(direction) + 1e-12))

    chi0_static = compute_chi0_static(econ)

    G_refined_orig = (1 - max_share) * chi0_static - 2.0 * align * pi_H * max_share

    # Candidate H4: subtract eps * S_V * align * max_h * scale
    # scale should bring it to comparable magnitude
    extra_term = eps * S_V_op_norm * align * max_share
    G_refined_h4 = G_refined_orig - extra_term

    log(f"  C2.0 operational: Sigma_V={Sigma_V:.4f}, Sigma_H={Sigma_H:.4f}, chi={chi_op:.4f}")
    log(f"  rho(A_VV) = {rho_AVV:.4f}")
    log(f"  ||(I-(1+r_V)A_VV)^-1||_op = {S_V_op_norm:.4f}")
    log(f"  one_minus_max = {one_minus_max:.4f}, align = {align:.4f}")
    log(f"  pi_H = {pi_H:.4f}, eps = {eps:.4f}")
    log(f"  G_refined^(2)(C=2) original (recomputed) = {G_refined_orig:.4f}")
    log(f"    [recorded in JSON: {d.get('G_refined', 'nan'):.4f}]")
    log(f"  Extra term eps * S_V * align * max_h = {extra_term:.4f}")
    log(f"  G_refined^(2),new candidate = {G_refined_h4:.4f}")

    # In counterex C2.0, G_refined original is +0.146, but G_2_full is negative
    # at j=1. If extra_term > 0.146 ==> H4 candidate also negativo at C2.0
    # ==> antecedente passa a falhar ==> implicação fica vacuamente verdadeira no contraex.
    h4_works = G_refined_h4 < 0
    log(f"  ==> H4 com termo eps*S_V*align*max_h faz antecedente NEGATIVO no contraex? {h4_works}")

    return {
        "ok": True,
        "G_refined_orig": G_refined_orig,
        "G_refined_h4": G_refined_h4,
        "extra_term": extra_term,
        "rho_AVV": rho_AVV,
        "S_V_op_norm": S_V_op_norm,
        "h4_kills_antecedent_at_counterex": bool(h4_works),
        "Sigma_V": Sigma_V, "Sigma_H": Sigma_H, "chi_op": chi_op,
    }


# ============================================================================
# Main
# ============================================================================


def main():
    t0 = time.time()
    summary = {"started_at": time.strftime("%Y-%m-%d %H:%M:%S")}

    log("=== Frente (a) Round-2 ===")
    log("Goal: respond Critic 1 — does Frente (a) survive Canal B?")

    econ, d = load_counterex_C2()

    # T1
    summary["T1"] = test_T1_static_on_C2(econ, d)
    log("")

    # T2
    summary["T2"] = test_T2_ball_around_C2(econ, d, n_pert=30, sigma=0.05)
    log("")

    # T3
    summary["T3"] = test_T3_scale_invariance(econ)
    log("")

    # T4
    summary["T4"] = test_T4_higher_dim(n_target_3=200, n_target_5=200)
    log("")

    # T5
    summary["T5"] = test_T5_H4_eps_SV_term(econ, d)
    log("")

    summary["elapsed_seconds"] = time.time() - t0
    log(f"\n=== Total time: {summary['elapsed_seconds']:.1f}s ===")

    # Save summary (json-serializable conversion)
    def _conv(obj):
        if isinstance(obj, dict):
            return {k: _conv(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_conv(x) for x in obj]
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, (np.floating, np.integer)):
            return obj.item()
        if isinstance(obj, float):
            return None if math.isnan(obj) else obj
        return obj

    with OUT_JSON.open("w") as f:
        json.dump(_conv(summary), f, indent=2)
    log(f"Summary -> {OUT_JSON}")

    # CSV with T1 + T2 ratios
    rows_csv = []
    for r in summary["T1"]["rows"]:
        rows_csv.append({"test": "T1", **r})
    for r in summary["T2"]["rows"]:
        rows_csv.append({"test": "T2", **r})
    if rows_csv:
        keys = sorted({k for r in rows_csv for k in r.keys()})
        with OUT_CSV.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys)
            w.writeheader()
            for r in rows_csv:
                w.writerow({k: r.get(k, "") for k in keys})
        log(f"Detail CSV -> {OUT_CSV}")


if __name__ == "__main__":
    main()
