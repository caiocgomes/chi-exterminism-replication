"""
19 — Frente Obstaculo 3: refazer walks Frente (c) round-2 com r_V por step.

Critic 2 (16-critic2.md §4) apontou: 15-randomwalk-results.json NAO armazena
r_V ao longo dos walks. Isso impede o calculo direto do composto
(1+r_V)*rho(A_VV) nos falsifiers verificados, criando ambiguidade entre dois
cenarios que mudam o veredicto sobre a clausula composta de Frente (b):

  (i) r_V preservado por perturbacao multiplicativa pequena (sigma=0.05):
      r_V ~ 0.02 (counterex base), composto ~ 0.814 no walk em rho_VV=0.798
      -> abaixo do threshold rho_compose* = 0.85 proposto.
  (ii) r_V flutua para ~0.13 sob perturbacao: composto ~ 0.92 -> dentro do
      threshold.

Este script resolve a ambiguidade empiricamente. Re-roda exatamente os 5 walks
de Frente (c) round-2 (mesmo design, mesmas seeds) e armazena por step:
  - r_V, r_H (do solver no equilibrio)
  - rho(A_VV), rho(A_HH)
  - composto = (1+r_V) * rho(A_VV)
  - S_V_operator = ||(I - (1+r_V) A_VV)^{-1}||_2 (operator-2-norm exata)
  - S_V_spectral = 1/(1 - composto) (cota espectral inferior)
  - G_refined, min_G2, max_share_b_H_eq, K_ok, falsified

Decisao explicita do design (advisor flagged ambiguity):
- Task brief mencionou "low_pi_H, low_alphaH, low_basket_concentration, low_lH,
  low_AVH" como rotulos para walks. Isto entra em conflito com "mesmo design
  de Frente (c) round-2" (que tem walks: full_0.05, full_0.10, VH_only,
  HH_only, lH_only).
- Adoto literal "mesmo design" porque os falsifiers verificados (rho_VV=0.798
  step 11 walk_full_sigma0.05) que Critic 2 cita vivem nesses walks. So eles
  resolvem o gap material.

Notes adicionais (advisor):
- step count 50 (task brief) vs 60 (original round-2). Uso 50 (literal task).
- log retry count per walk para detectar se walk morre cedo em regiao
  problematica.
- gravar tambem step "0" = base C2 counterex como ancora.

Outputs:
  - 19-obs3-walks-with-rV.csv (table per step + rV + composto)
  - 19-obs3-rV-walks-summary.json (aggregated stats per walk)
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
ADV = ROOT / "adversarial-search"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(HERE))

from adversarial_search import (  # noqa: E402
    Economy, solve_full, viability_check,
)

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH


# =============================================================================
# Helpers (replicados de 15-frente-c-round2.py)
# =============================================================================

def is_K_composite(econ: Economy, chi_0: float) -> bool:
    max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    return max_share <= 0.85 and chi_0 >= 0.40


def G_refined_from(econ: Economy, b_H_eq: np.ndarray, chi_0_static: float,
                   pi_H: float, C: float) -> float:
    al_info = align_bH_AVH(b_H_eq, econ.A_VH)
    al = abs(al_info["cos_dep"])
    max_share = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    return (1.0 - max_share) * chi_0_static - C * al * pi_H * max_share


def compute_min_G2(econ: Economy, eta: float, eps: float, pi_H: float,
                   h: float = 1e-5) -> tuple[float | None, np.ndarray | None]:
    """min over (k,j) of G_2 via central FD."""
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    G2 = np.full((nV, nH), float("nan"))
    for k in range(nV):
        for j in range(nH):
            A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
            A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
                q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
            except np.linalg.LinAlgError:
                return None, None
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                return None, None
            econ_p = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
                             tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                             l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                             alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_p,
                             lambda_V=econ.lambda_V)
            econ_m = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_m,
                             tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V,
                             l_H=econ.l_H, b_min=econ.b_min, eta_compose=econ.eta_compose,
                             alpha_H=econ.alpha_H, q_H=econ.q_H, q_V=q_V_m,
                             lambda_V=econ.lambda_V)
            sp = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
            sm = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
            if sp is None or sm is None:
                return None, None
            G2[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    return float(G2.min()), G2


def compute_S_V(A_VV: np.ndarray, r_V: float) -> tuple[float, float, float]:
    """Compute composite (1+r_V)*rho(A_VV), operator-2-norm of (I-(1+r_V)A_VV)^{-1},
    and spectral bound 1/(1-composto)."""
    n = A_VV.shape[0]
    rho_VV = float(np.max(np.abs(np.linalg.eigvals(A_VV))).real)
    composto = (1.0 + r_V) * rho_VV
    M = np.eye(n) - (1.0 + r_V) * A_VV
    try:
        Minv = np.linalg.inv(M)
        S_V_op = float(np.linalg.norm(Minv, ord=2))
    except np.linalg.LinAlgError:
        S_V_op = float("nan")
    if composto < 1.0:
        S_V_spec = 1.0 / (1.0 - composto)
    else:
        S_V_spec = float("inf")
    return composto, S_V_op, S_V_spec


def evaluate_economy_with_rV(econ: Economy, eta: float, eps: float, pi_H: float,
                              C: float, h: float = 1e-5) -> dict:
    """Evaluate K_composite + G_refined(C) + min G_2 + r_V + composite + S_V."""
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return {"valid": False, "reason": "solver_fail"}
    chi_0 = sol0["chi"]
    r_V = float(sol0["r_V"])
    r_H = float(sol0["r_H"])
    sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None:
        return {"valid": False, "reason": "static_fail"}
    chi_0_static = sol_static["chi"]
    b_H_eq = sol0["b_H"]
    K_ok = is_K_composite(econ, chi_0)
    Gref = G_refined_from(econ, b_H_eq, chi_0_static, pi_H, C)
    min_G2, _ = compute_min_G2(econ, eta, eps, pi_H, h=h)
    if min_G2 is None:
        return {"valid": False, "reason": "G2_fail"}
    rho_VV = float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real)
    rho_HH = float(np.max(np.abs(np.linalg.eigvals(econ.A_HH))).real)
    composto, S_V_op, S_V_spec = compute_S_V(econ.A_VV, r_V)
    max_share_b_min = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    max_share_b_H_eq = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    falsified = bool(K_ok and Gref > 0 and min_G2 < 0)
    return {
        "valid": True, "K_ok": K_ok,
        "chi_0": float(chi_0), "chi_0_static": float(chi_0_static),
        "G_refined": float(Gref), "min_G2": float(min_G2),
        "rho_VV": rho_VV, "rho_HH": rho_HH,
        "r_V": r_V, "r_H": r_H,
        "composto": float(composto),
        "S_V_operator": float(S_V_op), "S_V_spectral": float(S_V_spec),
        "max_share_b_min": max_share_b_min,
        "max_share_b_H_eq": max_share_b_H_eq,
        "falsified": falsified,
    }


# =============================================================================
# Walk engine
# =============================================================================

def perturb_econ(econ_curr: Economy, sigma: float, rng_local: np.random.Generator,
                 only=None) -> Economy | None:
    """Multiplicative log-normal perturbation. only: optional list of attr names."""
    attrs = only or ["A_VV", "A_HH", "A_VH", "tilde_A_HV", "l_H", "b_min", "q_H"]
    new = {}
    for attr in attrs:
        v = getattr(econ_curr, attr)
        new[attr] = v * np.exp(rng_local.normal(0, sigma, v.shape))
    AVV = new.get("A_VV", econ_curr.A_VV)
    AVH = new.get("A_VH", econ_curr.A_VH)
    qH = new.get("q_H", econ_curr.q_H)
    try:
        qV = np.linalg.solve(np.eye(2) - AVV, AVH @ qH)
    except Exception:
        return None
    if (qV <= 0).any():
        return None
    return Economy(
        A_VV=AVV, A_HH=new.get("A_HH", econ_curr.A_HH),
        A_VH=AVH, tilde_A_HV=new.get("tilde_A_HV", econ_curr.tilde_A_HV),
        tilde_l_V=econ_curr.tilde_l_V,
        l_H=new.get("l_H", econ_curr.l_H),
        b_min=new.get("b_min", econ_curr.b_min),
        eta_compose=econ_curr.eta_compose,
        alpha_H=econ_curr.alpha_H, q_H=qH, q_V=qV,
        lambda_V=econ_curr.lambda_V,
    )


def run_walks(base_econ: Economy, eta: float, eps: float, pi_H: float, C: float,
              walk_configs: list, log) -> tuple[list[dict], dict]:
    """Run walks. Returns (rows for csv, walk-aggregated stats)."""
    all_rows = []
    walk_stats = {}

    # Anchor: evaluate base C2 once and use it as step 0 for each walk
    log("\n  [Anchor] Evaluating base C2 counterex...")
    ev_base = evaluate_economy_with_rV(base_econ, eta, eps, pi_H, C)
    if ev_base.get("valid"):
        log(f"    base: r_V={ev_base['r_V']:+.4f}  rho_VV={ev_base['rho_VV']:.4f} "
            f"composto={ev_base['composto']:.4f}  S_V_op={ev_base['S_V_operator']:.3f} "
            f"S_V_spec={ev_base['S_V_spectral']:.3f}  "
            f"G_ref={ev_base['G_refined']:+.4f}  min_G2={ev_base['min_G2']:+.4f} "
            f"falsified={ev_base['falsified']}")
    else:
        log(f"    base: invalid! reason={ev_base.get('reason')}")

    for w_idx, cfg in enumerate(walk_configs):
        label = cfg["label"]
        sigma_step = cfg["sigma_step"]
        n_steps = cfg["n_steps"]
        only = cfg.get("only")
        seed = cfg["seed"]

        rng = np.random.default_rng(seed)
        curr_econ = base_econ
        path = []
        n_solver_fail = 0
        n_rejected = 0
        log(f"\n  Walk {label}: sigma_step={sigma_step}, n_steps={n_steps}, "
            f"only={only}, seed={seed}")

        # step 0 is base
        if ev_base.get("valid"):
            row0 = {
                "walk_label": label, "step": 0,
                "rho_VV": ev_base["rho_VV"], "rho_HH": ev_base["rho_HH"],
                "r_V": ev_base["r_V"], "r_H": ev_base["r_H"],
                "composto": ev_base["composto"],
                "S_V_operator": ev_base["S_V_operator"],
                "S_V_spectral": ev_base["S_V_spectral"],
                "G_refined": ev_base["G_refined"], "min_G2": ev_base["min_G2"],
                "max_share_b_H_eq": ev_base["max_share_b_H_eq"],
                "K_ok": int(ev_base["K_ok"]),
                "falsified": int(ev_base["falsified"]),
                "is_anchor": 1,
            }
            all_rows.append(row0)
            path.append(row0)

        for step in range(1, n_steps + 1):
            cand = perturb_econ(curr_econ, sigma_step, rng, only=only)
            if cand is None:
                n_solver_fail += 1
                continue
            ev = evaluate_economy_with_rV(cand, eta, eps, pi_H, C)
            if not ev.get("valid"):
                n_solver_fail += 1
                continue
            # accept if K_ok AND G_refined > 0 (same rule as round-2)
            if ev["K_ok"] and ev["G_refined"] > 0:
                curr_econ = cand
                row = {
                    "walk_label": label, "step": step,
                    "rho_VV": ev["rho_VV"], "rho_HH": ev["rho_HH"],
                    "r_V": ev["r_V"], "r_H": ev["r_H"],
                    "composto": ev["composto"],
                    "S_V_operator": ev["S_V_operator"],
                    "S_V_spectral": ev["S_V_spectral"],
                    "G_refined": ev["G_refined"], "min_G2": ev["min_G2"],
                    "max_share_b_H_eq": ev["max_share_b_H_eq"],
                    "K_ok": int(ev["K_ok"]),
                    "falsified": int(ev["falsified"]),
                    "is_anchor": 0,
                }
                all_rows.append(row)
                path.append(row)
            else:
                n_rejected += 1

        # Aggregate stats per walk
        n_accepted = len(path) - 1  # excluding anchor
        falsifiers = [p for p in path if p["falsified"] == 1 and p["is_anchor"] == 0]
        composts = [p["composto"] for p in path if p["is_anchor"] == 0]
        comp_falsified = [p["composto"] for p in falsifiers]
        rV_falsified = [p["r_V"] for p in falsifiers]
        SV_op_falsified = [p["S_V_operator"] for p in falsifiers]
        SV_spec_falsified = [p["S_V_spectral"] for p in falsifiers]
        rho_falsified = [p["rho_VV"] for p in falsifiers]

        def safe_stats(arr):
            if not arr:
                return None
            return {
                "min": float(min(arr)), "median": float(np.median(arr)),
                "mean": float(np.mean(arr)), "max": float(max(arr)),
                "std": float(np.std(arr)),
            }

        walk_stats[label] = {
            "sigma_step": sigma_step,
            "n_steps_attempted": n_steps,
            "only": only,
            "n_accepted": n_accepted,
            "n_solver_fail": n_solver_fail,
            "n_rejected_K_or_Gref": n_rejected,
            "n_falsified": len(falsifiers),
            "composto_all": safe_stats(composts),
            "composto_falsified": safe_stats(comp_falsified),
            "r_V_falsified": safe_stats(rV_falsified),
            "S_V_operator_falsified": safe_stats(SV_op_falsified),
            "S_V_spectral_falsified": safe_stats(SV_spec_falsified),
            "rho_VV_falsified": safe_stats(rho_falsified),
            "frac_falsifier_composto_gt_0.85":
                (sum(1 for c in comp_falsified if c > 0.85)
                 / max(len(comp_falsified), 1)) if comp_falsified else None,
            "frac_falsifier_composto_gt_0.90":
                (sum(1 for c in comp_falsified if c > 0.90)
                 / max(len(comp_falsified), 1)) if comp_falsified else None,
            "frac_falsifier_composto_gt_0.95":
                (sum(1 for c in comp_falsified if c > 0.95)
                 / max(len(comp_falsified), 1)) if comp_falsified else None,
        }
        log(f"    accepted={n_accepted}/{n_steps} "
            f"solver_fail={n_solver_fail} rejected={n_rejected} "
            f"falsifiers={len(falsifiers)}")
        if comp_falsified:
            log(f"    composto over falsifiers: min={min(comp_falsified):.4f} "
                f"med={np.median(comp_falsified):.4f} max={max(comp_falsified):.4f}")
            log(f"    r_V over falsifiers:      min={min(rV_falsified):+.4f} "
                f"med={np.median(rV_falsified):+.4f} max={max(rV_falsified):+.4f}")
            log(f"    S_V_op over falsifiers:   min={min(SV_op_falsified):.3f} "
                f"med={np.median(SV_op_falsified):.3f} max={max(SV_op_falsified):.3f}")
            f85 = sum(1 for c in comp_falsified if c > 0.85)
            f90 = sum(1 for c in comp_falsified if c > 0.90)
            f95 = sum(1 for c in comp_falsified if c > 0.95)
            log(f"    falsifiers composto > 0.85: {f85}/{len(comp_falsified)}; "
                f"> 0.90: {f90}/{len(comp_falsified)}; > 0.95: {f95}/{len(comp_falsified)}")

    return all_rows, walk_stats


def main():
    t0 = time.time()
    log_lines = []
    def log(s):
        print(s, flush=True)
        log_lines.append(s)

    log("=" * 78)
    log("FRENTE OBSTACULO 3 — refazer walks Frente (c) round-2 com r_V por step")
    log(f"Start: {time.strftime('%Y-%m-%d %H:%M:%S')}")
    log("=" * 78)

    # Load base C2 counterex
    with (HERE / "11-counterex-C2.0.json").open() as f:
        d = json.load(f)
    base_econ = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])
    C = 2.0

    # Same seeds as round-2 (20260430 + 100 + w_idx) so trajectories are
    # reproducible and roughly comparable. n_steps=50 per task brief.
    walk_configs = [
        {"label": "walk_full_sigma0.05", "sigma_step": 0.05, "n_steps": 50,
         "only": None, "seed": 20260430 + 100 + 0},
        {"label": "walk_full_sigma0.10", "sigma_step": 0.10, "n_steps": 50,
         "only": None, "seed": 20260430 + 100 + 1},
        {"label": "walk_VH_only_sigma0.10", "sigma_step": 0.10, "n_steps": 50,
         "only": ["A_VH"], "seed": 20260430 + 100 + 2},
        {"label": "walk_HH_only_sigma0.10", "sigma_step": 0.10, "n_steps": 50,
         "only": ["A_HH"], "seed": 20260430 + 100 + 3},
        {"label": "walk_lH_only_sigma0.10", "sigma_step": 0.10, "n_steps": 50,
         "only": ["l_H"], "seed": 20260430 + 100 + 4},
    ]

    all_rows, walk_stats = run_walks(base_econ, eta, eps, pi_H, C,
                                       walk_configs, log)

    # Save CSV
    csv_path = HERE / "19-obs3-walks-with-rV.csv"
    fields = ["walk_label", "step", "is_anchor",
              "rho_VV", "rho_HH", "r_V", "r_H",
              "composto", "S_V_operator", "S_V_spectral",
              "G_refined", "min_G2", "max_share_b_H_eq",
              "K_ok", "falsified"]
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for row in all_rows:
            w.writerow({k: row[k] for k in fields})
    log(f"\n  Saved CSV: {csv_path.name} ({len(all_rows)} rows)")

    # Cross-walk summary: pool falsifiers across all walks for the headline
    pooled_fals = [r for r in all_rows if r["falsified"] == 1 and r["is_anchor"] == 0]
    pooled_comp = [r["composto"] for r in pooled_fals]
    pooled_rV = [r["r_V"] for r in pooled_fals]
    pooled_SVop = [r["S_V_operator"] for r in pooled_fals]
    pooled_SVspec = [r["S_V_spectral"] for r in pooled_fals]
    pooled_rhoVV = [r["rho_VV"] for r in pooled_fals]

    if pooled_comp:
        cross = {
            "n_falsifiers_total": len(pooled_fals),
            "composto_min": float(min(pooled_comp)),
            "composto_median": float(np.median(pooled_comp)),
            "composto_max": float(max(pooled_comp)),
            "r_V_min": float(min(pooled_rV)),
            "r_V_median": float(np.median(pooled_rV)),
            "r_V_max": float(max(pooled_rV)),
            "S_V_operator_min": float(min(pooled_SVop)),
            "S_V_operator_median": float(np.median(pooled_SVop)),
            "S_V_operator_max": float(max(pooled_SVop)),
            "S_V_spectral_min": float(min(pooled_SVspec)),
            "S_V_spectral_median": float(np.median(pooled_SVspec)),
            "S_V_spectral_max": float(max(pooled_SVspec)),
            "rho_VV_min": float(min(pooled_rhoVV)),
            "rho_VV_max": float(max(pooled_rhoVV)),
            "frac_composto_gt_0.85":
                float(sum(1 for c in pooled_comp if c > 0.85) / len(pooled_comp)),
            "frac_composto_gt_0.90":
                float(sum(1 for c in pooled_comp if c > 0.90) / len(pooled_comp)),
            "frac_composto_gt_0.95":
                float(sum(1 for c in pooled_comp if c > 0.95) / len(pooled_comp)),
        }
    else:
        cross = {"n_falsifiers_total": 0}

    elapsed = time.time() - t0
    summary = {
        "elapsed_s": elapsed,
        "C": C, "pi_H_base": pi_H, "eta_base": eta, "eps_base": eps,
        "n_walks": len(walk_configs),
        "n_steps_per_walk": 50,
        "walks": walk_stats,
        "pooled_across_walks": cross,
    }

    save_path = HERE / "19-obs3-rV-walks-summary.json"
    with save_path.open("w") as f:
        json.dump(summary, f, indent=2)
    log(f"\n  Saved summary: {save_path.name}")

    log("\n" + "=" * 78)
    log("CROSS-WALK HEADLINE")
    log("=" * 78)
    if pooled_comp:
        log(f"  N falsifiers verificados (pooled): {len(pooled_fals)}")
        log(f"  composto min/med/max: "
            f"{cross['composto_min']:.4f} / {cross['composto_median']:.4f} / "
            f"{cross['composto_max']:.4f}")
        log(f"  r_V over falsifiers: "
            f"{cross['r_V_min']:+.4f} / {cross['r_V_median']:+.4f} / "
            f"{cross['r_V_max']:+.4f}")
        log(f"  S_V_operator: {cross['S_V_operator_min']:.3f} / "
            f"{cross['S_V_operator_median']:.3f} / "
            f"{cross['S_V_operator_max']:.3f}")
        log(f"  S_V_spectral: {cross['S_V_spectral_min']:.3f} / "
            f"{cross['S_V_spectral_median']:.3f} / "
            f"{cross['S_V_spectral_max']:.3f}")
        log(f"  rho_VV range over falsifiers: "
            f"[{cross['rho_VV_min']:.4f}, {cross['rho_VV_max']:.4f}]")
        log(f"  frac falsifiers composto > 0.85: "
            f"{cross['frac_composto_gt_0.85']*100:.1f}%")
        log(f"  frac falsifiers composto > 0.90: "
            f"{cross['frac_composto_gt_0.90']*100:.1f}%")
        log(f"  frac falsifiers composto > 0.95: "
            f"{cross['frac_composto_gt_0.95']*100:.1f}%")
    else:
        log("  No falsifiers across walks!")

    log(f"\n  Elapsed: {elapsed:.1f}s")
    log_path = HERE / "19-obs3-rV-walks.log"
    with log_path.open("w") as f:
        f.write("\n".join(log_lines))
    log(f"  Log saved: {log_path.name}")


if __name__ == "__main__":
    main()
