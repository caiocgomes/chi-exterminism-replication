"""
15 — Frente (c) ROUND-2: responder critica de Critic 1.

Plano (advisor-aprovado):
  Etapa 0 (5 min):  Verificar que counterex C=2 ja falsifica C=0.5, 1.0
                    por monotonicidade de G_refined^(2) em C.
  Etapa 1 (15 min): Robustez sigma-sweep ({0.10, 0.15, 0.20, 0.30}) x N=50.
  Etapa 2 (20 min): Caracterizacao Canal B - 200 economias com rho(A_VV)
                    deliberadamente alto + low pi_H.
  Etapa 3 (30 min): Random walks adversariais a partir do counterex C2 verificado
                    em busca de Canal C/D (outras direcoes). Tres random walks
                    Gaussianos pequenos + 2 mini-CMA-ES de outras direcoes.
  Etapa 4 (10 min): Plot 2D do espaco (rho_VV, pi_H, max_share) com fronteira
                    de Canal B e flag de falsificacao.

Outputs:
  - 15-frente-c-round2.md  (reporte)
  - 15-counterex-channel-B-allC.json  (counterex C2 estendido para C=0.5, 1.0)
  - 15-channel-B-region.json (200 amostras, fracao falsifica por bin de rho_VV)
  - 15-randomwalk-results.json (random walks adversariais)
  - 15-channel-B-scatter.png (plot 2D rho_VV x pi_H, falsificacao)
"""
from __future__ import annotations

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
    Economy, Encoding, INIT_FUNCS, PENALTY,
    derive_seed, solve_full, viability_check,
)

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH


# =============================================================================
# Helpers (replicados de 11-frente-c-cmaes-adversarial.py para evitar import)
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


def evaluate_economy(econ: Economy, eta: float, eps: float, pi_H: float, C: float,
                     h: float = 1e-5) -> dict:
    """Evaluate K_composite + G_refined(C) + min G_2.
    Returns dict with diagnostics.
    """
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return {"valid": False, "reason": "solver_fail"}
    chi_0 = sol0["chi"]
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
    max_share_b_min = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    max_share_b_H_eq = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    falsified = bool(K_ok and Gref > 0 and min_G2 < 0)
    return {
        "valid": True, "K_ok": K_ok, "chi_0": float(chi_0),
        "chi_0_static": float(chi_0_static),
        "G_refined": float(Gref), "min_G2": float(min_G2),
        "rho_VV": rho_VV, "rho_HH": rho_HH,
        "max_share_b_min": max_share_b_min,
        "max_share_b_H_eq": max_share_b_H_eq,
        "falsified": falsified,
    }


# =============================================================================
# Etapa 0: Verifica counterex C=2 falsifica para C=0.5, 1.0 (monotonicidade)
# =============================================================================

def etapa0_verify_C_monotonicity(log) -> dict:
    log("\n" + "=" * 78)
    log("ETAPA 0: Verificar counterex C=2 falsifica C=0.5, 1.0 (monotonicidade)")
    log("=" * 78)
    with (HERE / "11-counterex-C2.0.json").open() as f:
        d = json.load(f)
    econ = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    eta = float(d["eta"]); eps = float(d["eps"]); pi_H = float(d["pi_H"])

    results = {}
    for C in [0.5, 1.0, 2.0]:
        ev = evaluate_economy(econ, eta, eps, pi_H, C)
        results[f"C={C}"] = ev
        log(f"  C={C}: K_ok={ev['K_ok']} G_refined={ev['G_refined']:+.4f} "
            f"min_G2={ev['min_G2']:+.4f} FALSIFIED={ev['falsified']}")

    # Save extended counterex
    out = dict(d)  # copy original
    out["multi_C_verification"] = results
    out["interpretation"] = (
        "G_refined^(2)(C) is monotonically decreasing in C (subtractive term grows). "
        "Same theta with positive G_refined at C=2.0 has even larger G_refined "
        "at C=0.5, 1.0. Since (K, G_refined>0, min_G2<0) is a property of the "
        "economy + (C); and economy alone determines K and min_G2 (independent "
        "of C), only G_refined depends on C — and it stays positive monotone-down."
    )
    save_path = HERE / "15-counterex-channel-B-allC.json"
    with save_path.open("w") as f:
        json.dump(out, f, indent=2)
    log(f"  Saved: {save_path.name}")
    return results


# =============================================================================
# Etapa 1: Robustez sigma-sweep (sigma in {0.10, 0.15, 0.20, 0.30})
# =============================================================================

def etapa1_sigma_sweep(log) -> dict:
    log("\n" + "=" * 78)
    log("ETAPA 1: Robustez sigma-sweep do counterex C=2")
    log("=" * 78)
    with (HERE / "11-counterex-C2.0.json").open() as f:
        d = json.load(f)
    econ_c = Economy(
        A_VV=np.array(d["A_VV"]), A_HH=np.array(d["A_HH"]),
        A_VH=np.array(d["A_VH"]), tilde_A_HV=np.array(d["tilde_A_HV"]),
        tilde_l_V=np.array(d["tilde_l_V"]), l_H=np.array(d["l_H"]),
        b_min=np.array(d["b_min"]), eta_compose=np.array(d["eta_compose"]),
        alpha_H=float(d["alpha_H"]), q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]), lambda_V=float(d["lambda_V"]),
    )
    eta_c = float(d["eta"]); eps_c = float(d["eps"]); pi_H_c = float(d["pi_H"])
    C = 2.0  # primary; check additional C below

    sigmas = [0.10, 0.15, 0.20, 0.30]
    N_per_sigma = 50
    base_seed = 20260430

    results_by_sigma = {}
    for s_idx, sigma in enumerate(sigmas):
        rng = np.random.default_rng(base_seed + s_idx)
        valid = []
        falsified = []
        K_ok = []
        for i in range(N_per_sigma):
            A_VV = econ_c.A_VV * np.exp(rng.normal(0, sigma, econ_c.A_VV.shape))
            A_HH = econ_c.A_HH * np.exp(rng.normal(0, sigma, econ_c.A_HH.shape))
            A_VH = econ_c.A_VH * np.exp(rng.normal(0, sigma, econ_c.A_VH.shape))
            tildeAHV = econ_c.tilde_A_HV * np.exp(rng.normal(0, sigma, econ_c.tilde_A_HV.shape))
            l_H = econ_c.l_H * np.exp(rng.normal(0, sigma, econ_c.l_H.shape))
            b_min = econ_c.b_min * np.exp(rng.normal(0, sigma, econ_c.b_min.shape))
            q_H = econ_c.q_H * np.exp(rng.normal(0, sigma, econ_c.q_H.shape))
            try:
                q_V = np.linalg.solve(np.eye(2) - A_VV, A_VH @ q_H)
            except Exception:
                continue
            if (q_V <= 0).any():
                continue
            econ_p = Economy(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tildeAHV,
                             tilde_l_V=econ_c.tilde_l_V, l_H=l_H, b_min=b_min,
                             eta_compose=econ_c.eta_compose, alpha_H=econ_c.alpha_H,
                             q_H=q_H, q_V=q_V, lambda_V=econ_c.lambda_V)
            ev = evaluate_economy(econ_p, eta_c, eps_c, pi_H_c, C)
            if not ev.get("valid"):
                continue
            valid.append(ev)
            if ev["K_ok"]:
                K_ok.append(ev)
            if ev["falsified"]:
                falsified.append(ev)
        n_valid = len(valid)
        n_K = len(K_ok)
        n_fals = len(falsified)
        frac_fals_valid = n_fals / max(n_valid, 1)
        frac_fals_K = n_fals / max(n_K, 1)
        # Distribution
        min_G2_vals = [v["min_G2"] for v in valid]
        med = float(np.median(min_G2_vals)) if min_G2_vals else float("nan")
        results_by_sigma[f"sigma={sigma}"] = {
            "N": N_per_sigma,
            "valid": n_valid,
            "K_ok": n_K,
            "falsified": n_fals,
            "frac_falsified_among_valid": frac_fals_valid,
            "frac_falsified_among_K_ok": frac_fals_K,
            "min_G2_median": med,
            "min_G2_min": float(min(min_G2_vals)) if min_G2_vals else float("nan"),
            "min_G2_max": float(max(min_G2_vals)) if min_G2_vals else float("nan"),
            "frac_negG2_among_valid": float(sum(1 for v in min_G2_vals if v < 0) / max(n_valid, 1)),
        }
        log(f"  sigma={sigma}: valid={n_valid}/{N_per_sigma} "
            f"K_ok={n_K}/{n_valid} falsified={n_fals}/{n_valid} "
            f"({frac_fals_valid*100:.1f}%) | min_G2 median={med:+.4f}")

    save_path = HERE / "15-sigma-sweep-results.json"
    with save_path.open("w") as f:
        json.dump({
            "counterex_source": "11-counterex-C2.0.json",
            "C": C,
            "sigmas": sigmas,
            "N_per_sigma": N_per_sigma,
            "results_by_sigma": results_by_sigma,
        }, f, indent=2)
    log(f"  Saved: {save_path.name}")
    return results_by_sigma


# =============================================================================
# Etapa 2: Channel B region characterization
# Sample 200 economies with rho(A_VV) in {0.85, 0.90, 0.93, 0.95} x low pi_H
# =============================================================================

def sample_economy_with_corner(encoding: Encoding, rng: np.random.Generator,
                               rho_VV_target: float, pi_H_max: float,
                               max_tries: int = 200) -> tuple[dict, dict] | None:
    """Reject-sample theta until (rho_VV close to target) and (pi_H <= pi_H_max).
    Returns (decoded, theta_info) on success.
    """
    # The encoding decodes theta -> rho_VV in [0.30, 0.95] via sigmoid.
    # We use rejection sampling but push the relevant theta-coords toward the target.
    # rho_VV_target is in offsets()['rho_VV']; pi_H is in offsets()['pi_H'].
    off = encoding.offsets()
    for tries in range(max_tries):
        theta = rng.normal(0, 1.5, encoding.dim)
        # Push rho_VV: rho_VV = 0.30 + 0.65 * sigmoid(theta[off['rho_VV']]).
        # For target 0.85, sigmoid = (0.85 - 0.30)/0.65 = 0.846 -> theta = logit = ~1.71
        # For target 0.95, sigmoid = (0.95 - 0.30)/0.65 = 1.0 -> infinity. Use 0.94 -> sigmoid=0.985 -> 4.16
        target_clip = min(rho_VV_target, 0.949)
        sig = (target_clip - 0.30) / 0.65
        sig = float(np.clip(sig, 1e-6, 1.0 - 1e-6))
        logit = float(np.log(sig / (1 - sig)))
        # Add small noise around the target logit
        theta[off['rho_VV']] = logit + rng.normal(0, 0.5)
        # Push pi_H toward low: pi_H = 0.02 + 0.96 * sigmoid(theta[off['pi_H']])
        # For pi_H_max=0.20: sigmoid = (0.20 - 0.02)/0.96 = 0.1875 -> theta = ~-1.47
        target_pi = pi_H_max * 0.5  # aim middle of the range [0.02, pi_H_max]
        sig_pi = (target_pi - 0.02) / 0.96
        sig_pi = float(np.clip(sig_pi, 1e-6, 1.0 - 1e-6))
        logit_pi = float(np.log(sig_pi / (1 - sig_pi)))
        theta[off['pi_H']] = logit_pi + rng.normal(0, 0.6)

        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta_s, eps_s, pi_H = decoded
        rho_VV_actual = float(np.max(np.abs(np.linalg.eigvals(econ.A_VV))).real)
        # Accept if reasonably close to target and pi_H low enough
        if abs(rho_VV_actual - rho_VV_target) > 0.04:
            continue
        if pi_H > pi_H_max:
            continue
        # Viability
        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            continue
        # max_share check (cheap)
        ms = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
        if ms > 0.85:
            continue
        return ({"econ": econ, "eta": eta_s, "eps": eps_s, "pi_H": pi_H,
                 "theta": theta, "rho_VV_actual": rho_VV_actual},
                {"tries": tries + 1})
    return None


def etapa2_channel_B_region(log) -> dict:
    log("\n" + "=" * 78)
    log("ETAPA 2: Caracterizacao do Canal B - 200 economias high rho(A_VV) + low pi_H")
    log("=" * 78)
    encoding = Encoding(n_V=2, n_H=2, scenario="C")
    rho_targets = [0.85, 0.90, 0.93, 0.95]
    pi_H_max = 0.20
    N_per_target = 50
    rng = np.random.default_rng(20260430)

    results = []
    by_rho = {}
    falsifiers_extras = []

    for rho_target in rho_targets:
        bin_results = []
        n_tried_total = 0
        n_sampled = 0
        for i in range(N_per_target):
            res = sample_economy_with_corner(encoding, rng, rho_target,
                                              pi_H_max, max_tries=400)
            if res is None:
                continue
            sample, info = res
            n_tried_total += info["tries"]
            n_sampled += 1
            # Evaluate at C=2.0 (most relevant; also record G_refined for C=0.5, 1.0)
            ev = evaluate_economy(sample["econ"], sample["eta"], sample["eps"],
                                  sample["pi_H"], C=2.0)
            if not ev.get("valid"):
                continue
            ev["rho_VV_target"] = rho_target
            ev["rho_VV_actual"] = sample["rho_VV_actual"]
            ev["pi_H"] = sample["pi_H"]
            # Recompute G_refined at C=0.5, 1.0 (without recomputing economy stuff)
            sol0 = solve_full(sample["econ"], eta=sample["eta"], eps=sample["eps"],
                               pi_H=sample["pi_H"])
            sol_static = solve_full(sample["econ"], eta=0, eps=0, pi_H=0)
            if sol0 is not None and sol_static is not None:
                b_H_eq = sol0["b_H"]
                ev["G_refined_C0.5"] = float(G_refined_from(
                    sample["econ"], b_H_eq, sol_static["chi"], sample["pi_H"], 0.5))
                ev["G_refined_C1.0"] = float(G_refined_from(
                    sample["econ"], b_H_eq, sol_static["chi"], sample["pi_H"], 1.0))
                ev["G_refined_C2.0"] = ev["G_refined"]
                # falsified at each C
                ev["falsified_C0.5"] = bool(ev["K_ok"] and ev["G_refined_C0.5"] > 0
                                              and ev["min_G2"] < 0)
                ev["falsified_C1.0"] = bool(ev["K_ok"] and ev["G_refined_C1.0"] > 0
                                              and ev["min_G2"] < 0)
                ev["falsified_C2.0"] = ev["falsified"]
            bin_results.append(ev)
            results.append(ev)
            if ev["falsified"] and rho_target == 0.85:
                # Save first falsifier at lower rho_VV as extra channel evidence
                if len(falsifiers_extras) < 3:
                    out = {
                        "C": 2.0, "scenario": "C", "n_V": 2, "n_H": 2,
                        "A_VV": sample["econ"].A_VV.tolist(),
                        "A_HH": sample["econ"].A_HH.tolist(),
                        "A_VH": sample["econ"].A_VH.tolist(),
                        "tilde_A_HV": sample["econ"].tilde_A_HV.tolist(),
                        "tilde_l_V": sample["econ"].tilde_l_V.tolist(),
                        "l_H": sample["econ"].l_H.tolist(),
                        "b_min": sample["econ"].b_min.tolist(),
                        "eta_compose": sample["econ"].eta_compose.tolist(),
                        "alpha_H": float(sample["econ"].alpha_H),
                        "q_H": sample["econ"].q_H.tolist(),
                        "q_V": sample["econ"].q_V.tolist(),
                        "lambda_V": float(sample["econ"].lambda_V),
                        "eta": float(sample["eta"]), "eps": float(sample["eps"]),
                        "pi_H": float(sample["pi_H"]),
                        "rho_VV": ev["rho_VV"],
                        "G_refined": ev["G_refined"], "min_G2": ev["min_G2"],
                        "K_ok": ev["K_ok"],
                    }
                    save_path = HERE / f"15-counterex-channel-B-rho{rho_target}-{i}.json"
                    with save_path.open("w") as f:
                        json.dump(out, f, indent=2)
                    falsifiers_extras.append(str(save_path.name))
                    log(f"  Saved extra falsifier: {save_path.name}")

        n_valid = len(bin_results)
        n_K = sum(1 for r in bin_results if r["K_ok"])
        n_fals = sum(1 for r in bin_results if r["falsified"])
        n_neg_G2 = sum(1 for r in bin_results if r["min_G2"] < 0)
        n_fals_C05 = sum(1 for r in bin_results if r.get("falsified_C0.5", False))
        n_fals_C10 = sum(1 for r in bin_results if r.get("falsified_C1.0", False))

        by_rho[f"rho_VV~{rho_target}"] = {
            "n_sampled": n_sampled,
            "n_tried_total": n_tried_total,
            "n_valid": n_valid,
            "n_K_ok": n_K,
            "n_falsified_C2": n_fals,
            "n_falsified_C0.5": n_fals_C05,
            "n_falsified_C1.0": n_fals_C10,
            "n_negG2": n_neg_G2,
            "frac_falsified_C2_of_K_ok": n_fals / max(n_K, 1),
            "frac_falsified_C2_of_valid": n_fals / max(n_valid, 1),
            "median_min_G2": float(np.median([r["min_G2"] for r in bin_results]))
                              if bin_results else float("nan"),
        }
        log(f"  rho_VV~{rho_target}: sampled={n_sampled}/{N_per_target} "
            f"valid={n_valid} K_ok={n_K} falsified(C=2)={n_fals} "
            f"({n_fals/max(n_K,1)*100:.1f}% of K_ok)")

    save_path = HERE / "15-channel-B-region.json"
    with save_path.open("w") as f:
        json.dump({
            "rho_targets": rho_targets,
            "pi_H_max": pi_H_max,
            "N_per_target": N_per_target,
            "by_rho_target": by_rho,
            "falsifiers_extras": falsifiers_extras,
            "all_results": results,
        }, f, indent=2)
    log(f"  Saved: {save_path.name}")
    return {"by_rho": by_rho, "all_results": results}


# =============================================================================
# Etapa 3: Random walks adversariais a partir de C2 counterex
# =============================================================================

def etapa3_random_walks(log) -> dict:
    log("\n" + "=" * 78)
    log("ETAPA 3: Random walks adversariais a partir do counterex C=2.0")
    log("=" * 78)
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

    # Three random walks with different step distributions.
    # Goal: drift away from base counterex while staying in K + G_refined > 0.
    walks = []

    def perturb_econ(econ_curr, sigma, rng_local, only=None):
        """Multiplicative log-normal perturbation. only: optional list of attr names."""
        attrs = only or ["A_VV", "A_HH", "A_VH", "tilde_A_HV", "l_H", "b_min", "q_H"]
        new = {}
        for attr in attrs:
            v = getattr(econ_curr, attr)
            new[attr] = v * np.exp(rng_local.normal(0, sigma, v.shape))
        # Solve q_V from A_VV, A_VH, q_H consistency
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

    walk_configs = [
        # (label, sigma_step, n_steps, only_attrs (subset of perturbed))
        ("walk_full_sigma0.05", 0.05, 60, None),
        ("walk_full_sigma0.10", 0.10, 60, None),
        ("walk_VH_only_sigma0.10", 0.10, 60, ["A_VH"]),  # Probe only A_VH direction
        ("walk_HH_only_sigma0.10", 0.10, 60, ["A_HH"]),  # Probe only H structure
        ("walk_lH_only_sigma0.10", 0.10, 60, ["l_H"]),  # Probe labor
    ]

    walk_results = {}
    new_falsifiers_saved = []
    for w_idx, (label, sigma_step, n_steps, only) in enumerate(walk_configs):
        rng = np.random.default_rng(20260430 + 100 + w_idx)
        path = []
        curr_econ = base_econ
        log(f"\n  Walk {label}: sigma_step={sigma_step}, n_steps={n_steps}, only={only}")
        for step in range(n_steps):
            cand = perturb_econ(curr_econ, sigma_step, rng, only=only)
            if cand is None:
                continue
            ev = evaluate_economy(cand, eta, eps, pi_H, C)
            if not ev.get("valid"):
                continue
            # Accept if still in K_composite AND G_refined > 0 (regardless of min_G2).
            # Goal: walk in falsification region.
            if ev["K_ok"] and ev["G_refined"] > 0:
                curr_econ = cand
                path.append({
                    "step": step, "rho_VV": ev["rho_VV"], "rho_HH": ev["rho_HH"],
                    "G_refined": ev["G_refined"], "min_G2": ev["min_G2"],
                    "max_share_b_H_eq": ev["max_share_b_H_eq"],
                    "falsified": ev["falsified"],
                })
        n_accepted = len(path)
        n_falsifying = sum(1 for p in path if p["falsified"])
        # Check if we found a falsifier with significantly different structure
        # (e.g., rho_VV different from base 0.945)
        if path:
            rho_vv_range = (min(p["rho_VV"] for p in path), max(p["rho_VV"] for p in path))
            min_G2_range = (min(p["min_G2"] for p in path), max(p["min_G2"] for p in path))
        else:
            rho_vv_range = (None, None); min_G2_range = (None, None)
        walk_results[label] = {
            "sigma_step": sigma_step,
            "n_steps": n_steps,
            "only": only,
            "n_accepted": n_accepted,
            "n_falsifying": n_falsifying,
            "rho_VV_range": list(rho_vv_range),
            "min_G2_range": list(min_G2_range),
            "path_last_5": path[-5:] if path else [],
        }
        log(f"    accepted={n_accepted}/{n_steps} falsifying={n_falsifying}")
        log(f"    rho_VV in walk: {rho_vv_range}")
        log(f"    min_G2 in walk: {min_G2_range}")
        # If walk found notably different falsifier (e.g., low rho_VV), save it
        for p in path:
            if p["falsified"] and p["rho_VV"] < 0.85:
                # Low-rho_VV verified falsifier (NOT a structurally new channel —
                # walks stay close to C2 base, so this is Channel B at lower rho_VV)
                log(f"    *** Channel B extension (low rho_VV): rho_VV={p['rho_VV']:.3f}, "
                    f"min_G2={p['min_G2']:+.4f}")
                # We don't have the econ object here; flag via path
                new_falsifiers_saved.append({
                    "walk": label, "step": p["step"],
                    "rho_VV": p["rho_VV"], "min_G2": p["min_G2"],
                })

    save_path = HERE / "15-randomwalk-results.json"
    with save_path.open("w") as f:
        json.dump({
            "base_counterex": "11-counterex-C2.0.json",
            "C": C,
            "walks": walk_results,
            "new_falsifiers_lowrho_signals": new_falsifiers_saved,
        }, f, indent=2)
    log(f"\n  Saved: {save_path.name}")
    return walk_results


# =============================================================================
# Etapa 4: Plot 2D (rho_VV, pi_H, max_share) -> falsificacao
# =============================================================================

def etapa4_plot_channel_B(log, region_data) -> None:
    log("\n" + "=" * 78)
    log("ETAPA 4: Plot 2D do Canal B")
    log("=" * 78)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        log("  matplotlib not available; skip")
        return

    all_results = region_data.get("all_results", [])
    if not all_results:
        log("  No data; skip")
        return

    rho_VVs = [r["rho_VV"] for r in all_results]
    pi_Hs = [r["pi_H"] for r in all_results]
    max_shares = [r["max_share_b_H_eq"] for r in all_results]
    min_G2s = [r["min_G2"] for r in all_results]
    falsified = [r["falsified"] for r in all_results]
    K_ok = [r["K_ok"] for r in all_results]

    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    # 2D scatter (rho_VV, pi_H) colored by falsification
    ax0 = axes[0]
    falsified_arr = np.array(falsified, dtype=bool)
    K_ok_arr = np.array(K_ok, dtype=bool)
    rho_VVs_arr = np.array(rho_VVs)
    pi_Hs_arr = np.array(pi_Hs)
    # Three categories: outside K, inside K not-fals, inside K + fals
    out_K = ~K_ok_arr
    in_K_no_fals = K_ok_arr & ~falsified_arr
    in_K_fals = K_ok_arr & falsified_arr
    if out_K.any():
        ax0.scatter(rho_VVs_arr[out_K], pi_Hs_arr[out_K], c="lightgray",
                    s=15, alpha=0.5, label=f"out K ({out_K.sum()})")
    if in_K_no_fals.any():
        ax0.scatter(rho_VVs_arr[in_K_no_fals], pi_Hs_arr[in_K_no_fals], c="green",
                    s=22, alpha=0.7, label=f"in K, not fals ({in_K_no_fals.sum()})")
    if in_K_fals.any():
        ax0.scatter(rho_VVs_arr[in_K_fals], pi_Hs_arr[in_K_fals], c="red",
                    s=35, marker="X", label=f"in K + FALSIFIES ({in_K_fals.sum()})")
    # Annotate base counterex
    ax0.scatter([0.945], [0.031], c="black", s=120, marker="*",
                label="Counterex C2 (base)")
    ax0.set_xlabel(r"$\rho(A_{VV})$")
    ax0.set_ylabel(r"$\pi_H$")
    ax0.set_title("Channel B region: 200 economies high $\\rho_{VV}$, low $\\pi_H$")
    ax0.legend(loc="upper left", fontsize=9)
    ax0.grid(alpha=0.3)

    # min_G2 vs rho_VV (colored by max_share_b_H_eq)
    ax1 = axes[1]
    max_shares_arr = np.array(max_shares)
    min_G2_arr = np.array(min_G2s)
    valid_for_plot = K_ok_arr  # only plot in-K
    sc = ax1.scatter(rho_VVs_arr[valid_for_plot], min_G2_arr[valid_for_plot],
                     c=max_shares_arr[valid_for_plot], cmap="viridis",
                     s=30, alpha=0.8)
    ax1.axhline(0, color="red", linestyle="--", alpha=0.6, label="$G_2 = 0$")
    ax1.scatter([0.945], [-0.025], c="black", s=120, marker="*",
                label="Counterex C2")
    ax1.set_xlabel(r"$\rho(A_{VV})$")
    ax1.set_ylabel(r"$\min_{(k,j)} G_2$")
    ax1.set_title(r"$\min G_2$ vs $\rho_{VV}$ (color = max_share($b_H^{eq}$))")
    ax1.legend(fontsize=9, loc="upper right")
    ax1.grid(alpha=0.3)
    plt.colorbar(sc, ax=ax1, label="max_share($b_H^{eq}$)")
    plt.tight_layout()
    save_path = HERE / "15-channel-B-scatter.png"
    fig.savefig(save_path, dpi=110)
    plt.close(fig)
    log(f"  Saved: {save_path.name}")


# =============================================================================
# Main
# =============================================================================

def main():
    t0 = time.time()
    log_lines = []
    def log(s):
        print(s, flush=True)
        log_lines.append(s)

    log("Frente (c) Round-2 — kicked off")
    log(f"Start: {time.strftime('%Y-%m-%d %H:%M:%S')}")

    e0 = etapa0_verify_C_monotonicity(log)
    e1 = etapa1_sigma_sweep(log)
    e2 = etapa2_channel_B_region(log)
    e3 = etapa3_random_walks(log)
    etapa4_plot_channel_B(log, e2)

    elapsed = time.time() - t0
    log(f"\n=== TOTAL ELAPSED: {elapsed:.1f}s ===")

    # Aggregate summary
    summary = {
        "elapsed_s": elapsed,
        "etapa0_multi_C": e0,
        "etapa1_sigma_sweep": e1,
        "etapa2_channel_B_region": e2["by_rho"],
        "etapa3_walks": e3,
    }
    save_path = HERE / "15-frente-c-round2-summary.json"
    with save_path.open("w") as f:
        # all_results in etapa2 might be heavy; keep summary version
        json.dump({
            "elapsed_s": elapsed,
            "etapa0_multi_C": {k: {kk: vv for kk, vv in v.items() if kk != "G_2_matrix"}
                                for k, v in e0.items()},
            "etapa1_sigma_sweep": e1,
            "etapa2_channel_B_region": e2["by_rho"],
            "etapa3_walks": e3,
        }, f, indent=2)
    log(f"\nSummary saved: {save_path.name}")

    log_path = HERE / "15-frente-c-round2.log"
    with log_path.open("w") as f:
        f.write("\n".join(log_lines))
    log(f"Log saved: {log_path.name}")


if __name__ == "__main__":
    main()
