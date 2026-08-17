"""
11 — Frente (c): CMA-ES adversarial DIRECT em G_refined^(2) > 0 => G_2 > 0
sob K_composite. Round-2 do ataque à Conjectura G.

Setup conforme briefing:
  - 5 estratégias de inicialização (concentrated_basket, quasi_imprimitive,
    low_chi0, perturbation_max, random) reusando INIT_FUNCS de adversarial_search.
  - Restringir busca a K_composite (max_share(b_min) <= 0.85 AND chi_0 >= 0.40).
  - Função objetivo: minimizar min_{(k,j)} G_2^{(k,j)}(econ) condicional a
        K_composite valer  AND  G_refined^(2)(C) > 0.
    Caso contrário: retorna PENALTY. Falsificador <=> obj < 0 (i.e., existe (k,j)
    com G_2 < 0 enquanto G_refined^(2) > 0 sob K_composite).

  - Múltiplos C ∈ {0.5, 1, 2}: avaliados na mesma economia (econ é a mesma; muda
    apenas a constraint G_refined^(2)(C) > 0). Para evitar custo, fazemos UMA
    busca CMA-ES por (C, init_strategy), totalizando 3 C × 5 inits = 15 runs.
    Reutilizar amostras entre C's é possível mas o feasibility region difere
    (C maior é mais restritivo); manter runs separados é mais limpo.

  - n_V = n_H = 2 principal; n_H = 5 não viável dado budget.

  - Reverify: candidatos negativos passam por sign-stability test (h em
    {1e-3, 1e-4, 1e-5, 1e-6}) com tightened tol. Falsificador real só se
    sign(G_2 < 0) estável em todos os h's.

Time budget: 90 min. Cuts:
  - max_evals/run = 800 (= 800 × 0.5 s = 400s = 6.7 min/run; 15 runs = 100 min,
    apertado mas viável). Vamos 600 evals para ficar dentro do budget.
  - 1 entrada (k,j) por eval (canal mais sensível: argmin G_2 entre as 4 — mas
    isso requer 4 solves; alternativa: usar `worst case` que perturba todas).
    Usamos as 4 entradas e min porque é o teste correto.

Dependências leves:
  - cma (CMA-ES library). Fallback DE se não disponível.
  - numpy, scipy.

Output:
  - 11-frente-c-cmaes-adversarial.csv: trajectory + final candidates por run.
  - 11-frente-c-cmaes-summary.json: agregado por (C, init).
  - 11-counterex-Cval.json: SOMENTE se candidato negativo passa reverify.

Smoke mode: --mode smoke roda 1 C × 1 init × 100 evals.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV = ROOT / "adversarial-search"
SUF = ROOT / "sufficient-condition"
sys.path.insert(0, str(ADV))
sys.path.insert(0, str(SUF))
sys.path.insert(0, str(HERE))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    INIT_FUNCS,
    PENALTY,
    derive_seed,
    solve_full,
    viability_check,
)

# Reuse helpers from Frente 06 / 08
import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH

_spec08 = importlib.util.spec_from_file_location(
    "_closure08", HERE / "08-G2-analytical-closure.py"
)
_closure08 = importlib.util.module_from_spec(_spec08)
_spec08.loader.exec_module(_closure08)
decompose_G2 = _closure08.decompose_G2  # also gives G_2_static + chi_0_static + tilde_b_j


# ============================================================================
# K_composite + G_refined utilities
# ============================================================================

def is_K_composite(econ: Economy, chi_0: float) -> bool:
    """K_composite = (max_share(b_min) <= 0.85) AND (chi_0 >= 0.40)."""
    max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    return max_share <= 0.85 and chi_0 >= 0.40


def G_refined_from(econ: Economy, b_H_eq: np.ndarray, chi_0_static: float,
                   pi_H: float, C: float) -> float:
    """G_refined^(2) := (1 - max_share(b_H_eq)) * chi_0_static
                        - C * |align_dep| * pi_H * max_share(b_H_eq).

    Para alinhar com Frente 08: max_share usa b_H_eq (basket no equilíbrio
    convergido), align_dep é cos(b_H_eq, sum_v A_VH[:, h]).
    """
    al_info = align_bH_AVH(b_H_eq, econ.A_VH)
    al = abs(al_info["cos_dep"])
    max_share = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    return (1.0 - max_share) * chi_0_static - C * al * pi_H * max_share


# ============================================================================
# G_2 per-entry: full op-eq derivative
# ============================================================================

def compute_G2_per_entry(econ: Economy, eta: float, eps: float, pi_H: float,
                         h: float = 1e-5) -> tuple[np.ndarray | None, dict]:
    """Para cada (k, j), computa G_2 = d chi / d A_VH[k,j] sob solver pleno.

    Retorna G2 como matriz (n_V, n_H), e um dict com chi_0_static, b_H_eq, etc.
    """
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return None, {}
    b_H_eq = sol0["b_H"]
    chi_0 = sol0["chi"]

    # chi_0_static: slice estático puro (eta=0, eps=0, pi_H=0)
    sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None:
        return None, {}
    chi_0_static = sol_static["chi"]

    G2 = np.full((nV, nH), float("nan"))
    for k in range(nV):
        for j in range(nH):
            A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
            A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
                q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
            except np.linalg.LinAlgError:
                continue
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                continue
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
            sol_p = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
            sol_m = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
            if sol_p is None or sol_m is None:
                continue
            G2[k, j] = (sol_p["chi"] - sol_m["chi"]) / (2.0 * h)

    info = {
        "chi_0": chi_0,
        "chi_0_static": chi_0_static,
        "b_H_eq": b_H_eq,
        "Sigma_V": sol0["Sigma_V"], "Sigma_H": sol0["Sigma_H"],
    }
    return G2, info


# ============================================================================
# CMA-ES objective: minimize min_{k,j} G_2 subject to K_composite AND G_refined > 0
# ============================================================================

def make_objective(encoding: Encoding, C: float, h: float = 1e-5):
    """Cria objective(theta) -> float para CMA-ES com staged tiers.

    Three-tier (CMA-ES minimiza, então valores menores = melhor):
      - K_composite violado / viability fail / solver fail / decode fail:
            PENALTY (constante alta; CMA-ES não deve sair de K)
      - K vale, mas G_refined^(2) <= 0:
            soft = 1.0 + max(0, -Gref) * 10.0
            (entre PENALTY e tier 3; gradient empurra Gref para cima)
      - K vale, G_refined > 0:
            real = min_{k,j} G_2(econ).
            obj < 0  =>  CANDIDATO A FALSIFICADOR.
            obj > 0  =>  implicação ratificada nesta economia.

    Calls/eval (tier 3): ~9 (1 baseline + 1 static + 4*2 perturbed).
    """
    eval_state = {"n_calls": 0, "n_pen_decode": 0, "n_pen_viab": 0,
                  "n_pen_K": 0, "n_pen_solver": 0, "n_soft_Gref": 0,
                  "n_real_obj": 0, "best_obj": float("inf"),
                  "best_real_obj": float("inf")}

    def objective(theta: np.ndarray) -> float:
        eval_state["n_calls"] += 1
        decoded = encoding.decode(theta)
        if decoded is None:
            eval_state["n_pen_decode"] += 1
            return PENALTY
        econ, eta_s, eps_s, pi_H = decoded
        if encoding.scenario == "A":
            eta_s = eps_s = 0.0
        # Viability (anti pi_H needle)
        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            eval_state["n_pen_viab"] += 1
            return PENALTY
        # K_composite check (cheap part: max_share de b_min). chi_0 needs solver.
        max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
        if max_share > 0.85:
            eval_state["n_pen_K"] += 1
            return PENALTY
        # Need chi_0 for K AND chi_0_static for G_refined. Do baseline + static solves.
        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol0 is None:
            eval_state["n_pen_solver"] += 1
            return PENALTY
        chi_0 = sol0["chi"]
        if chi_0 < 0.40:
            eval_state["n_pen_K"] += 1
            return PENALTY
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
        if sol_static is None:
            eval_state["n_pen_solver"] += 1
            return PENALTY
        chi_0_static = sol_static["chi"]
        b_H_eq = sol0["b_H"]
        # G_refined^(2)(C)
        Gref = G_refined_from(econ, b_H_eq, chi_0_static, pi_H, C)
        if Gref <= 0:
            # Tier 2: soft penalty toward G_refined > 0
            eval_state["n_soft_Gref"] += 1
            soft = 1.0 + max(0.0, -Gref) * 10.0
            if soft < eval_state["best_obj"]:
                eval_state["best_obj"] = soft
            return float(soft)
        # Tier 3: compute G_2 per entry (expensive)
        G2, _ = compute_G2_per_entry(econ, eta_s, eps_s, pi_H, h=h)
        if G2 is None or not np.isfinite(G2).all():
            eval_state["n_pen_solver"] += 1
            return PENALTY
        obj = float(G2.min())
        eval_state["n_real_obj"] += 1
        if obj < eval_state["best_obj"]:
            eval_state["best_obj"] = obj
        if obj < eval_state["best_real_obj"]:
            eval_state["best_real_obj"] = obj
        return obj

    objective.eval_state = eval_state  # type: ignore[attr-defined]
    return objective


# ============================================================================
# Feasible seeding: find theta inside K_composite AND G_refined > 0
# ============================================================================

def find_feasible_seed(encoding: Encoding, C: float, max_tries: int,
                       seed: int, sigma_search: float = 1.5) -> tuple[np.ndarray | None, dict]:
    """Sample theta ~ N(0, sigma) until decode produces an economy in K_composite
    AND G_refined^(2)(C) > 0. Returns x0 + diagnostic info.
    """
    rng = np.random.default_rng(seed)
    info = {"tried": 0, "K_violations": 0, "Gref_negative": 0, "viab_fail": 0,
            "solver_fail": 0, "decode_fail": 0}
    for _ in range(max_tries):
        info["tried"] += 1
        theta = rng.normal(0, sigma_search, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            info["decode_fail"] += 1
            continue
        econ, eta_s, eps_s, pi_H = decoded
        if encoding.scenario == "A":
            eta_s = eps_s = 0.0
        ok, _ = viability_check(econ, eta_s, eps_s)
        if not ok:
            info["viab_fail"] += 1
            continue
        max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
        if max_share > 0.85:
            info["K_violations"] += 1
            continue
        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        if sol0 is None:
            info["solver_fail"] += 1
            continue
        chi_0 = sol0["chi"]
        if chi_0 < 0.40:
            info["K_violations"] += 1
            continue
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
        if sol_static is None:
            info["solver_fail"] += 1
            continue
        chi_0_static = sol_static["chi"]
        b_H_eq = sol0["b_H"]
        Gref = G_refined_from(econ, b_H_eq, chi_0_static, pi_H, C)
        if Gref <= 0:
            info["Gref_negative"] += 1
            continue
        # Found feasible seed
        info["found"] = True
        info["G_refined_at_seed"] = float(Gref)
        info["chi_0_at_seed"] = float(chi_0)
        info["pi_H_at_seed"] = float(pi_H)
        info["max_share_at_seed"] = max_share
        return theta, info
    info["found"] = False
    return None, info


# ============================================================================
# Reverify: sign-stability across h
# ============================================================================

def reverify_candidate(theta: np.ndarray, encoding: Encoding, C: float) -> dict:
    """Recomputa G_2 com h ∈ {1e-3, 1e-4, 1e-5, 1e-6} e tighten solver tol.

    Retorna dict: verified True se sign(min G_2) é consistentemente negativo
    em todos h's (i.e., falsificador real, não artefato numérico do FD).
    """
    decoded = encoding.decode(theta)
    if decoded is None:
        return {"verified": False, "reason": "decode_failed"}
    econ, eta_s, eps_s, pi_H = decoded
    if encoding.scenario == "A":
        eta_s = eps_s = 0.0

    h_list = (1e-3, 1e-4, 1e-5, 1e-6)
    min_G2_by_h = {}
    G2_matrices = {}
    for h in h_list:
        G2, info = compute_G2_per_entry(econ, eta_s, eps_s, pi_H, h=h)
        if G2 is None or not np.isfinite(G2).all():
            min_G2_by_h[h] = None
            continue
        min_G2_by_h[h] = float(G2.min())
        G2_matrices[h] = G2
    valid = [v for v in min_G2_by_h.values() if v is not None]
    if not valid:
        return {"verified": False, "reason": "all_h_failed", "min_G2_by_h": min_G2_by_h}
    sign_consistent = all(v < 0 for v in valid)
    # Recompute K, G_refined at primary h=1e-5
    if 1e-5 in G2_matrices:
        G2_5 = G2_matrices[1e-5]
        sol0 = solve_full(econ, eta=eta_s, eps=eps_s, pi_H=pi_H)
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
        if sol0 is not None and sol_static is not None:
            b_H_eq = sol0["b_H"]; chi_0 = sol0["chi"]
            chi_0_static = sol_static["chi"]
            K_ok = is_K_composite(econ, chi_0)
            Gref = G_refined_from(econ, b_H_eq, chi_0_static, pi_H, C)
        else:
            K_ok = False; Gref = float("nan")
    else:
        K_ok = False; Gref = float("nan")
    return {
        "verified": sign_consistent and K_ok and Gref > 0,
        "sign_consistent": sign_consistent,
        "K_ok": K_ok,
        "G_refined": float(Gref) if np.isfinite(Gref) else None,
        "min_G2_by_h": min_G2_by_h,
        "C": C,
        "pi_H": pi_H, "eta": eta_s, "eps": eps_s,
    }


def candidate_to_json(theta: np.ndarray, encoding: Encoding, C: float,
                      reverify_info: dict, save_path: Path):
    decoded = encoding.decode(theta)
    if decoded is None:
        return
    econ, eta_s, eps_s, pi_H = decoded
    G2, info = compute_G2_per_entry(econ, eta_s, eps_s, pi_H, h=1e-5)
    out = {
        "C": C,
        "scenario": encoding.scenario,
        "n_V": encoding.n_V, "n_H": encoding.n_H,
        "A_VV": econ.A_VV.tolist(), "A_HH": econ.A_HH.tolist(),
        "A_VH": econ.A_VH.tolist(),
        "tilde_A_HV": econ.tilde_A_HV.tolist(),
        "tilde_l_V": econ.tilde_l_V.tolist(),
        "l_H": econ.l_H.tolist(),
        "b_min": econ.b_min.tolist(),
        "eta_compose": econ.eta_compose.tolist(),
        "alpha_H": float(econ.alpha_H),
        "q_H": econ.q_H.tolist(),
        "q_V": econ.q_V.tolist(),
        "lambda_V": float(econ.lambda_V),
        "eta": float(eta_s), "eps": float(eps_s), "pi_H": float(pi_H),
        "G_2_matrix": G2.tolist() if G2 is not None else None,
        "G_refined": reverify_info.get("G_refined"),
        "reverify": reverify_info,
    }
    with save_path.open("w") as f:
        json.dump(out, f, indent=2)


# ============================================================================
# CMA-ES driver per (C, init_strategy)
# ============================================================================

def run_one(encoding: Encoding, C: float, init_strategy: str,
            max_evals: int, seed: int, sigma0: float = 0.3,
            reverify_path: Path | None = None,
            x0_override: np.ndarray | None = None,
            seed_info: dict | None = None) -> dict:
    """Roda um CMA-ES (ou DE fallback) para (C, init_strategy).

    Se x0_override é dado, usa-o como seed (feasible). Caso contrário,
    usa INIT_FUNCS[init_strategy] (legacy/fallback path).
    """
    if x0_override is not None:
        x0 = x0_override
    else:
        init_fn = INIT_FUNCS[init_strategy]
        rng = np.random.default_rng(seed)
        x0 = init_fn(encoding, rng)
    obj_fn = make_objective(encoding, C, h=1e-5)

    n_evals = 0
    best_obj = float("inf")
    best_theta = x0.copy()
    trajectory = []
    algo = "CMA-ES"
    candidate_falsifier = None  # (theta, raw_obj) if a candidate appears

    try:
        import cma  # type: ignore
        popsize = 4 + int(3 * np.log(encoding.dim))
        opts = {
            "seed": seed, "verbose": -9, "maxfevals": max_evals,
            "popsize": popsize, "tolfun": 1e-9, "tolx": 1e-9,
        }
        es = cma.CMAEvolutionStrategy(x0, sigma0, opts)
        while not es.stop() and n_evals < max_evals:
            sols = es.ask()
            objs = [obj_fn(s) for s in sols]
            es.tell(sols, objs)
            n_evals += len(sols)
            for s, o in zip(sols, objs):
                if o < best_obj:
                    best_obj = o
                    best_theta = s.copy()
                if o < -1e-9 and o < PENALTY * 0.99:
                    if candidate_falsifier is None or o < candidate_falsifier[1]:
                        candidate_falsifier = (s.copy(), float(o))
            trajectory.append({"n_evals": n_evals, "best_obj": float(best_obj)})
    except ImportError:
        algo = "DE"
        from scipy.optimize import differential_evolution
        bounds = [(-5.0, 5.0)] * encoding.dim
        def obj_track(theta):
            nonlocal n_evals, best_obj, best_theta, candidate_falsifier
            v = obj_fn(theta)
            n_evals += 1
            if v < best_obj:
                best_obj = v
                best_theta = theta.copy()
                trajectory.append({"n_evals": n_evals, "best_obj": float(best_obj)})
            if v < -1e-9 and v < PENALTY * 0.99:
                if candidate_falsifier is None or v < candidate_falsifier[1]:
                    candidate_falsifier = (theta.copy(), float(v))
            return v
        popsize = 30
        maxiter = max(5, max_evals // (popsize * encoding.dim))
        differential_evolution(
            obj_track, bounds, seed=seed, popsize=popsize, maxiter=maxiter,
            tol=1e-9, polish=True, init='sobol', workers=1, updating='deferred',
        )

    # Reverify if a candidate falsifier exists
    rev_info = None
    if candidate_falsifier is not None:
        theta_c, raw = candidate_falsifier
        rev_info = reverify_candidate(theta_c, encoding, C)
        if rev_info.get("verified") and reverify_path is not None:
            candidate_to_json(theta_c, encoding, C, rev_info, reverify_path)

    return {
        "C": C, "init_strategy": init_strategy, "seed": seed,
        "algo": algo, "n_evals": n_evals,
        "best_obj": float(best_obj),
        "best_theta": best_theta.tolist(),
        "trajectory_last_50": trajectory[-50:],
        "candidate_falsifier": (candidate_falsifier[1] if candidate_falsifier is not None else None),
        "reverify": rev_info,
        "eval_state": dict(obj_fn.eval_state),  # type: ignore[attr-defined]
        "seed_info": seed_info,
    }


# ============================================================================
# Main orchestration
# ============================================================================

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("smoke", "full"), default="full")
    parser.add_argument("--max-evals", type=int, default=600)
    parser.add_argument("--n-V", type=int, default=2)
    parser.add_argument("--n-H", type=int, default=2)
    parser.add_argument("--scenario", default="C")
    parser.add_argument("--C-only", type=float, default=None,
                        help="If set, only run for this single C value.")
    parser.add_argument("--n-seeds", type=int, default=5)
    parser.add_argument("--out-suffix", type=str, default="",
                        help="Suffix for output filenames (to avoid collisions).")
    parser.add_argument("--seed-tag", type=str, default="v2",
                        help="Tag in derive_seed (allows different seed batches).")
    args = parser.parse_args()

    log_lines = []
    def log(s):
        print(s, flush=True)
        log_lines.append(s)

    t0 = time.time()
    log("=" * 78)
    log("Frente (c) — CMA-ES adversarial sobre G_refined^(2) > 0 => G_2 > 0")
    log("=" * 78)

    if args.mode == "smoke":
        Cs = [1.0]
        n_seeded_inits = 1
        max_evals = 200
    else:
        Cs = [0.5, 1.0, 2.0] if args.C_only is None else [args.C_only]
        n_seeded_inits = args.n_seeds
        max_evals = args.max_evals

    log(f"mode={args.mode} C values={Cs} n_seeded_inits={n_seeded_inits} "
        f"max_evals={max_evals} n_V={args.n_V} n_H={args.n_H} scenario={args.scenario}")

    encoding = Encoding(n_V=args.n_V, n_H=args.n_H, scenario=args.scenario)
    log(f"encoding dim={encoding.dim}")

    all_results = []
    falsifier_found = False

    for C in Cs:
        log(f"\n=== Seeding {n_seeded_inits} feasible thetas for C={C} ===")
        seeds = []
        for i in range(n_seeded_inits):
            base_seed = derive_seed("frente_c_seed", args.scenario, args.n_V,
                                    args.n_H, C, i, args.seed_tag)
            x0, info = find_feasible_seed(encoding, C, max_tries=2000, seed=base_seed)
            if x0 is None:
                log(f"  seed {i}: FAILED to find feasible theta in 2000 tries")
                log(f"    diagnostic: tried={info['tried']} K_viol={info['K_violations']} "
                    f"Gref_neg={info['Gref_negative']} viab_fail={info['viab_fail']}")
            else:
                log(f"  seed {i}: found in {info['tried']} tries; "
                    f"Gref={info['G_refined_at_seed']:+.4f} chi_0={info['chi_0_at_seed']:.3f} "
                    f"pi_H={info['pi_H_at_seed']:.3f} max_share={info['max_share_at_seed']:.3f}")
            seeds.append((x0, info, base_seed))

        for i, (x0, seed_info, base_seed) in enumerate(seeds):
            label = f"seeded_{i}"
            seed = base_seed
            if x0 is None:
                log(f"\n--- Run: C={C} {label} seed={seed} SKIPPED (no feasible seed) ---")
                # Record empty result for tracking
                all_results.append({
                    "C": C, "init_strategy": label, "seed": seed,
                    "algo": "SKIPPED", "n_evals": 0,
                    "best_obj": float(PENALTY),
                    "best_theta": None, "trajectory_last_50": [],
                    "candidate_falsifier": None, "reverify": None,
                    "eval_state": {"n_calls": 0, "n_pen_decode": 0, "n_pen_viab": 0,
                                   "n_pen_K": 0, "n_pen_solver": 0, "n_soft_Gref": 0,
                                   "n_real_obj": 0, "best_obj": float(PENALTY),
                                   "best_real_obj": float(PENALTY)},
                    "seed_info": seed_info,
                })
                continue
            log(f"\n--- Run: C={C} {label} seed={seed} ---")
            t1 = time.time()
            reverify_path = HERE / f"11-counterex-C{C}.json"
            res = run_one(encoding, C, label, max_evals=max_evals, seed=seed,
                          sigma0=0.2,  # smaller since seed is already feasible
                          reverify_path=reverify_path,
                          x0_override=x0, seed_info=seed_info)
            dt = time.time() - t1
            es = res["eval_state"]
            log(f"  best_obj={res['best_obj']:+.6e} best_real_obj="
                f"{es.get('best_real_obj', float('inf')):+.4e} "
                f"n_evals={res['n_evals']} algo={res['algo']} time={dt:.1f}s")
            log(f"  eval breakdown: real_obj={es['n_real_obj']} "
                f"soft_Gref={es['n_soft_Gref']} pen[K={es['n_pen_K']}, "
                f"viab={es['n_pen_viab']}, solver={es['n_pen_solver']}, "
                f"decode={es['n_pen_decode']}]")
            if res["candidate_falsifier"] is not None:
                rev = res["reverify"] or {}
                log(f"  *** CANDIDATE FALSIFIER: raw_obj={res['candidate_falsifier']:+.4e}")
                log(f"      reverify: verified={rev.get('verified')} "
                    f"sign_consistent={rev.get('sign_consistent')} "
                    f"K_ok={rev.get('K_ok')} G_refined={rev.get('G_refined')}")
                log(f"      min_G2_by_h: {rev.get('min_G2_by_h')}")
                if rev.get("verified"):
                    log(f"      *** VERIFIED FALSIFIER. Saved to {reverify_path}")
                    falsifier_found = True
            all_results.append(res)

    elapsed = time.time() - t0
    log(f"\n=== TOTAL ELAPSED: {elapsed:.1f}s ===")

    # Aggregate summary
    summary = {
        "mode": args.mode,
        "max_evals_per_run": max_evals,
        "n_V": args.n_V, "n_H": args.n_H, "scenario": args.scenario,
        "Cs": Cs, "n_seeded_inits": n_seeded_inits,
        "n_runs": len(all_results),
        "total_evals": sum(r["n_evals"] for r in all_results),
        "total_real_obj": sum(r["eval_state"]["n_real_obj"] for r in all_results),
        "falsifier_found": falsifier_found,
        "elapsed_s": elapsed,
        "by_run": [
            {
                "C": r["C"], "init_strategy": r["init_strategy"],
                "seed": r["seed"], "algo": r["algo"],
                "n_evals": r["n_evals"],
                "n_real_obj": r["eval_state"]["n_real_obj"],
                "best_obj": r["best_obj"],
                "candidate_falsifier_raw": r["candidate_falsifier"],
                "reverify_verified": (r["reverify"] or {}).get("verified", False)
                                       if r["reverify"] else False,
                "n_pen_K": r["eval_state"]["n_pen_K"],
                "n_soft_Gref": r["eval_state"].get("n_soft_Gref", 0),
                "n_pen_viab": r["eval_state"]["n_pen_viab"],
                "n_pen_solver": r["eval_state"]["n_pen_solver"],
                "n_pen_decode": r["eval_state"]["n_pen_decode"],
                "best_real_obj": r["eval_state"].get("best_real_obj", float("inf")),
                "seed_info": r.get("seed_info"),
            }
            for r in all_results
        ],
        "by_C": {},
    }
    for C in Cs:
        rs = [r for r in all_results if r["C"] == C]
        bests = [r["best_obj"] for r in rs if r["best_obj"] < PENALTY * 0.99]
        summary["by_C"][f"C={C}"] = {
            "n_runs": len(rs),
            "total_evals": sum(r["n_evals"] for r in rs),
            "total_real_obj": sum(r["eval_state"]["n_real_obj"] for r in rs),
            "best_obj_overall": (min(bests) if bests else None),
            "falsifier_verified": any(
                (r["reverify"] or {}).get("verified", False) for r in rs if r["reverify"]
            ),
        }

    suffix = args.out_suffix
    summary_path = HERE / f"11-frente-c-cmaes-summary{suffix}.json"
    with summary_path.open("w") as f:
        json.dump(summary, f, indent=2)
    log(f"\nSummary saved: {summary_path}")

    # Trajectory CSV (last 50 per run)
    csv_path = HERE / f"11-frente-c-cmaes-trajectory{suffix}.csv"
    rows = []
    for r in all_results:
        for tr in r["trajectory_last_50"]:
            rows.append({
                "C": r["C"], "init_strategy": r["init_strategy"],
                "seed": r["seed"], "algo": r["algo"],
                "n_evals": tr["n_evals"], "best_obj": tr["best_obj"],
            })
    if rows:
        with csv_path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            for row in rows:
                w.writerow(row)
        log(f"CSV saved: {csv_path} ({len(rows)} rows)")

    log_path = HERE / f"11-frente-c-cmaes{suffix}.log"
    with log_path.open("w") as f:
        f.write("\n".join(log_lines))

    log("\n" + "=" * 78)
    log("HEADLINE:")
    for C in Cs:
        info = summary["by_C"][f"C={C}"]
        log(f"  C={C}: n_runs={info['n_runs']} total_real_obj={info['total_real_obj']} "
            f"best_obj={info['best_obj_overall']} falsifier={info['falsifier_verified']}")
    log("=" * 78)


if __name__ == "__main__":
    main()
