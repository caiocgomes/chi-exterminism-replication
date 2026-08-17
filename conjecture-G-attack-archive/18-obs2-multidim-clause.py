"""
18 — Frente Obstáculo 2: cláusula multidimensional para K_composite^dagger
fechar walks Canal B em rho(A_VV) in [0.798, 0.85].

Plano (advisor-aprovado):
  Etapa 1: Reexecutar walks deterministicamente capturando Economy completo em
           cada step aceito. Para cada step-falsifier, computar variáveis
           candidatas: composto, primitivity_gap, S_V_exact, S_V_spectral,
           pi_H, max_share, align, S_V*align*max_share, r_V endógeno.
  Etapa 2: Amostrar 300 economias K_composite-safe via Encoding(scenario=C) +
           rejeição por (a) viabilidade, (b) is_K_composite, (c) min_G2 > 0.
  Etapa 3: Para cada variável, reportar (max em falsifiers) vs (distribuição em
           safe). Identificar separadores.
  Etapa 4: Construir cláusula multidim minimal (greedy: 1 var, 2 vars, 3 vars).
           Critério: 0% FPR (zero falsifiers passam) E TPR > 20% (>= 60 das 300
           safe-economies passam).
  Etapa 5: Validar em sample fresco (500 economias). Reportar TPR/FPR.

Outputs:
  - 18-obs2-multidim-clause.md  (relatório)
  - 18-obs2-walks-falsifiers.json  (Economy primitivos + variáveis candidatas)
  - 18-obs2-safe-sample.json  (300 economias K_composite-safe + variáveis)
  - 18-obs2-fresh-validation.json  (500 economias frescas + classificação)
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
    Economy, Encoding, solve_full, viability_check,
)

import importlib.util
_spec = importlib.util.spec_from_file_location(
    "_beta2_helpers", HERE / "06-frente-beta2-operational.py"
)
_beta2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH


# ============================================================================
# Helpers
# ============================================================================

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
                   h: float = 1e-5) -> float | None:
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
                return None
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                return None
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
                return None
            G2[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    return float(G2.min())


def compute_candidate_variables(econ: Economy, eta: float, eps: float,
                                 pi_H: float, sol0: dict | None = None,
                                 sol_static: dict | None = None) -> dict | None:
    """Computa todas variáveis candidatas para uma economia.
    Retorna dict ou None se solver falha.
    """
    if sol0 is None:
        sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None:
        return None
    if sol_static is None:
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None:
        return None

    chi_0 = sol0["chi"]
    chi_0_static = sol_static["chi"]
    b_H_eq = sol0["b_H"]
    r_V = sol0["r_V"]

    # 1. Composto (1 + r_V) * rho(A_VV)
    eigvals_VV = np.linalg.eigvals(econ.A_VV)
    abs_eig_sorted = np.sort(np.abs(eigvals_VV))[::-1]
    rho_VV = float(abs_eig_sorted[0].real)
    composto = (1.0 + r_V) * rho_VV

    # 2. Primitivity gap |lambda_2|/|lambda_1|
    lambda1 = abs_eig_sorted[0].real
    lambda2 = abs_eig_sorted[1].real if len(abs_eig_sorted) > 1 else 0.0
    primitivity_gap = float(lambda2 / max(lambda1, 1e-15))

    # 3. S_V exato via SVD: ||(I - (1+r_V) A_VV)^{-1}||_2
    nV = econ.A_VV.shape[0]
    M = np.eye(nV) - (1.0 + r_V) * econ.A_VV
    try:
        Minv = np.linalg.inv(M)
        # operator-2 norm = max singular value
        sv = np.linalg.svd(Minv, compute_uv=False)
        S_V_exact = float(sv[0])
    except np.linalg.LinAlgError:
        return None
    # Spectral bound (lower bound, used as comparison)
    if composto < 1.0:
        S_V_spectral = 1.0 / (1.0 - composto)
    else:
        S_V_spectral = float("inf")

    # 4. align (cos_dep)
    al_info = align_bH_AVH(b_H_eq, econ.A_VH)
    align = abs(al_info["cos_dep"])

    # 5. max_share (b_H_eq) — endógeno via solver
    max_share_eq = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))

    # 6. max_share (b_min) — uso em is_K_composite
    max_share_bmin = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))

    # 7. Composto Critic-H4: S_V * align * max_share
    SV_align_max = S_V_exact * align * max_share_eq

    # 8. eps (vem do operacional)
    return {
        "rho_VV": rho_VV,
        "r_V": float(r_V),
        "composto": float(composto),
        "primitivity_gap": float(primitivity_gap),
        "S_V_exact": S_V_exact,
        "S_V_spectral": float(S_V_spectral) if np.isfinite(S_V_spectral) else None,
        "S_V_ratio": float(S_V_exact / S_V_spectral) if np.isfinite(S_V_spectral) else None,
        "align": float(align),
        "max_share_eq": float(max_share_eq),
        "max_share_bmin": float(max_share_bmin),
        "SV_align_max": float(SV_align_max),
        "pi_H": float(pi_H),
        "eps": float(eps),
        "eta": float(eta),
        "chi_0": float(chi_0),
        "chi_0_static": float(chi_0_static),
        "K_ok": is_K_composite(econ, chi_0),
    }


# ============================================================================
# Etapa 1: Re-rodar walks capturando Economy completo
# ============================================================================

def reexecute_walks(log) -> tuple[list[dict], list[dict]]:
    """Replica walks de 15-frente-c-round2.py mas captura Economy + variáveis.
    Retorna (all_steps, falsifiers).
    """
    log("=" * 78)
    log("ETAPA 1: Re-executar walks com captura de Economy completo")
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

    walk_configs = [
        ("walk_full_sigma0.05", 0.05, 60, None),
        ("walk_full_sigma0.10", 0.10, 60, None),
        ("walk_VH_only_sigma0.10", 0.10, 60, ["A_VH"]),
        ("walk_HH_only_sigma0.10", 0.10, 60, ["A_HH"]),
        ("walk_lH_only_sigma0.10", 0.10, 60, ["l_H"]),
    ]

    def perturb_econ(econ_curr, sigma, rng_local, only=None):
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

    all_steps = []
    falsifiers = []

    for w_idx, (label, sigma_step, n_steps, only) in enumerate(walk_configs):
        rng = np.random.default_rng(20260430 + 100 + w_idx)
        curr_econ = base_econ
        n_acc = 0
        n_fals = 0
        log(f"\n  Walk {label}: sigma={sigma_step}, only={only}")
        for step in range(n_steps):
            cand = perturb_econ(curr_econ, sigma_step, rng, only=only)
            if cand is None:
                continue
            sol0 = solve_full(cand, eta=eta, eps=eps, pi_H=pi_H)
            if sol0 is None:
                continue
            sol_static = solve_full(cand, eta=0.0, eps=0.0, pi_H=0.0)
            if sol_static is None:
                continue
            chi_0 = sol0["chi"]
            K_ok = is_K_composite(cand, chi_0)
            b_H_eq = sol0["b_H"]
            Gref = G_refined_from(cand, b_H_eq, sol_static["chi"], pi_H, C)
            # Aceitação igual ao walk original: K_ok AND G_refined > 0
            if not (K_ok and Gref > 0):
                continue

            # Step aceito. Computa min_G2 + variáveis.
            min_G2 = compute_min_G2(cand, eta, eps, pi_H)
            if min_G2 is None:
                continue
            cv = compute_candidate_variables(cand, eta, eps, pi_H, sol0, sol_static)
            if cv is None:
                continue
            cv["G_refined"] = float(Gref)
            cv["min_G2"] = float(min_G2)
            cv["falsified"] = bool(K_ok and Gref > 0 and min_G2 < 0)
            cv["walk"] = label
            cv["step"] = int(step)
            # Salva primitivos (para reproducibilidade)
            cv["primitivos"] = {
                "A_VV": cand.A_VV.tolist(), "A_HH": cand.A_HH.tolist(),
                "A_VH": cand.A_VH.tolist(), "tilde_A_HV": cand.tilde_A_HV.tolist(),
                "tilde_l_V": cand.tilde_l_V.tolist(), "l_H": cand.l_H.tolist(),
                "b_min": cand.b_min.tolist(), "eta_compose": cand.eta_compose.tolist(),
                "alpha_H": float(cand.alpha_H), "q_H": cand.q_H.tolist(),
                "q_V": cand.q_V.tolist(), "lambda_V": float(cand.lambda_V),
            }
            all_steps.append(cv)
            curr_econ = cand
            n_acc += 1
            if cv["falsified"]:
                falsifiers.append(cv)
                n_fals += 1
        log(f"    aceitos={n_acc}/{n_steps} falsificantes={n_fals}")

    log(f"\n  Total: {len(all_steps)} steps, {len(falsifiers)} falsifiers")
    return all_steps, falsifiers


# ============================================================================
# Etapa 2: Sample 300 economias K_composite-safe
# ============================================================================

def sample_K_safe_economies(log, n_target: int = 300, max_tries: int = 5000) -> list[dict]:
    """Amostra economias K_composite + min_G2 > 0 (safe ground truth)."""
    log("\n" + "=" * 78)
    log(f"ETAPA 2: Amostrar {n_target} economias K_composite-safe")
    log("=" * 78)
    encoding = Encoding(n_V=2, n_H=2, scenario="C")
    rng = np.random.default_rng(20260430 + 7777)
    safe = []
    n_tried = 0
    n_decoded = 0
    n_viable = 0
    n_K = 0
    n_solver_ok = 0
    while len(safe) < n_target and n_tried < max_tries:
        n_tried += 1
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        n_decoded += 1
        econ, eta, eps, pi_H = decoded
        ok, _ = viability_check(econ, eta, eps)
        if not ok:
            continue
        n_viable += 1
        sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
        if sol0 is None:
            continue
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
        if sol_static is None:
            continue
        chi_0 = sol0["chi"]
        if not is_K_composite(econ, chi_0):
            continue
        n_K += 1
        n_solver_ok += 1
        # Computa min_G2 — caro mas necessário
        min_G2 = compute_min_G2(econ, eta, eps, pi_H)
        if min_G2 is None:
            continue
        if min_G2 <= 0:
            # Skipping non-safe — possíveis falsifiers fora dos walks
            continue
        cv = compute_candidate_variables(econ, eta, eps, pi_H, sol0, sol_static)
        if cv is None:
            continue
        b_H_eq = sol0["b_H"]
        Gref = G_refined_from(econ, b_H_eq, sol_static["chi"], pi_H, 2.0)
        cv["G_refined"] = float(Gref)
        cv["min_G2"] = float(min_G2)
        cv["walk"] = "K_safe_sample"
        cv["step"] = -1
        # Não salvamos primitivos — peso desnecessário
        safe.append(cv)
        if len(safe) % 50 == 0:
            log(f"    {len(safe)}/{n_target} (tried {n_tried}, decoded {n_decoded}, "
                f"viable {n_viable}, K {n_K})")
    log(f"\n  Total: {len(safe)} safe, tried {n_tried}, decoded {n_decoded}, "
        f"viable {n_viable}, K {n_K}")
    return safe


# ============================================================================
# Etapa 3: Análise de cada variável (separator scan)
# ============================================================================

def per_variable_separation(log, falsifiers, safe):
    """Para cada variável candidata, reportar (max em fals) vs (distribuição em safe)."""
    log("\n" + "=" * 78)
    log("ETAPA 3: Análise de separabilidade por variável")
    log("=" * 78)
    var_names = ["composto", "primitivity_gap", "S_V_exact", "S_V_ratio",
                 "align", "max_share_eq", "max_share_bmin", "SV_align_max",
                 "pi_H", "eps", "r_V", "rho_VV"]
    summary = {}
    for vn in var_names:
        f_vals = [f[vn] for f in falsifiers if f.get(vn) is not None]
        s_vals = [s[vn] for s in safe if s.get(vn) is not None]
        if not f_vals or not s_vals:
            continue
        f_arr = np.array(f_vals); s_arr = np.array(s_vals)
        info = {
            "fals_n": len(f_vals),
            "fals_min": float(f_arr.min()),
            "fals_med": float(np.median(f_arr)),
            "fals_max": float(f_arr.max()),
            "safe_n": len(s_vals),
            "safe_min": float(s_arr.min()),
            "safe_q05": float(np.quantile(s_arr, 0.05)),
            "safe_med": float(np.median(s_arr)),
            "safe_q95": float(np.quantile(s_arr, 0.95)),
            "safe_max": float(s_arr.max()),
        }
        # Tipo de separação: falsifiers tendem a HIGH ou LOW?
        # Se fals_min > safe_q95: cláusula "var <= safe_q95" elimina todos fals e mantém >= 5%
        # Se fals_max < safe_q05: cláusula "var >= safe_q05" elimina todos fals e mantém >= 95%
        info["fals_above_safe_q95"] = bool(info["fals_min"] > info["safe_q95"])
        info["fals_below_safe_q05"] = bool(info["fals_max"] < info["safe_q05"])

        # Cláusula 1D: o melhor threshold que elimina TODOS falsifiers, e quantos safe sobrevivem
        # Direção HIGH (fals = high): clause "var <= t", t = max safe que eliminaria todos fals
        # Como fals_min é o piso, qualquer t < fals_min elimina todos. Usar t = fals_min - eps
        thr_high = info["fals_min"] - 1e-9
        n_safe_pass_high = int(np.sum(s_arr <= thr_high))
        # Direção LOW (fals = low): clause "var >= t", t = fals_max + eps
        thr_low = info["fals_max"] + 1e-9
        n_safe_pass_low = int(np.sum(s_arr >= thr_low))
        # Pegar a melhor direção
        if n_safe_pass_high >= n_safe_pass_low:
            info["best_direction"] = "<="
            info["threshold_1d"] = float(thr_high)
            info["n_safe_pass_1d"] = n_safe_pass_high
        else:
            info["best_direction"] = ">="
            info["threshold_1d"] = float(thr_low)
            info["n_safe_pass_1d"] = n_safe_pass_low
        info["tpr_1d"] = info["n_safe_pass_1d"] / len(s_vals)
        summary[vn] = info
        log(f"  {vn:20s}: fals=[{info['fals_min']:.4g}, {info['fals_max']:.4g}], "
            f"safe q05/med/q95=[{info['safe_q05']:.4g}, {info['safe_med']:.4g}, "
            f"{info['safe_q95']:.4g}] | best 1D thr={info['best_direction']} "
            f"{info['threshold_1d']:.4g}, TPR={info['tpr_1d']*100:.1f}%")
    return summary


# ============================================================================
# Etapa 4: Construir cláusula multidim minimal
# ============================================================================

def construct_multidim_clause(log, falsifiers, safe, per_var_summary):
    """Estratégia greedy: tentar cláusulas 1D, 2D, 3D que (a) eliminem TODOS
    falsifiers e (b) maximizem TPR em safe."""
    log("\n" + "=" * 78)
    log("ETAPA 4: Cláusula multidim — greedy 1D, 2D, 3D")
    log("=" * 78)

    # Colocar dados em matrices
    var_names = list(per_var_summary.keys())
    F = np.array([[f[vn] for vn in var_names] for f in falsifiers])
    S = np.array([[s[vn] for vn in var_names] for s in safe])

    def evaluate_clause(clauses):
        """clauses: list of (var_idx, direction, threshold).
        Pass = ALL clauses satisfied. Returns (n_fals_pass, n_safe_pass)."""
        f_pass = np.ones(len(F), dtype=bool)
        s_pass = np.ones(len(S), dtype=bool)
        for vi, dr, t in clauses:
            if dr == "<=":
                f_pass &= F[:, vi] <= t
                s_pass &= S[:, vi] <= t
            else:  # ">="
                f_pass &= F[:, vi] >= t
                s_pass &= S[:, vi] >= t
        return int(f_pass.sum()), int(s_pass.sum())

    # 1D: best single-var clauses (já no per_var_summary)
    log("\n  -- 1D candidates --")
    onedim = []
    for vn, info in per_var_summary.items():
        vi = var_names.index(vn)
        clauses = [(vi, info["best_direction"], info["threshold_1d"])]
        nf, ns = evaluate_clause(clauses)
        onedim.append((vn, info["best_direction"], info["threshold_1d"], nf, ns))
        log(f"    {vn} {info['best_direction']} {info['threshold_1d']:.4g}: "
            f"fals_pass={nf}/{len(F)}, safe_pass={ns}/{len(S)} "
            f"(TPR={ns/len(S)*100:.1f}%)")

    # 1D bem-sucedidas (FPR=0): só nf=0
    onedim_clean = [t for t in onedim if t[3] == 0]
    log(f"\n  1D clean (FPR=0): {len(onedim_clean)}")

    # 2D: combinar pares de variáveis. Para cada par, varrer thresholds
    # Usamos thresholds que aparecem no falsifier-cloud (max ou min) — mais permissivos
    # do que threshold_1d. Idéia: relaxar uma clausula em troca de adicionar outra.
    log("\n  -- 2D combinations --")
    twodim_results = []
    # Para cada par (vi, vj), tentamos:
    # - thr_i candidato: percentis 50, 70, 90, 95, 99 dos falsifiers em direção HIGH
    #   (i.e., relaxar threshold para deixar passar fração dos fals e ver se var j cobre)
    # - thr_j ajustado para zero falsifiers passing
    # Greedy: 1 var "primária" + 1 "secundária".

    # Modo simplificado: para cada par, varremos thresholds em grid
    grid_quantiles = [0.0, 0.1, 0.25, 0.50, 0.75, 0.90]
    for i, vn_i in enumerate(var_names):
        info_i = per_var_summary[vn_i]
        dr_i = info_i["best_direction"]
        # thresholds candidatos para vi: percentil dos falsifiers (relaxar)
        if dr_i == "<=":
            f_vals_i = F[:, i]
            t_cands_i = [float(np.quantile(f_vals_i, q)) for q in grid_quantiles]
        else:
            f_vals_i = F[:, i]
            t_cands_i = [float(np.quantile(f_vals_i, 1 - q)) for q in grid_quantiles]
        for j, vn_j in enumerate(var_names):
            if j <= i: continue
            info_j = per_var_summary[vn_j]
            dr_j = info_j["best_direction"]
            for t_i in t_cands_i:
                # Para t_i fixo, qual é o subconjunto de fals que escapa?
                if dr_i == "<=":
                    f_escape = F[:, i] > t_i
                else:
                    f_escape = F[:, i] < t_i
                if not f_escape.any():
                    # Cláusula 1D já elimina todos
                    continue
                # Threshold em vj para eliminar f_escape (que NÃO passou em vi)
                escape_vals_j = F[f_escape, j]
                if dr_j == "<=":
                    t_j = float(escape_vals_j.min()) - 1e-9
                else:
                    t_j = float(escape_vals_j.max()) + 1e-9
                clauses = [(i, dr_i, t_i), (j, dr_j, t_j)]
                nf, ns = evaluate_clause(clauses)
                if nf == 0:
                    twodim_results.append({
                        "vars": (vn_i, vn_j),
                        "directions": (dr_i, dr_j),
                        "thresholds": (t_i, t_j),
                        "fals_pass": nf,
                        "safe_pass": ns,
                        "tpr": ns / len(S),
                    })
    # Top 2D pelo TPR
    twodim_results.sort(key=lambda d: -d["tpr"])
    log(f"\n  2D clean (FPR=0): {len(twodim_results)}")
    for d in twodim_results[:10]:
        log(f"    {d['vars'][0]} {d['directions'][0]} {d['thresholds'][0]:.4g} AND "
            f"{d['vars'][1]} {d['directions'][1]} {d['thresholds'][1]:.4g}: "
            f"TPR={d['tpr']*100:.1f}%")

    # 3D — só se 2D com TPR maior não for bom o suficiente
    log("\n  -- 3D combinations (top 2D + 1 extra var) --")
    threedim_results = []
    if twodim_results:
        # Pegar top-3 cláusulas 2D e adicionar terceira variável que aumente TPR
        # ou que solidifique sem custo
        top_2d = twodim_results[:3]
        for base in top_2d:
            i = var_names.index(base["vars"][0])
            j = var_names.index(base["vars"][1])
            t_i = base["thresholds"][0]
            t_j = base["thresholds"][1]
            dr_i = base["directions"][0]; dr_j = base["directions"][1]
            for k, vn_k in enumerate(var_names):
                if k == i or k == j: continue
                info_k = per_var_summary[vn_k]
                dr_k = info_k["best_direction"]
                # Tentar relaxar t_i para deixar mais safe passar, e usar var k para cobrir
                # Simples: escolher t_k que elimina exatamente os fals que sobrevivem aos
                # outros dois (atualmente nenhum, então só relaxamos t_i).
                # Forma mais simples: relaxar t_i E t_j ligeiramente em direções permissivas
                # e usar t_k para cobrir.
                # Para simplicidade, varrer t_i mais permissivo por percentis e t_k cobertor
                grid_relax = [0.5, 0.75, 0.9]
                for q in grid_relax:
                    if dr_i == "<=":
                        t_i_relax = float(np.quantile(F[:, i], q))
                    else:
                        t_i_relax = float(np.quantile(F[:, i], 1 - q))
                    # Falsifiers que escapam (i, j) com t_i_relax e t_j original
                    if dr_i == "<=":
                        esc_i = F[:, i] > t_i_relax
                    else:
                        esc_i = F[:, i] < t_i_relax
                    if dr_j == "<=":
                        esc_j = F[:, j] > t_j
                    else:
                        esc_j = F[:, j] < t_j
                    f_escape = esc_i & esc_j
                    if not f_escape.any():
                        clauses = [(i, dr_i, t_i_relax), (j, dr_j, t_j)]
                        nf, ns = evaluate_clause(clauses)
                        if nf == 0 and ns > base["safe_pass"]:
                            # 2D relaxado já melhor — provavelmente outro 2D
                            threedim_results.append({
                                "vars": (var_names[i], var_names[j], None),
                                "directions": (dr_i, dr_j, None),
                                "thresholds": (t_i_relax, t_j, None),
                                "fals_pass": nf, "safe_pass": ns,
                                "tpr": ns / len(S),
                            })
                        continue
                    # 3D: usar var_k para cobrir f_escape
                    escape_vals_k = F[f_escape, k]
                    if dr_k == "<=":
                        t_k = float(escape_vals_k.min()) - 1e-9
                    else:
                        t_k = float(escape_vals_k.max()) + 1e-9
                    clauses = [(i, dr_i, t_i_relax), (j, dr_j, t_j), (k, dr_k, t_k)]
                    nf, ns = evaluate_clause(clauses)
                    if nf == 0:
                        threedim_results.append({
                            "vars": (var_names[i], var_names[j], var_names[k]),
                            "directions": (dr_i, dr_j, dr_k),
                            "thresholds": (t_i_relax, t_j, t_k),
                            "fals_pass": nf, "safe_pass": ns,
                            "tpr": ns / len(S),
                        })
    threedim_results.sort(key=lambda d: -d["tpr"])
    log(f"\n  3D clean (FPR=0): {len(threedim_results)}")
    for d in threedim_results[:5]:
        log(f"    {d['vars']}: TPR={d['tpr']*100:.1f}%")

    return {
        "1d": onedim,
        "1d_clean": onedim_clean,
        "2d_top": twodim_results[:10],
        "3d_top": threedim_results[:10],
    }


# ============================================================================
# Etapa 5: Validação fresh sample
# ============================================================================

def fresh_validation(log, clause, n_target: int = 500):
    """Valida cláusula em sample fresco. Para cada economia computa min_G2
    e checa se cláusula passou. TPR = % safe que passam, FPR = % fals que passam."""
    log("\n" + "=" * 78)
    log(f"ETAPA 5: Validação em sample fresco ({n_target} economias)")
    log("=" * 78)
    encoding = Encoding(n_V=2, n_H=2, scenario="C")
    rng = np.random.default_rng(20260430 + 99999)

    fresh = []
    n_tried = 0
    max_tries = n_target * 30
    while len(fresh) < n_target and n_tried < max_tries:
        n_tried += 1
        theta = rng.normal(0, 1.5, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta, eps, pi_H = decoded
        ok, _ = viability_check(econ, eta, eps)
        if not ok:
            continue
        sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
        if sol0 is None:
            continue
        sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
        if sol_static is None:
            continue
        chi_0 = sol0["chi"]
        if not is_K_composite(econ, chi_0):
            continue
        min_G2 = compute_min_G2(econ, eta, eps, pi_H)
        if min_G2 is None:
            continue
        cv = compute_candidate_variables(econ, eta, eps, pi_H, sol0, sol_static)
        if cv is None:
            continue
        cv["min_G2"] = float(min_G2)
        # rótulo: safe = min_G2 > 0; fals = min_G2 <= 0
        cv["label"] = "safe" if min_G2 > 0 else "fals"
        fresh.append(cv)
        if len(fresh) % 50 == 0:
            log(f"    {len(fresh)}/{n_target} (tried {n_tried})")

    log(f"\n  Total: {len(fresh)} fresh, tried {n_tried}")

    # Aplicar cláusula
    n_safe = sum(1 for f in fresh if f["label"] == "safe")
    n_fals = sum(1 for f in fresh if f["label"] == "fals")
    n_safe_pass = 0
    n_fals_pass = 0
    for f in fresh:
        passed = True
        for vn, dr, t in clause:
            v = f.get(vn)
            if v is None:
                passed = False; break
            if dr == "<=" and v > t:
                passed = False; break
            elif dr == ">=" and v < t:
                passed = False; break
        if passed:
            if f["label"] == "safe":
                n_safe_pass += 1
            else:
                n_fals_pass += 1

    tpr = n_safe_pass / max(n_safe, 1)
    fpr = n_fals_pass / max(n_fals, 1)
    log(f"\n  Sample fresh: {n_safe} safe + {n_fals} fals (in K_composite, sol ok)")
    log(f"  Cláusula: {clause}")
    log(f"  TPR: {n_safe_pass}/{n_safe} = {tpr*100:.1f}%")
    log(f"  FPR: {n_fals_pass}/{n_fals} = {fpr*100:.1f}%")

    return {
        "n_fresh": len(fresh), "n_safe": n_safe, "n_fals": n_fals,
        "n_safe_pass": n_safe_pass, "n_fals_pass": n_fals_pass,
        "tpr": tpr, "fpr": fpr, "fresh_data": fresh,
    }


# ============================================================================
# Main
# ============================================================================

def main():
    t0 = time.time()
    log_lines = []
    def log(s):
        print(s, flush=True)
        log_lines.append(s)

    log("Frente Obstáculo 2 — kicked off")
    log(f"Start: {time.strftime('%Y-%m-%d %H:%M:%S')}")

    # Etapa 1
    all_steps, falsifiers = reexecute_walks(log)
    log(f"\nFalsifiers encontrados: {len(falsifiers)}")
    out_walks = HERE / "18-obs2-walks-falsifiers.json"
    with out_walks.open("w") as f:
        json.dump({
            "n_total_steps": len(all_steps),
            "n_falsifiers": len(falsifiers),
            "all_steps": all_steps,
            "falsifiers": falsifiers,
        }, f, indent=2)
    log(f"Salvo: {out_walks.name}")

    # Etapa 2
    safe = sample_K_safe_economies(log, n_target=300)
    out_safe = HERE / "18-obs2-safe-sample.json"
    with out_safe.open("w") as f:
        json.dump({"n": len(safe), "safe": safe}, f, indent=2)
    log(f"Salvo: {out_safe.name}")

    # Etapa 3
    per_var = per_variable_separation(log, falsifiers, safe)

    # Etapa 4
    clauses_summary = construct_multidim_clause(log, falsifiers, safe, per_var)

    # Selecionar melhor cláusula final: priorizar 2D com TPR alto, fallback 1D, fallback 3D
    if clauses_summary["2d_top"]:
        best = clauses_summary["2d_top"][0]
        final_clause = []
        i_var = best["vars"][0]; j_var = best["vars"][1]
        i_dr = best["directions"][0]; j_dr = best["directions"][1]
        i_t = best["thresholds"][0]; j_t = best["thresholds"][1]
        final_clause = [(i_var, i_dr, i_t), (j_var, j_dr, j_t)]
        log(f"\n  Selected best clause (2D): {final_clause}, TPR={best['tpr']*100:.1f}%")
    elif clauses_summary["1d_clean"]:
        # Pegar 1D com maior n_safe
        best = max(clauses_summary["1d_clean"], key=lambda t: t[4])
        final_clause = [(best[0], best[1], best[2])]
        log(f"\n  Selected best clause (1D): {final_clause}, "
            f"TPR={best[4]/len(safe)*100:.1f}%")
    else:
        log("\n  No clean clause found — defaulting to per_var top 1D")
        # Fallback: melhor 1D por TPR (mesmo se nf > 0)
        best = max(clauses_summary["1d"], key=lambda t: t[4] - 1000 * t[3])
        final_clause = [(best[0], best[1], best[2])]

    # Etapa 5
    val = fresh_validation(log, final_clause, n_target=500)
    out_val = HERE / "18-obs2-fresh-validation.json"
    with out_val.open("w") as f:
        json.dump({
            "clause": final_clause,
            "n_fresh": val["n_fresh"],
            "n_safe": val["n_safe"],
            "n_fals": val["n_fals"],
            "n_safe_pass": val["n_safe_pass"],
            "n_fals_pass": val["n_fals_pass"],
            "tpr": val["tpr"], "fpr": val["fpr"],
            # Não salvar fresh_data full (heavy)
        }, f, indent=2)
    log(f"Salvo: {out_val.name}")

    # Salvar relatório agregado
    elapsed = time.time() - t0
    log(f"\n=== TOTAL ELAPSED: {elapsed:.1f}s ===")

    final_summary = {
        "elapsed_s": elapsed,
        "n_falsifiers": len(falsifiers),
        "n_safe": len(safe),
        "per_variable_separation": per_var,
        "clauses_1d_clean": clauses_summary["1d_clean"],
        "clauses_2d_top": clauses_summary["2d_top"],
        "clauses_3d_top": clauses_summary["3d_top"],
        "final_clause": final_clause,
        "fresh_validation": {
            "n_fresh": val["n_fresh"],
            "n_safe": val["n_safe"],
            "n_fals": val["n_fals"],
            "n_safe_pass": val["n_safe_pass"],
            "n_fals_pass": val["n_fals_pass"],
            "tpr": val["tpr"], "fpr": val["fpr"],
        },
    }
    out_sum = HERE / "18-obs2-multidim-summary.json"
    with out_sum.open("w") as f:
        json.dump(final_summary, f, indent=2)
    log(f"Summary salvo: {out_sum.name}")

    out_log = HERE / "18-obs2-multidim-clause.log"
    with out_log.open("w") as f:
        f.write("\n".join(log_lines))
    log(f"Log salvo: {out_log.name}")


if __name__ == "__main__":
    main()
