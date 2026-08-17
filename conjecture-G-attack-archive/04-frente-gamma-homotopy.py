r"""
Frente gamma — homotopy attack on Conjecture G (vector monotonicity of chi).

Strategy: connect a generic economy E_1 in K_composite to a proportional
economy E_0 (where q_H = kappa * b_min) via a continuous path E_t, t in [0,1],
and check whether dchi/dpi_H stays positive along the path.

Two homotopies tested:

  H1 (q_H deformation): q_H(t) = (1-t) * (kappa* * b_min) + t * q_H_orig.
     At t=0, q_H proportional to b_min (proportional case is closed by
     Theorem chi-vector-prop in conjectura-vetorial-dualidade.md §B).
     At t=1, q_H = q_H_orig.
     kappa* is chosen as the optimal proportionality constant
     kappa* = (b_min . q_H_orig) / (b_min . b_min) (least-squares projection).

  H2 (A_HH scaling): A_HH(t) = t * A_HH_orig.
     At t=0, A_HH = 0; tilde_q -> q_H trivially (no Leontief amplification),
     and the gap (q_H, tilde_q) collapses (cf. Sraffa-standard endpoint).
     At t=1, A_HH = A_HH_orig.

For each economy in K_composite:
  - build the homotopy
  - on a t-grid {0, 0.1, ..., 1.0}, recompute q_V (material balance),
    re-solve full equilibrium, compute dchi/dpi_H
  - flag any sign-flip mid-path
  - record whether K_composite is preserved at each t (max_share, chi_0, viability)

Output: CSV with columns
  econ_id, t, q_H_path, dchi_dpi, chi_0_at_t, max_share_at_t, K_holds_at_t,
  viable_at_t

Plus aggregate report with sign-flip count and obstruction characterization.

Determinism: seeds fixed.
"""

from __future__ import annotations

import csv
import json
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ADV_DIR = ROOT / "adversarial-search"
SUFF_DIR = ROOT / "sufficient-condition"
PARTIAL_DIR = ROOT / "partial-theorem"

sys.path.insert(0, str(ADV_DIR))
sys.path.insert(0, str(SUFF_DIR))
sys.path.insert(0, str(PARTIAL_DIR))

from adversarial_search import (  # noqa: E402
    Economy,
    Encoding,
    compute_dchi_dpi,
    derive_seed,
    solve_full,
    viability_check,
)
from sufficient_condition_search import all_k_metrics  # noqa: E402

RNG_SEED_GLOBAL = 7
np.random.seed(RNG_SEED_GLOBAL)

K_MAX_SHARE = 0.85
K_CHI0_MIN = 0.40

T_GRID = np.linspace(0.0, 1.0, 11)  # {0, 0.1, ..., 1.0}


# ============================================================================
# Sampling: economies inside K_composite (uniform-ish).
# Reuses the encoding/decoder from adversarial_search; filter by K conditions.
# ============================================================================

def sample_K_economies(n_target: int, scenario: str = "C", n_V: int = 2,
                       n_H: int = 2, base_seed: int = 1234,
                       sigma_theta: float = 1.5,
                       max_attempts_factor: int = 200) -> list[dict]:
    encoding = Encoding(n_V=n_V, n_H=n_H, scenario=scenario)
    rng = np.random.default_rng(derive_seed("frente_gamma", scenario, base_seed))
    accepted: list[dict] = []
    n_tried = 0
    n_max = n_target * max_attempts_factor

    while len(accepted) < n_target and n_tried < n_max:
        n_tried += 1
        theta = rng.normal(0, sigma_theta, encoding.dim)
        decoded = encoding.decode(theta)
        if decoded is None:
            continue
        econ, eta, eps, pi_H = decoded

        # Viability (extended grid, anti-needle)
        ok, _ = viability_check(econ, eta=eta, eps=eps)
        if not ok:
            continue

        # K_composite checks at the reference pi_H = 0.50 (chi_0 reference)
        sol_ref = solve_full(econ, eta=eta, eps=eps, pi_H=0.50)
        if sol_ref is None:
            continue
        chi_0 = sol_ref["chi"]
        b_H_ref = sol_ref["b_H"]
        max_share = float(b_H_ref.max() / b_H_ref.sum())
        if max_share > K_MAX_SHARE:
            continue
        if chi_0 < K_CHI0_MIN:
            continue

        # Compute dchi at the searched pi_H to confirm baseline > 0
        d, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H)
        if d is None:
            continue
        if d <= 0:
            # Skip economies where the baseline already violates Q8 numerically
            # (these are out-of-distribution within K; we want clean K-interior)
            continue

        accepted.append({
            "econ": econ, "eta": eta, "eps": eps, "pi_H": pi_H,
            "chi_0": chi_0, "max_share": max_share, "dchi_orig": d,
            "n_tried_at_accept": n_tried,
        })
        if len(accepted) % 5 == 0:
            print(f"  [sample] {len(accepted)}/{n_target} (tried {n_tried})")
    return accepted


# ============================================================================
# Homotopy H1: q_H deformation
# ============================================================================

def homotopy_qH(econ: Economy, t: float) -> Economy:
    """
    q_H(t) = (1-t) * kappa* * b_min + t * q_H_orig
    kappa* chosen by least-squares projection of q_H onto b_min direction.
    Then recompute q_V via material balance (I - A_VV)^{-1} A_VH q_H(t).
    """
    b_min = econ.b_min
    q_H_orig = econ.q_H
    bb = float(b_min @ b_min)
    if bb <= 1e-12:
        return econ
    kappa_star = float(b_min @ q_H_orig) / bb
    q_H_t = (1.0 - t) * kappa_star * b_min + t * q_H_orig
    if (q_H_t <= 0).any():
        # Numerical safety: if any component non-positive, return None-flag
        return None  # type: ignore
    n_V = econ.A_VV.shape[0]
    try:
        q_V_t = np.linalg.solve(np.eye(n_V) - econ.A_VV, econ.A_VH @ q_H_t)
    except np.linalg.LinAlgError:
        return None  # type: ignore
    if (q_V_t <= 0).any() or not np.isfinite(q_V_t).all():
        return None  # type: ignore
    return replace(econ, q_H=q_H_t, q_V=q_V_t)


# ============================================================================
# Homotopy H2: A_HH scaling
# ============================================================================

def homotopy_AHH(econ: Economy, t: float) -> Economy:
    """A_HH(t) = t * A_HH_orig.

    At t=0, A_HH = 0; (I - A_HH)^{-1} = I, so tilde_q = q_H trivially. This is
    the Sraffa-standard endpoint with kappa = 1 in the simple-attempt
    decomposition — the ambiguous block c[tilde_q q_{H,j} - q_H tilde_q_j]
    vanishes identically.
    """
    A_HH_t = t * econ.A_HH
    return replace(econ, A_HH=A_HH_t)


# ============================================================================
# Path traversal: compute dchi at each t
# ============================================================================

def traverse_path(econ_dict: dict, homotopy_fn, t_grid=T_GRID) -> list[dict]:
    """For each t in t_grid, deform econ, re-solve, record dchi, K-status."""
    rows = []
    eta = econ_dict["eta"]
    eps = econ_dict["eps"]
    pi_H = econ_dict["pi_H"]
    for t in t_grid:
        econ_t = homotopy_fn(econ_dict["econ"], float(t))
        if econ_t is None:
            rows.append({
                "t": float(t), "dchi": None, "chi_0_at_t": None,
                "max_share_at_t": None, "K_holds": False, "viable": False,
                "reason": "homotopy_degenerate",
            })
            continue
        sol_ref = solve_full(econ_t, eta=eta, eps=eps, pi_H=0.50)
        if sol_ref is None:
            rows.append({
                "t": float(t), "dchi": None, "chi_0_at_t": None,
                "max_share_at_t": None, "K_holds": False, "viable": False,
                "reason": "ref_solve_failed",
            })
            continue
        chi_0_t = sol_ref["chi"]
        b_H_t = sol_ref["b_H"]
        max_share_t = float(b_H_t.max() / b_H_t.sum())
        K_holds = (max_share_t <= K_MAX_SHARE) and (chi_0_t >= K_CHI0_MIN)

        ok_v, _ = viability_check(econ_t, eta=eta, eps=eps)
        d, _, _ = compute_dchi_dpi(econ_t, eta=eta, eps=eps, pi_H=pi_H)
        rows.append({
            "t": float(t),
            "dchi": float(d) if d is not None else None,
            "chi_0_at_t": float(chi_0_t),
            "max_share_at_t": float(max_share_t),
            "K_holds": bool(K_holds),
            "viable": bool(ok_v),
            "reason": "" if d is not None else "dchi_failed",
        })
    return rows


# ============================================================================
# Main pipeline
# ============================================================================

def run(n_economies: int = 50, output_dir: Path = HERE,
        homotopies: tuple[str, ...] = ("qH", "AHH")) -> dict:
    print(f"[gamma] Sampling {n_economies} K-economies...")
    pool = sample_K_economies(n_economies)
    print(f"[gamma] Got {len(pool)} K-economies in pool.")

    summary = {
        "n_economies": len(pool),
        "homotopies": list(homotopies),
        "K_thresholds": {"max_share": K_MAX_SHARE, "chi_0": K_CHI0_MIN},
        "t_grid": [float(t) for t in T_GRID],
    }
    paths_records = []

    for hname in homotopies:
        hfn = {"qH": homotopy_qH, "AHH": homotopy_AHH}[hname]
        n_signflip = 0
        n_K_break = 0
        n_K_break_then_recovery = 0  # K breaks but path still ends with dchi>0
        n_complete_traversal = 0
        n_path_with_NaN = 0
        min_dchi_seen = float("inf")
        any_sign_flip_examples = []

        for i, econ_dict in enumerate(pool):
            rows = traverse_path(econ_dict, hfn)
            dchi_values = [r["dchi"] for r in rows if r["dchi"] is not None]
            if len(dchi_values) < len(T_GRID):
                n_path_with_NaN += 1
            else:
                n_complete_traversal += 1

            signs = [np.sign(d) for d in dchi_values]
            sign_changed = (len(set(signs)) > 1) and (-1.0 in signs or 0.0 in signs)
            if sign_changed:
                n_signflip += 1
                if len(any_sign_flip_examples) < 3:
                    any_sign_flip_examples.append({
                        "econ_idx": i, "homotopy": hname,
                        "t_dchi_pairs": [(r["t"], r["dchi"]) for r in rows],
                    })

            K_along = [r["K_holds"] for r in rows]
            if not all(K_along):
                n_K_break += 1
                # End of path = K_holds and dchi>0?
                if rows[-1]["K_holds"] and rows[-1]["dchi"] is not None and rows[-1]["dchi"] > 0:
                    n_K_break_then_recovery += 1

            if dchi_values:
                min_dchi_seen = min(min_dchi_seen, float(min(dchi_values)))

            for r in rows:
                paths_records.append({
                    "homotopy": hname, "econ_idx": i, **r,
                })

        summary[hname] = {
            "n_signflip_paths": n_signflip,
            "n_K_break_paths": n_K_break,
            "n_K_break_then_recovery": n_K_break_then_recovery,
            "n_complete_traversal": n_complete_traversal,
            "n_path_with_NaN": n_path_with_NaN,
            "min_dchi_seen_along_paths": float(min_dchi_seen)
                if min_dchi_seen != float("inf") else None,
            "sign_flip_examples": any_sign_flip_examples,
        }
        print(f"  [{hname}] sign-flip={n_signflip}/{len(pool)}, "
              f"K-break={n_K_break}/{len(pool)}, "
              f"complete={n_complete_traversal}/{len(pool)}, "
              f"min_dchi={summary[hname]['min_dchi_seen_along_paths']}")

    # Persist results
    output_dir.mkdir(exist_ok=True)
    csv_path = output_dir / "04-frente-gamma-homotopy-paths.csv"
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "homotopy", "econ_idx", "t", "dchi", "chi_0_at_t",
            "max_share_at_t", "K_holds", "viable", "reason",
        ])
        w.writeheader()
        for row in paths_records:
            w.writerow(row)

    json_path = output_dir / "04-frente-gamma-homotopy-summary.json"
    with open(json_path, "w") as f:
        json.dump(summary, f, indent=2, default=str)

    print(f"\n[gamma] Wrote {csv_path}")
    print(f"[gamma] Wrote {json_path}")
    return summary


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, default=50)
    args = parser.parse_args()
    t0 = time.time()
    summary = run(n_economies=args.n)
    print(f"\n[gamma] DONE in {time.time() - t0:.1f}s")
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("qH", "AHH")}, indent=2))
    print("\n--- per-homotopy ---")
    for h in ("qH", "AHH"):
        if h in summary:
            print(f"\n{h}:")
            print(json.dumps({k: v for k, v in summary[h].items()
                              if k != "sign_flip_examples"}, indent=2))
