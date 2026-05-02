"""Stress test of the Q8 counterexample found by adversarial search.

Question: is the counterexample structurally robust (genuine class of economies)
or pathological (numerical artifact in needle-thin region near infeasibility)?

Tests:
1. Component-wise neighborhood (delta in {±1%, ±5%, ±10%}) — keeps Q8 broken?
2. Resolved pi_H sweep with tighter solver — viability range?
3. n=3 analog construction — mechanism is vector-genuine or n=2-specific?
4. Monte-Carlo neighborhood sampling (1000 economies, ±20%) — island vs region?

Output:
- stress_test_neighborhood.csv  (Test 1 perturbations)
- stress_test_montecarlo.csv    (Test 4 MC samples)
- stress_test_pi_sweep.csv      (Test 2 sweep)
- plots/*.png
- stress-test-Q8.md             (memo, written separately)

Determinism: seed = 42 fixed.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
PLOTS = HERE / "plots"
PLOTS.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))

from adversarial_search import (  # noqa: E402
    Economy, solve_full, compute_dchi_dpi, viability_check,
)

SEED = 42
np.random.seed(SEED)


# ============================================================================
# Load contraexemplo
# ============================================================================

def load_economy_from_json(path: Path):
    with path.open() as f:
        p = json.load(f)
    econ = Economy(
        A_VV=np.array(p["A_VV"]),
        A_HH=np.array(p["A_HH"]),
        A_VH=np.array(p["A_VH"]),
        tilde_A_HV=np.array(p["tilde_A_HV"]),
        tilde_l_V=np.array(p["tilde_l_V"]),
        l_H=np.array(p["l_H"]),
        b_min=np.array(p["b_min"]),
        eta_compose=np.array(p["eta_compose"]),
        alpha_H=float(p["alpha_H"]),
        q_H=np.array(p["q_H"]),
        q_V=np.array(p["q_V"]),
        lambda_V=float(p["lambda_V"]),
    )
    return econ, float(p["eta"]), float(p["eps"]), float(p["pi_H_decoded"])


def recompute_qV(econ: Economy) -> Economy:
    """Material balance: q_V = (I - A_VV)^-1 A_VH q_H. Keeps consistency
    after perturbing A_VV, A_VH, or q_H."""
    nV = econ.A_VV.shape[0]
    try:
        q_V = np.linalg.solve(np.eye(nV) - econ.A_VV, econ.A_VH @ econ.q_H)
    except np.linalg.LinAlgError:
        return econ
    if (q_V <= 0).any() or not np.isfinite(q_V).all():
        return econ
    return replace(econ, q_V=q_V)


# ============================================================================
# Test 1: Component-wise neighborhood
# ============================================================================

def perturb_component(econ: Economy, name: str, idx, delta: float) -> Economy:
    """Apply relative delta to a single component. Recomputes q_V via material
    balance whenever A_VV, A_VH, or q_H is touched.

    idx: tuple/int for matrix entries; None for full vector/scalar
    """
    e = econ
    if name == "A_VV":
        i, j = idx
        new = e.A_VV.copy()
        new[i, j] *= (1.0 + delta)
        e = replace(e, A_VV=new)
        e = recompute_qV(e)
    elif name == "A_HH":
        i, j = idx
        new = e.A_HH.copy()
        new[i, j] *= (1.0 + delta)
        e = replace(e, A_HH=new)
    elif name == "A_VH":
        i, j = idx
        new = e.A_VH.copy()
        new[i, j] *= (1.0 + delta)
        e = replace(e, A_VH=new)
        e = recompute_qV(e)
    elif name == "tilde_A_HV":
        i, j = idx
        new = e.tilde_A_HV.copy()
        new[i, j] *= (1.0 + delta)
        e = replace(e, tilde_A_HV=new)
    elif name == "tilde_l_V":
        new = e.tilde_l_V.copy()
        new[idx] *= (1.0 + delta)
        e = replace(e, tilde_l_V=new)
    elif name == "l_H":
        new = e.l_H.copy()
        new[idx] *= (1.0 + delta)
        e = replace(e, l_H=new)
    elif name == "b_min":
        new = e.b_min.copy()
        new[idx] *= (1.0 + delta)
        e = replace(e, b_min=new)
    elif name == "eta_compose":
        new = e.eta_compose.copy()
        new[idx] *= (1.0 + delta)
        e = replace(e, eta_compose=new)
    elif name == "q_H":
        new = e.q_H.copy()
        new[idx] *= (1.0 + delta)
        e = replace(e, q_H=new)
        e = recompute_qV(e)
    elif name == "lambda_V":
        e = replace(e, lambda_V=e.lambda_V * (1.0 + delta))
    elif name == "alpha_H":
        e = replace(e, alpha_H=e.alpha_H * (1.0 + delta))
    else:
        raise ValueError(f"unknown {name}")
    return e


def enumerate_components(econ: Economy):
    """List all (name, idx, label) for component-wise perturbations."""
    out = []
    nV = econ.A_VV.shape[0]
    nH = econ.A_HH.shape[0]
    for i in range(nV):
        for j in range(nV):
            out.append(("A_VV", (i, j), f"A_VV[{i},{j}]"))
    for i in range(nH):
        for j in range(nH):
            out.append(("A_HH", (i, j), f"A_HH[{i},{j}]"))
    for i in range(nV):
        for j in range(nH):
            out.append(("A_VH", (i, j), f"A_VH[{i},{j}]"))
    for i in range(nH):
        for j in range(nV):
            out.append(("tilde_A_HV", (i, j), f"tilde_A_HV[{i},{j}]"))
    for i in range(nV):
        out.append(("tilde_l_V", i, f"tilde_l_V[{i}]"))
    for i in range(nH):
        out.append(("l_H", i, f"l_H[{i}]"))
    for i in range(nH):
        out.append(("b_min", i, f"b_min[{i}]"))
    for i in range(nH):
        out.append(("eta_compose", i, f"eta_compose[{i}]"))
    for i in range(nH):
        out.append(("q_H", i, f"q_H[{i}]"))
    out.append(("lambda_V", None, "lambda_V"))
    out.append(("alpha_H", None, "alpha_H"))
    return out


def safe_dchi(econ: Economy, eta: float, eps: float, pi_H: float,
              h: float = 1e-4):
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H,
                     max_outer=200, max_inner=100, tol=1e-12)
    if sol0 is None:
        return None, None
    dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=pi_H, h=h,
                                  max_outer=200, max_inner=100, tol=1e-12)
    return dchi, sol0


def test1_neighborhood(econ: Economy, eta: float, eps: float, pi_H: float):
    deltas = [-0.10, -0.05, -0.01, +0.01, +0.05, +0.10]
    components = enumerate_components(econ)
    print(f"\n=== Test 1: component-wise perturbations ({len(components)} components × {len(deltas)} deltas) ===")

    rows = []
    # Baseline
    dchi0, sol0 = safe_dchi(econ, eta, eps, pi_H)
    rows.append({
        "component": "BASELINE", "delta": 0.0, "dchi_dpi": dchi0,
        "chi0": sol0["chi"] if sol0 else None,
        "broken": dchi0 is not None and dchi0 < 0,
        "feasible": sol0 is not None,
    })
    print(f"  Baseline dchi/dpi_H = {dchi0}")

    n_per_delta = {d: {"total": 0, "broken": 0, "feasible": 0} for d in deltas}
    for name, idx, label in components:
        for d in deltas:
            try:
                econ_p = perturb_component(econ, name, idx, d)
            except Exception as e:
                rows.append({"component": label, "delta": d, "dchi_dpi": None,
                             "chi0": None, "broken": False, "feasible": False,
                             "error": str(e)})
                continue
            dchi, sol = safe_dchi(econ_p, eta, eps, pi_H)
            feasible = sol is not None and dchi is not None and np.isfinite(dchi)
            broken = feasible and dchi < 0
            n_per_delta[d]["total"] += 1
            if feasible:
                n_per_delta[d]["feasible"] += 1
            if broken:
                n_per_delta[d]["broken"] += 1
            rows.append({
                "component": label, "delta": d,
                "dchi_dpi": dchi if dchi is not None and np.isfinite(dchi) else None,
                "chi0": sol["chi"] if sol else None,
                "broken": broken,
                "feasible": feasible,
            })

    # Summary
    summary = {}
    for d in deltas:
        t = n_per_delta[d]
        summary[d] = {
            "total": t["total"],
            "feasible": t["feasible"],
            "broken": t["broken"],
            "frac_broken_of_total": t["broken"] / t["total"] if t["total"] else 0.0,
            "frac_broken_of_feasible": t["broken"] / t["feasible"] if t["feasible"] else 0.0,
        }
    return rows, summary


# ============================================================================
# Test 2: Resolved pi_H sweep with tighter solver
# ============================================================================

def test2_pi_sweep(econ: Economy, eta: float, eps: float):
    print("\n=== Test 2: pi_H sweep with max_outer=200, max_inner=100, tol=1e-12 ===")
    pi_grid = np.linspace(0.5, 0.99, 50)
    rows = []
    for pi_H in pi_grid:
        sol = solve_full(econ, eta=eta, eps=eps, pi_H=float(pi_H),
                        max_outer=200, max_inner=100, tol=1e-12)
        if sol is None:
            rows.append({"pi_H": float(pi_H), "chi": None, "feasible": False,
                         "Sigma_V": None, "Sigma_H": None,
                         "r_V": None, "r_H": None, "dchi_dpi": None})
            continue
        dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=float(pi_H),
                                      h=1e-5, max_outer=200, max_inner=100,
                                      tol=1e-12)
        rows.append({
            "pi_H": float(pi_H),
            "chi": float(sol["chi"]),
            "feasible": True,
            "Sigma_V": float(sol["Sigma_V"]),
            "Sigma_H": float(sol["Sigma_H"]),
            "r_V": float(sol["r_V"]),
            "r_H": float(sol["r_H"]),
            "dchi_dpi": float(dchi) if dchi is not None and np.isfinite(dchi) else None,
        })
    n_feasible = sum(1 for r in rows if r["feasible"])
    feasible_pis = [r["pi_H"] for r in rows if r["feasible"]]
    print(f"  feasible: {n_feasible}/{len(rows)}")
    if feasible_pis:
        print(f"  feasible pi_H range: [{min(feasible_pis):.3f}, {max(feasible_pis):.3f}]")
    # Also try wider range
    print("\n=== Test 2b: extended sweep [0.05, 0.99] ===")
    pi_grid_ext = np.linspace(0.05, 0.99, 50)
    rows_ext = []
    for pi_H in pi_grid_ext:
        sol = solve_full(econ, eta=eta, eps=eps, pi_H=float(pi_H),
                        max_outer=200, max_inner=100, tol=1e-12)
        feasible = sol is not None
        if feasible:
            chi_val = float(sol["chi"])
            dchi, _, _ = compute_dchi_dpi(econ, eta=eta, eps=eps, pi_H=float(pi_H),
                                          h=1e-5, max_outer=200, max_inner=100,
                                          tol=1e-12)
            dchi_val = float(dchi) if dchi is not None and np.isfinite(dchi) else None
        else:
            chi_val = None
            dchi_val = None
        rows_ext.append({
            "pi_H": float(pi_H), "chi": chi_val, "feasible": feasible,
            "dchi_dpi": dchi_val,
        })
    n_feasible_ext = sum(1 for r in rows_ext if r["feasible"])
    print(f"  feasible (ext): {n_feasible_ext}/{len(rows_ext)}")
    feasible_ext = [r["pi_H"] for r in rows_ext if r["feasible"]]
    if feasible_ext:
        print(f"  feasible pi_H range (ext): [{min(feasible_ext):.3f}, {max(feasible_ext):.3f}]")
    return rows, rows_ext


# ============================================================================
# Test 3: n=3 analog
# ============================================================================

def build_n3_analog(econ2: Economy, eta: float, eps: float, pi_H: float,
                     basket_pattern: str = "concentrated_1"):
    """Construct n_V=n_H=3 analog of the counterexample.

    Parameters
    ----------
    basket_pattern : str
        - 'concentrated_1': b_H = (0.5, 0.005, 0.005), all weight on good 1
        - 'concentrated_2': b_H = (0.005, 0.5, 0.005), all weight on good 2
        - 'two_thirds': b_H = (0.4, 0.1, 0.005), distributed but biased
    """
    rho_VV = 0.30
    rho_HH = 0.35
    lambda_V = 1.086
    alpha_H = 0.0202

    # A_VV: nearly diagonal with off-diagonal small (mimic 2x2 structure
    # where one V-sector dominates revenue).
    A_VV_raw = np.array([
        [0.001, 0.001, 0.001],
        [0.001, 0.30,  0.001],
        [0.001, 0.001, 0.30],
    ])
    rho_raw = float(np.max(np.abs(np.linalg.eigvals(A_VV_raw))).real)
    A_VV = A_VV_raw * (rho_VV / rho_raw)

    A_HH_raw = np.array([
        [0.005, 0.005, 0.005],
        [0.008, 0.35,  0.005],
        [0.005, 0.005, 0.35],
    ])
    rho_raw = float(np.max(np.abs(np.linalg.eigvals(A_HH_raw))).real)
    A_HH = A_HH_raw * (rho_HH / rho_raw)

    # Basket
    if basket_pattern == "concentrated_1":
        b_min = np.array([0.495, 0.0049, 0.0049])
    elif basket_pattern == "concentrated_2":
        b_min = np.array([0.0049, 0.495, 0.0049])
    elif basket_pattern == "two_thirds":
        b_min = np.array([0.40, 0.10, 0.005])
    else:
        raise ValueError(basket_pattern)

    # A_VH: V sector 1 dominates production of basket-dominant H good
    # (mirrors 2x2 where a_VH[0,0] = 1.50 and others tiny)
    if basket_pattern == "concentrated_1":
        A_VH = np.array([
            [1.50,  6e-5, 6e-5],
            [9e-7,  9e-4, 9e-7],
            [9e-7,  9e-7, 9e-4],
        ])
    elif basket_pattern == "concentrated_2":
        A_VH = np.array([
            [6e-5, 1.50,  6e-5],
            [9e-4, 9e-7,  9e-7],
            [9e-7, 9e-7,  9e-4],
        ])
    else:  # two_thirds
        A_VH = np.array([
            [1.20, 0.30,  6e-5],
            [9e-7, 9e-4,  9e-7],
            [9e-7, 9e-7,  9e-4],
        ])

    # tilde_A_HV: column for V-1 boosted (penalty on V when basket grows)
    if basket_pattern == "concentrated_1":
        tilde_A_HV = np.array([
            [0.026, 1.9e-6, 1.9e-6],
            [0.10,  3.4e-4, 3.4e-4],
            [0.10,  3.4e-4, 3.4e-4],
        ])
    elif basket_pattern == "concentrated_2":
        tilde_A_HV = np.array([
            [1.9e-6, 0.026, 1.9e-6],
            [3.4e-4, 0.10,  3.4e-4],
            [3.4e-4, 0.10,  3.4e-4],
        ])
    else:
        tilde_A_HV = np.array([
            [0.026, 0.005, 1.9e-6],
            [0.10,  0.05,  3.4e-4],
            [0.10,  0.05,  3.4e-4],
        ])

    tilde_l_V = np.array([0.245, 0.55, 0.55])
    l_H = np.array([1.42, 0.10, 0.10])
    eta_compose = np.array([1.0, 1.0, 1.0])
    q_H = np.array([1.47, 0.50, 0.50])
    q_V = np.linalg.solve(np.eye(3) - A_VV, A_VH @ q_H)

    econ3 = Economy(
        A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
        tilde_l_V=tilde_l_V, l_H=l_H, b_min=b_min, eta_compose=eta_compose,
        alpha_H=alpha_H, q_H=q_H, q_V=q_V, lambda_V=lambda_V,
    )
    return econ3


def test3_n3_analog(eta: float, eps: float, pi_H: float):
    print("\n=== Test 3: n=3 analog construction ===")
    results = []
    for pattern in ["concentrated_1", "concentrated_2", "two_thirds"]:
        econ3 = build_n3_analog(None, eta, eps, pi_H, basket_pattern=pattern)
        # Test viability
        sol0 = solve_full(econ3, eta=eta, eps=eps, pi_H=pi_H,
                         max_outer=200, max_inner=100, tol=1e-12)
        if sol0 is None:
            print(f"  [{pattern}] BASELINE INFEASIBLE")
            results.append({"pattern": pattern, "feasible": False,
                            "chi0": None, "dchi_dpi": None,
                            "Sigma_V": None, "Sigma_H": None,
                            "r_V": None, "r_H": None})
            continue
        dchi, _, _ = compute_dchi_dpi(econ3, eta=eta, eps=eps, pi_H=pi_H,
                                      h=1e-4, max_outer=200, max_inner=100,
                                      tol=1e-12)
        # Sweep pi_H
        n_feas_sweep = 0
        sweep_neg = 0
        for pH in np.linspace(0.5, 0.99, 25):
            s = solve_full(econ3, eta=eta, eps=eps, pi_H=float(pH),
                          max_outer=200, max_inner=100, tol=1e-12)
            if s is not None:
                n_feas_sweep += 1
                d, _, _ = compute_dchi_dpi(econ3, eta=eta, eps=eps,
                                            pi_H=float(pH), h=1e-5,
                                            max_outer=200, max_inner=100,
                                            tol=1e-12)
                if d is not None and np.isfinite(d) and d < 0:
                    sweep_neg += 1
        results.append({
            "pattern": pattern,
            "feasible": True,
            "chi0": float(sol0["chi"]),
            "dchi_dpi": float(dchi) if dchi is not None and np.isfinite(dchi) else None,
            "Sigma_V": float(sol0["Sigma_V"]),
            "Sigma_H": float(sol0["Sigma_H"]),
            "r_V": float(sol0["r_V"]),
            "r_H": float(sol0["r_H"]),
            "broken": dchi is not None and np.isfinite(dchi) and dchi < 0,
            "n_feasible_sweep": n_feas_sweep,
            "n_negative_sweep": sweep_neg,
        })
        d_str = f"{dchi:.4e}" if dchi is not None and np.isfinite(dchi) else "None"
        print(f"  [{pattern}] chi0={sol0['chi']:.4f} dchi={d_str} "
              f"sweep feas {n_feas_sweep}/25, neg {sweep_neg}/25")
    return results


# ============================================================================
# Test 4: Monte Carlo ±20% neighborhood
# ============================================================================

def test4_montecarlo(econ: Economy, eta: float, eps: float, pi_H: float,
                     n_samples: int = 1000, rel_amp: float = 0.20,
                     seed: int = SEED):
    print(f"\n=== Test 4: Monte Carlo ±{rel_amp*100:.0f}% neighborhood (n={n_samples}) ===")
    rng = np.random.default_rng(seed)
    components = enumerate_components(econ)

    rows = []
    n_feasible = 0
    n_broken = 0
    for k in range(n_samples):
        e = econ
        for name, idx, _label in components:
            d = float(rng.uniform(-rel_amp, rel_amp))
            try:
                e = perturb_component(e, name, idx, d)
            except Exception:
                e = None
                break
        if e is None:
            rows.append({"sample": k, "feasible": False, "chi0": None,
                         "dchi_dpi": None, "broken": False})
            continue
        dchi, sol = safe_dchi(e, eta, eps, pi_H)
        feasible = sol is not None and dchi is not None and np.isfinite(dchi)
        broken = feasible and dchi < 0
        if feasible:
            n_feasible += 1
        if broken:
            n_broken += 1
        rows.append({
            "sample": k,
            "feasible": feasible,
            "chi0": float(sol["chi"]) if sol else None,
            "dchi_dpi": float(dchi) if feasible else None,
            "broken": broken,
        })
    print(f"  feasible: {n_feasible}/{n_samples} ({100*n_feasible/n_samples:.1f}%)")
    print(f"  broken (dchi<0): {n_broken}/{n_samples} ({100*n_broken/n_samples:.1f}% of total, "
          f"{100*n_broken/n_feasible if n_feasible else 0:.1f}% of feasible)")
    return rows


# ============================================================================
# Plots
# ============================================================================

def plot_pi_sweep(rows, rows_ext, out_path: Path):
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    feas = [(r["pi_H"], r["chi"]) for r in rows_ext if r["feasible"]]
    infeas = [r["pi_H"] for r in rows_ext if not r["feasible"]]
    if feas:
        xs, ys = zip(*feas)
        axes[0].plot(xs, ys, "o-", label="chi (feasible)", color="tab:blue")
    for x in infeas:
        axes[0].axvline(x, color="lightgray", lw=0.5)
    axes[0].set_xlabel("pi_H")
    axes[0].set_ylabel("chi")
    axes[0].set_title("Test 2b: chi(pi_H), extended sweep [0.05, 0.99]")
    axes[0].axhline(0, color="k", lw=0.5)
    axes[0].grid(True, alpha=0.3)
    axes[0].legend()

    feas2 = [(r["pi_H"], r["dchi_dpi"]) for r in rows_ext
             if r["feasible"] and r["dchi_dpi"] is not None]
    if feas2:
        xs, ys = zip(*feas2)
        axes[1].plot(xs, ys, "o-", label="dchi/dpi_H", color="tab:red")
    axes[1].axhline(0, color="k", lw=0.5)
    axes[1].set_xlabel("pi_H")
    axes[1].set_ylabel("dchi/dpi_H")
    axes[1].set_title("dchi/dpi_H(pi_H) — Q8 broken if <0")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend()

    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


def plot_neighborhood(rows, out_path: Path):
    deltas = sorted({r["delta"] for r in rows
                     if r["delta"] != 0 and r["dchi_dpi"] is not None})
    by_delta = {d: [] for d in deltas}
    for r in rows:
        if r["delta"] in by_delta and r["dchi_dpi"] is not None:
            by_delta[r["delta"]].append(r["dchi_dpi"])

    fig, ax = plt.subplots(figsize=(10, 5))
    for d in deltas:
        vals = by_delta[d]
        if not vals:
            continue
        ax.scatter([d] * len(vals), vals, alpha=0.7, label=f"d={d:+.2f}")
    ax.axhline(0, color="k", lw=0.5)
    base_dchi = next((r["dchi_dpi"] for r in rows if r["component"] == "BASELINE"), None)
    if base_dchi is not None:
        ax.axhline(base_dchi, color="r", ls="--", lw=0.5, label=f"baseline={base_dchi:.2f}")
    ax.set_xlabel("relative perturbation delta")
    ax.set_ylabel("dchi/dpi_H")
    ax.set_title("Test 1: component-wise perturbation neighborhood")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


def plot_montecarlo(rows, out_path: Path):
    feas = [(r["chi0"], r["dchi_dpi"]) for r in rows if r["feasible"]]
    if not feas:
        return
    chis, dchis = zip(*feas)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    colors = ["tab:red" if d < 0 else "tab:blue" for d in dchis]
    axes[0].scatter(chis, dchis, c=colors, alpha=0.5, s=15)
    axes[0].axhline(0, color="k", lw=0.5)
    axes[0].set_xlabel("chi0")
    axes[0].set_ylabel("dchi/dpi_H")
    axes[0].set_title("Test 4: chi0 vs dchi/dpi_H, ±20% MC neighborhood\n(red=Q8 broken, blue=Q8 holds)")
    axes[0].grid(True, alpha=0.3)

    axes[1].hist(dchis, bins=40, alpha=0.7, color="tab:purple")
    axes[1].axvline(0, color="k", lw=1)
    axes[1].set_xlabel("dchi/dpi_H")
    axes[1].set_ylabel("count (feasible MC samples)")
    axes[1].set_title("Distribution of dchi/dpi_H")
    axes[1].grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


# ============================================================================
# Main
# ============================================================================

def main():
    json_path = HERE / "near_miss_C_2x2.json"
    econ, eta, eps, pi_H = load_economy_from_json(json_path)
    print(f"Loaded counterexample: pi_H={pi_H:.4f}, eta={eta}, eps={eps:.4f}")

    # SANITY
    dchi0, sol0 = safe_dchi(econ, eta, eps, pi_H)
    print(f"Sanity: chi={sol0['chi']:.6f}, dchi/dpi_H={dchi0:.6f} "
          f"(expected ≈ -2.31)")

    # Pre-compute viability flag
    ok, vinfo = viability_check(econ, eta, eps)
    print(f"Viability check on counterexample: ok={ok}, info={vinfo}")

    # Test 2 first (advisor's recommendation: pi sweep is the decisive test)
    sweep_rows, sweep_ext_rows = test2_pi_sweep(econ, eta, eps)

    # Test 1
    n_rows, n_summary = test1_neighborhood(econ, eta, eps, pi_H)

    # Test 4 (MC)
    mc_rows = test4_montecarlo(econ, eta, eps, pi_H, n_samples=1000, rel_amp=0.20)

    # Test 3 (n=3)
    n3_results = test3_n3_analog(eta, eps, pi_H)

    # ===== Save outputs =====
    # CSV: neighborhood
    csv_path = HERE / "stress_test_neighborhood.csv"
    with csv_path.open("w", newline="") as f:
        keys = ["component", "delta", "dchi_dpi", "chi0", "broken", "feasible"]
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in n_rows:
            w.writerow(r)
    print(f"\nWrote {csv_path}")

    # CSV: pi sweep
    csv_path = HERE / "stress_test_pi_sweep.csv"
    with csv_path.open("w", newline="") as f:
        keys = ["pi_H", "chi", "feasible", "Sigma_V", "Sigma_H", "r_V", "r_H", "dchi_dpi"]
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in sweep_rows + sweep_ext_rows:
            w.writerow(r)
    print(f"Wrote {csv_path}")

    # CSV: MC
    csv_path = HERE / "stress_test_montecarlo.csv"
    with csv_path.open("w", newline="") as f:
        keys = ["sample", "feasible", "chi0", "dchi_dpi", "broken"]
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in mc_rows:
            w.writerow(r)
    print(f"Wrote {csv_path}")

    # JSON: summary
    summary = {
        "sanity_check": {
            "dchi_dpi_expected": -2.308,
            "dchi_dpi_observed": dchi0,
            "chi0": sol0["chi"],
            "viability_check_passes": ok,
            "viability_info": vinfo,
        },
        "test1_summary": {str(k): v for k, v in n_summary.items()},
        "test2_resolved_sweep": {
            "n_feasible_in_05_099": sum(1 for r in sweep_rows if r["feasible"]),
            "n_total": len(sweep_rows),
            "n_feasible_in_005_099": sum(1 for r in sweep_ext_rows if r["feasible"]),
            "feasible_pi_range": (
                [min(r["pi_H"] for r in sweep_ext_rows if r["feasible"]),
                 max(r["pi_H"] for r in sweep_ext_rows if r["feasible"])]
                if any(r["feasible"] for r in sweep_ext_rows) else None
            ),
        },
        "test3_n3_results": n3_results,
        "test4_mc": {
            "n_samples": len(mc_rows),
            "n_feasible": sum(1 for r in mc_rows if r["feasible"]),
            "n_broken": sum(1 for r in mc_rows if r["broken"]),
            "frac_feasible": sum(1 for r in mc_rows if r["feasible"]) / len(mc_rows),
            "frac_broken_of_total": sum(1 for r in mc_rows if r["broken"]) / len(mc_rows),
            "frac_broken_of_feasible": (
                sum(1 for r in mc_rows if r["broken"])
                / max(1, sum(1 for r in mc_rows if r["feasible"]))
            ),
        },
    }
    with (HERE / "stress_test_summary.json").open("w") as f:
        json.dump(summary, f, indent=2, default=str)
    print(f"Wrote {HERE / 'stress_test_summary.json'}")

    # Plots
    plot_pi_sweep(sweep_rows, sweep_ext_rows, PLOTS / "test2_pi_sweep.png")
    plot_neighborhood(n_rows, PLOTS / "test1_neighborhood.png")
    plot_montecarlo(mc_rows, PLOTS / "test4_mc.png")
    print(f"Wrote plots to {PLOTS}")

    # Print headlines
    print("\n=== HEADLINES ===")
    print(f"Test 2 feasible (resolved): {summary['test2_resolved_sweep']['n_feasible_in_05_099']}/50 in [0.5,0.99]; "
          f"{summary['test2_resolved_sweep']['n_feasible_in_005_099']}/50 in [0.05,0.99]")
    print(f"Test 1 ±5%: {n_summary[0.05]['frac_broken_of_total']*100:.1f}% broken of total, "
          f"{n_summary[0.05]['frac_broken_of_feasible']*100:.1f}% of feasible")
    print(f"Test 1 ±10%: {n_summary[0.10]['frac_broken_of_total']*100:.1f}% broken of total, "
          f"{n_summary[0.10]['frac_broken_of_feasible']*100:.1f}% of feasible")
    print(f"Test 4 MC ±20%: {summary['test4_mc']['frac_broken_of_total']*100:.1f}% broken / total, "
          f"{summary['test4_mc']['frac_broken_of_feasible']*100:.1f}% of feasible")
    n3_broken = sum(1 for r in n3_results if r.get("broken"))
    n3_feas = sum(1 for r in n3_results if r.get("feasible"))
    print(f"Test 3 n=3: {n3_broken}/{len(n3_results)} patterns break Q8, {n3_feas}/{len(n3_results)} feasible")


if __name__ == "__main__":
    main()
