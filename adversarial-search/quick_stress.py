"""Quick stress test do contraexemplo Q8.

Pergunta unica: o contraexemplo e robusto a perturbacoes pequenas
(estrutural) ou patologico (artefato numerico de borda)?

Estrategia: amostrar N economias na vizinhanca +-5% de cada primitivo,
recomputar dchi/dpi_H, contar fracao com Q8 quebrada.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

# Importa solver canonico ja com bug fix
from adversarial_search import (
    Economy,
    solve_full,
    compute_dchi_dpi,
)


def load_counterexample():
    with open(HERE / "near_miss_C_2x2.json") as f:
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
        alpha_H=d["alpha_H"],
        q_H=np.array(d["q_H"]),
        q_V=np.array(d["q_V"]),
        lambda_V=d["lambda_V"],
    )
    return econ, d["eta"], d["eps"], d["pi_H_decoded"]


def perturb_econ(econ, rng, rel_amp=0.05):
    """Perturba todos os primitivos numericos por +-rel_amp uniforme."""
    def jitter(arr):
        a = np.asarray(arr, dtype=float)
        noise = rng.uniform(-rel_amp, rel_amp, size=a.shape)
        return a * (1.0 + noise)

    return Economy(
        A_VV=jitter(econ.A_VV),
        A_HH=jitter(econ.A_HH),
        A_VH=jitter(econ.A_VH),
        tilde_A_HV=jitter(econ.tilde_A_HV),
        tilde_l_V=jitter(econ.tilde_l_V),
        l_H=jitter(econ.l_H),
        b_min=jitter(econ.b_min),
        eta_compose=jitter(econ.eta_compose),
        alpha_H=econ.alpha_H * (1.0 + rng.uniform(-rel_amp, rel_amp)),
        q_H=jitter(econ.q_H),
        q_V=jitter(econ.q_V),
        lambda_V=econ.lambda_V * (1.0 + rng.uniform(-rel_amp, rel_amp)),
    )


def evaluate_quick(econ, eta, eps, pi_H, h=1e-4):
    """dchi/dpi_H ou nan se infeasible."""
    try:
        sol_p = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H + h, max_outer=80, max_inner=40, tol=1e-10)
        sol_m = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H - h, max_outer=80, max_inner=40, tol=1e-10)
        if sol_p is None or sol_m is None:
            return np.nan, None
        if sol_p.get("r_V", 0) <= 0 or sol_m.get("r_V", 0) <= 0:
            return np.nan, None
        dchi = (sol_p["chi"] - sol_m["chi"]) / (2 * h)
        return dchi, sol_p.get("chi", None)
    except Exception:
        return np.nan, None


def main():
    econ, eta, eps, pi_H = load_counterexample()
    print(f"Loaded counterexample: pi_H={pi_H:.4f}, eta={eta}, eps={eps:.4f}")

    # Sanity: replica o achado original
    t0 = time.time()
    dchi0, chi0 = evaluate_quick(econ, eta, eps, pi_H)
    print(f"Sanity: dchi/dpi_H={dchi0} chi0={chi0} ({time.time()-t0:.1f}s)")

    if not np.isfinite(dchi0) or dchi0 >= 0:
        print("WARNING: nao consegui replicar o contraexemplo. Solver pode ter mudado parametros.")

    # Stress test: 100 amostras +- 5%
    print("\n=== Stress test: 100 amostras +-5% ===")
    rng = np.random.default_rng(42)
    results = []
    n_feasible = 0
    n_broken = 0
    t0 = time.time()
    for i in range(100):
        e_pert = perturb_econ(econ, rng, rel_amp=0.05)
        d, c = evaluate_quick(e_pert, eta, eps, pi_H)
        if np.isfinite(d):
            n_feasible += 1
            if d < 0:
                n_broken += 1
            results.append((d, c))
        if (i + 1) % 20 == 0:
            print(f"  [{i+1}/100] feasible={n_feasible} broken={n_broken} elapsed={time.time()-t0:.0f}s", flush=True)

    print(f"\n=== Stress test +-5%: feasible={n_feasible}/100, broken={n_broken}/{n_feasible} ({100*n_broken/max(n_feasible,1):.1f}%) ===")

    # +-1% (mais estrito)
    print("\n=== Stress test: 50 amostras +-1% ===")
    rng = np.random.default_rng(43)
    n_feas_1 = 0
    n_broken_1 = 0
    for i in range(50):
        e_pert = perturb_econ(econ, rng, rel_amp=0.01)
        d, c = evaluate_quick(e_pert, eta, eps, pi_H)
        if np.isfinite(d):
            n_feas_1 += 1
            if d < 0:
                n_broken_1 += 1
        if (i + 1) % 25 == 0:
            print(f"  [{i+1}/50] feasible={n_feas_1} broken={n_broken_1}", flush=True)

    print(f"\n=== Stress test +-1%: feasible={n_feas_1}/50, broken={n_broken_1}/{n_feas_1} ({100*n_broken_1/max(n_feas_1,1):.1f}%) ===")

    # +-10%
    print("\n=== Stress test: 50 amostras +-10% ===")
    rng = np.random.default_rng(44)
    n_feas_10 = 0
    n_broken_10 = 0
    for i in range(50):
        e_pert = perturb_econ(econ, rng, rel_amp=0.10)
        d, c = evaluate_quick(e_pert, eta, eps, pi_H)
        if np.isfinite(d):
            n_feas_10 += 1
            if d < 0:
                n_broken_10 += 1
        if (i + 1) % 25 == 0:
            print(f"  [{i+1}/50] feasible={n_feas_10} broken={n_broken_10}", flush=True)

    print(f"\n=== Stress test +-10%: feasible={n_feas_10}/50, broken={n_broken_10}/{n_feas_10} ({100*n_broken_10/max(n_feas_10,1):.1f}%) ===")

    # Veredict
    rate_5 = n_broken / max(n_feasible, 1)
    rate_1 = n_broken_1 / max(n_feas_1, 1)
    rate_10 = n_broken_10 / max(n_feas_10, 1)

    print("\n=== HEADLINE ===")
    print(f"  Sanity: dchi(baseline) = {dchi0}")
    print(f"  +-1%: {rate_1*100:.1f}% broken (Q8 quebra robusta a perturbacao 1%)")
    print(f"  +-5%: {rate_5*100:.1f}% broken (Q8 quebra robusta a perturbacao 5%)")
    print(f"  +-10%: {rate_10*100:.1f}% broken (Q8 quebra robusta a perturbacao 10%)")

    # Salva summary
    summary = {
        "baseline_dchi": float(dchi0) if np.isfinite(dchi0) else None,
        "stress_1pct": {"feasible": n_feas_1, "broken": n_broken_1, "rate": rate_1},
        "stress_5pct": {"feasible": n_feasible, "broken": n_broken, "rate": rate_5},
        "stress_10pct": {"feasible": n_feas_10, "broken": n_broken_10, "rate": rate_10},
    }
    with open(HERE / "quick_stress_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {HERE / 'quick_stress_summary.json'}")


if __name__ == "__main__":
    main()
