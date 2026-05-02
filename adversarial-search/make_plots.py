"""
Plots para o adversarial search:
- dchi_dpi_distribution.pdf: histograma da distribuicao adversarial vs uniforme
- search_convergence.pdf: convergencia do best-so-far por algoritmo/cenario
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent


def load_csv(path: Path) -> list[dict]:
    if not path.exists():
        return []
    rows = []
    with path.open() as f:
        rd = csv.DictReader(f)
        for r in rd:
            rows.append(r)
    return rows


def to_float(x, default=np.nan):
    try:
        return float(x)
    except (ValueError, TypeError):
        return default


def main():
    extreme = load_csv(HERE / "extreme_economies.csv")
    uniform = load_csv(HERE / "uniform_baseline.csv")
    traj = load_csv(HERE / "search_trajectory.csv")

    if extreme:
        print(f"extreme_economies: {len(extreme)} rows")
    if uniform:
        print(f"uniform_baseline: {len(uniform)} rows")
    if traj:
        print(f"search_trajectory: {len(traj)} rows")

    # ------------------------------------------------------------------
    # Plot 1: distribution dchi/dpi - adversarial vs uniform
    # ------------------------------------------------------------------
    scenarios = sorted({r['scenario'] for r in extreme}.union({r['scenario'] for r in uniform}))
    if not scenarios:
        scenarios = ['A', 'B', 'C', 'D']

    fig, axes = plt.subplots(len(scenarios), 1, figsize=(8, 3 * len(scenarios)),
                              sharex=False)
    if len(scenarios) == 1:
        axes = [axes]
    for ax, sc in zip(axes, scenarios):
        adv_objs = [to_float(r['obj']) for r in extreme if r['scenario'] == sc]
        adv_objs = [v for v in adv_objs if np.isfinite(v) and v < 1e5]
        uni_objs = [to_float(r['obj']) for r in uniform if r['scenario'] == sc]
        uni_objs = [v for v in uni_objs if np.isfinite(v) and v < 1e5]

        bins = np.linspace(
            min((min(adv_objs) if adv_objs else 0), (min(uni_objs) if uni_objs else 0)) - 0.05,
            max((max(adv_objs) if adv_objs else 1), (max(uni_objs) if uni_objs else 1)) + 0.05,
            40,
        )
        if uni_objs:
            ax.hist(uni_objs, bins=bins, color='steelblue', alpha=0.5, label=f'uniform (N={len(uni_objs)})')
        if adv_objs:
            ax.hist(adv_objs, bins=bins, color='crimson', alpha=0.7,
                    label=f'adversarial best (N={len(adv_objs)})')
        ax.axvline(0, color='black', lw=1)
        ax.set_xlabel(r'$\partial \chi / \partial \pi_H$')
        ax.set_ylabel('count')
        ax.set_title(f'Scenario {sc}')
        ax.legend(loc='upper right', fontsize=9)
        ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(HERE / "dchi_dpi_distribution.pdf", bbox_inches='tight')
    print(f"Saved {HERE / 'dchi_dpi_distribution.pdf'}")

    # ------------------------------------------------------------------
    # Plot 2: convergence
    # ------------------------------------------------------------------
    fig2, axes2 = plt.subplots(2, 2, figsize=(11, 8), sharey=False)
    axes2 = axes2.flatten()
    for ax, sc in zip(axes2, ['A', 'B', 'C', 'D']):
        rows = [r for r in traj if r['scenario'] == sc]
        if not rows:
            ax.text(0.5, 0.5, f'No data for {sc}', transform=ax.transAxes, ha='center')
            ax.set_title(f'Scenario {sc}')
            continue
        # Group by run
        runs = {}
        for r in rows:
            key = (r['n_V'], r['n_H'], r['strategy'], r['restart'])
            runs.setdefault(key, []).append(r)
        # Plot best_obj over n_evals per run
        for k, lines in runs.items():
            n_V, n_H, strat, rst = k
            xs = [int(r['n_evals']) for r in lines]
            ys = [to_float(r['best_obj']) for r in lines]
            ys = [y if y < 1e5 else np.nan for y in ys]
            ax.plot(xs, ys, alpha=0.4, label=f'n=({n_V},{n_H}) {strat[:8]}.{rst}')
        ax.axhline(0, color='black', lw=1)
        ax.set_xlabel('n_evals')
        ax.set_ylabel('best_obj (= dchi/dpi_H)')
        ax.set_title(f'Scenario {sc}')
        ax.set_yscale('symlog', linthresh=0.001)
        ax.grid(True, alpha=0.3)
    fig2.tight_layout()
    fig2.savefig(HERE / "search_convergence.pdf", bbox_inches='tight')
    print(f"Saved {HERE / 'search_convergence.pdf'}")


if __name__ == "__main__":
    main()
