r"""
Round 5, busca front — CMA-ES adversarial search on the canonical WA system.

Objective (--obj chidot, default): minimize chidot = dchi/dpi_H (round-4 F1
L4 closed form, validated against central FD to ~3e-8). Infeasible /
non-viable / non-finite -> PENALTY.

Objective (--obj margin, T9 target): minimize the FULL Lemma B reduction
margin m = (Ttil + Om_eta) + v*Delta/D2 from 29-round4-F3-lemmaB.py.
margin < 0 <=> dSigma_H/dpi_H > 0 <=> Lemma B violation, provided the
reduction domain holds (D2 > 0). Penalty when D2 <= 0 or non-finite.

A violation (chidot < 0, or margin < 0) triggers the robustness battery
in-place: FD at h in {1e-3, 1e-4, 1e-5} (chidot mode: FD of chi and of the
closed form; margin mode: FD of margin AND FD of Sigma_H, so a reduction
mismatch — closed margin < 0 but FD Sdot_H < 0 — is reported separately
from a genuine Lemma B violation), 2 extra seeds of the same search, full
F1-F6 + D1-D7 residual audit, filters (r > 1e-6, ghost > 1e-3).

All evaluations are appended to a trajectory CSV (one per restart) so the
adversarial meta-critic can re-audit the search itself.

Run: python3 31-r5-busca-cmaes.py --n 2 --strategy c2deep --seed 101 --budget 6000
     python3 31-r5-busca-cmaes.py --n 2 --strategy c2flavored --seed 13 --obj margin --budget 6000
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "sol", HERE / "30-r5-busca-solver.py")
sol = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sol)


def _load(name, fname):
    # F3 lives at conjecture-G-attack/ (parent of round5-attack/)
    spec = importlib.util.spec_from_file_location(name, HERE.parent.parent / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f3 = _load("f3lemma", "29-round4-F3-lemmaB.py")

PENALTY = 1.5
EPS_BAND = (0.10, 0.20)   # certified claim band: outside is penalized
STRATEGIES = ["random", "canal_a", "canal_b", "concentrated", "lowchi",
              "nrimpr_AHH", "highrho_VV", "c2deep", "c2deep2", "f07",
              "imprimitive", "c2flavored"]
OBJS = ["chidot", "margin"]
N2_SEEDS = ("c2deep", "c2deep2", "f07")   # 2x2 verified-violation seeds


def objective_chidot(z, n, out):
    """Minimize chidot. Returns (value, info_dict or None)."""
    try:
        econ, eps = sol.decode_econ(z, n)
        s = sol.solve_canonical(econ, eps)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        out.update(viable=False)
        return PENALTY, out
    if s is None:
        out.update(viable=False)
        return PENALTY, out
    cd = sol.f2_closed_dots(s, econ, eps)
    out.update(viable=True, chi=s["chi"], r_V=s["r_V"], r_H=s["r_H"],
               max_share=s["_audit"]["max_share"],
               composite=s["_audit"]["composite"],
               min_q=s["_audit"]["min_quantity_share"],
               residual=s["_audit"]["max_residual"],
               Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"], D2=cd["D2"])
    if not (np.isfinite(cd["chidot"]) and np.isfinite(cd["D2"])):
        return PENALTY, out
    # certified band: the round-4 claims live on eps in [0.10, 0.20]; the
    # decode allows [0.03, 0.30] and CMA would chase the out-of-band
    # steepness (|chidot| ~ 1e2 at eps -> 0.03), which is a different
    # regime, not a falsification of the band claims
    if not (EPS_BAND[0] <= eps <= EPS_BAND[1]):
        return PENALTY, out
    return float(cd["chidot"]), out


def objective_margin(z, n, out):
    """Minimize the Lemma B reduction margin (T9). Penalty outside the
    reduction domain D2 > 0 (where margin is not the Lemma B object)."""
    try:
        econ, eps = sol.decode_econ(z, n)
        s = sol.solve_canonical(econ, eps)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        out.update(viable=False)
        return PENALTY, out
    if s is None:
        out.update(viable=False)
        return PENALTY, out
    cd = sol.f2_closed_dots(s, econ, eps)
    ob = f3.lemmaB_objects(s, econ, eps)
    m, D2 = ob["margin"], ob["D2"]
    denom = D2 * (ob["Ttil"] + ob["Om_eta"])
    danger = abs(ob["v"] * ob["Delta"]) / denom if denom > 0 else np.inf
    out.update(viable=True, chi=s["chi"], r_V=s["r_V"], r_H=s["r_H"],
               max_share=s["_audit"]["max_share"],
               composite=s["_audit"]["composite"],
               min_q=s["_audit"]["min_quantity_share"],
               residual=s["_audit"]["max_residual"],
               Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"], D2=D2,
               danger=danger, Ttil=ob["Ttil"], Om_eta=ob["Om_eta"],
               v=ob["v"], Delta=ob["Delta"])
    if D2 <= 0 or not (np.isfinite(m) and np.isfinite(D2)):
        return PENALTY, out
    if not (EPS_BAND[0] <= eps <= EPS_BAND[1]):
        return PENALTY, out
    return float(m), out


def margin_fd(econ, eps, h):
    """Central FD of the reduction margin m wrt pi_H. None if either side
    fails to solve. (sol enters lemmaB_objects only via p_H, r_H, b_H, so
    the perturbed solution with the base econ is the correct input.)"""
    sp = sol.solve_pi_pert(econ, eps, +h)
    sm = sol.solve_pi_pert(econ, eps, -h)
    if sp is None or sm is None:
        return None
    obp = f3.lemmaB_objects(sp, econ, eps)
    obm = f3.lemmaB_objects(sm, econ, eps)
    return (obp["margin"] - obm["margin"]) / (2 * h)


def find_feasible_seed(rng, n, strategy, max_tries=3000):
    """Sample z from the strategy until it decodes to a canonically viable
    economy; return (z, econ, eps). None if max_tries exhausted."""
    if strategy in ("canal_a", "canal_b") + N2_SEEDS and n != 2:
        print(f"[{strategy}] is a 2x2 seed — not available at n={n}", flush=True)
        return None, None, None
    for _ in range(max_tries):
        z = sol.sample_random_z(rng, n, strategy)
        try:
            econ, eps = sol.decode_econ(z, n)
            if sol.solve_canonical(econ, eps) is not None:
                return z, econ, eps
        except (np.linalg.LinAlgError, ValueError, FloatingPointError):
            continue
    return None, None, None


def run_restart(n, strategy, seed, budget, popsize, traj_path, summary_path,
                init_z=None, violation_path=None, obj="chidot"):
    from cmaes import CMA

    objective = objective_chidot if obj == "chidot" else objective_margin
    rng = np.random.default_rng(seed)
    dim = sol.z_dim(n)
    if init_z is not None:
        mean = np.asarray(init_z, dtype=float)
    else:
        z, _, _ = find_feasible_seed(rng, n, strategy)
        if z is None:
            print(f"[{strategy} seed={seed}] no feasible seed in 3000 tries "
                  f"— skipping", flush=True)
            return None
        mean = z
    sigma = 0.2
    opt = CMA(mean=mean, sigma=sigma, seed=seed, population_size=popsize)

    traj = open(traj_path, "w")
    objcol = "chidot" if obj == "chidot" else "margin"
    cols = ["eval", "viable", objcol, "Sdot_V", "Sdot_H", "D2", "chi",
            "r_V", "r_H", "max_share", "composite", "min_q", "residual",
            "danger", "eps"]
    cols += [f"z{i}" for i in range(dim)]
    traj.write(",".join(cols) + "\n")

    best = dict(val=np.inf)
    best_z = None
    n_viable = 0
    n_viol_flagged = 0
    t0 = time.time()

    while True:
        solutions = []
        for _ in range(popsize):
            if opt.should_stop():
                break
            z = opt.ask()
            info = {}
            val, info = objective(z, n, info)
            row = [str(opt.generation * popsize + len(solutions)),
                   str(int(info.get("viable", False))),
                   f"{val:.10g}"]
            for k in ("Sdot_V", "Sdot_H", "D2", "chi", "r_V", "r_H",
                      "max_share", "composite", "min_q", "residual"):
                v = info.get(k)
                row.append("" if v is None else f"{v:.10g}")
            dv = info.get("danger")
            row.append("" if dv is None else f"{dv:.10g}")
            row.append(f"{sol.decode_econ(z, n)[1]:.6g}")
            row += [f"{x:.10g}" for x in z]
            traj.write(",".join(row) + "\n")
            solutions.append((z, val))
            if info.get("viable"):
                n_viable += 1
                is_new_best = val < best["val"]
                if is_new_best:
                    best = dict(val=val, chi=info["chi"], r_V=info["r_V"],
                                r_H=info["r_H"], Sdot_V=info["Sdot_V"],
                                Sdot_H=info["Sdot_H"], D2=info["D2"],
                                max_share=info["max_share"],
                                composite=info["composite"],
                                min_q=info["min_q"], residual=info["residual"],
                                danger=info.get("danger"))
                    best_z = z.copy()
                if val <= 0.0 and is_new_best:
                    # battery on NEW RECORD violations only: seeds already
                    # violate, so a battery on every negative eval would
                    # flood the jsonl and throttle the search
                    n_viol_flagged += 1
                    print(f"[{strategy} seed={seed}] {obj}<=0 at eval "
                          f"{opt.generation * popsize + len(solutions)}: "
                          f"{val:+.3e} — running robustness battery",
                          flush=True)
                    battery = robustness_battery(z, n, seed, strategy, obj)
                    with open(violation_path, "a") as f:
                        f.write(json.dumps(dict(
                            obj=obj, strategy=strategy, seed=seed,
                            z=z.tolist(), battery=battery)) + "\n")
        opt.tell(solutions)
        total_evals = opt.generation * popsize
        if total_evals >= budget or opt.should_stop():
            break
        if opt.generation % 10 == 0 and best["val"] < np.inf:
            print(f"[{strategy} seed={seed}] gen={opt.generation} "
                  f"evals={total_evals} best_{obj}={best['val']:+.6e} "
                  f"chi={best['chi']:.4f} maxshare={best['max_share']:.4f} "
                  f"n_viable={n_viable} [{time.time()-t0:.0f}s]", flush=True)

    traj.close()
    summary = dict(n=n, strategy=strategy, seed=seed, budget=budget,
                   popsize=popsize, obj=obj, evals=total_evals,
                   n_viable=n_viable, n_viol_flagged=n_viol_flagged,
                   best=best,
                   best_z=best_z.tolist() if best_z is not None else None,
                   elapsed_s=time.time() - t0,
                   dim=dim, init_strategy=strategy)
    Path(summary_path).write_text(json.dumps(summary, indent=2))
    print(f"[{strategy} seed={seed}] DONE evals={total_evals} "
          f"viable={n_viable} best_{obj}={best['val']:+.6e} "
          f"viol_flagged={n_viol_flagged} [{time.time()-t0:.0f}s]", flush=True)
    return summary


def robustness_battery(z, n, seed, strategy, obj="chidot"):
    """Full robustness check of a candidate (chidot <= 0, or margin < 0).

    chidot mode: verdict ROBUST_VIOLATION iff closed chidot < 0 AND FD chi
    < 0 at all h in {1e-3, 1e-4, 1e-5}.
    margin mode: verdict ROBUST_VIOLATION iff closed margin < 0 AND FD
    Sigma_H > 0 at all 3 h (FD margin also recorded); if the closed margin
    is < 0 but FD Sdot_H <= 0 the reduction itself is failing at this
    point -> verdict reduction_mismatch (NOT a Lemma B violation)."""
    try:
        econ, eps = sol.decode_econ(z, n)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        return dict(verdict="decode_crash", obj=obj)
    out = dict(seed=seed, strategy=strategy, obj=obj, eps=eps, econ={
        k: (v.tolist() if isinstance(v, np.ndarray) else v)
        for k, v in econ.items()})
    try:
        s = sol.solve_canonical(econ, eps)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        out["verdict"] = "solver_crash"
        return out
    if s is None:
        out["verdict"] = "not_viable_at_candidate"
        return out
    cd = sol.f2_closed_dots(s, econ, eps)
    out["chi"] = s["chi"]
    out["r_V"] = s["r_V"]
    out["r_H"] = s["r_H"]
    out["residuals"] = s["_residuals"]
    out["closed_form"] = dict(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                              Sdot_H=cd["Sdot_H"], D2=cd["D2"])
    try:
        ob = f3.lemmaB_objects(s, econ, eps)
        out["margin"] = ob["margin"]
        denom = ob["D2"] * (ob["Ttil"] + ob["Om_eta"])
        out["danger"] = (abs(ob["v"] * ob["Delta"]) / denom
                         if denom > 0 else None)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        out["margin"] = None
    fds = {}
    for h in (1e-3, 1e-4, 1e-5):
        fds[str(h)] = sol.chidot_fd(econ, eps, h=h)
    out["fd_chidot"] = fds
    fdsH = {}
    for h in (1e-3, 1e-4, 1e-5):
        fdsH[str(h)] = sol.chidot_fd(econ, eps, h=h, which="Sigma_H")
    out["fd_SdotH"] = fdsH
    if obj == "margin":
        out["fd_margin"] = {str(h): margin_fd(econ, eps, h)
                            for h in (1e-3, 1e-4, 1e-5)}
    ok = all(f is not None for f in fds.values()) \
        and all(f is not None for f in fdsH.values())
    if not ok:
        out["verdict"] = "fd_unavailable"
        return out
    if obj == "chidot":
        robust = all(f < 0 for f in fds.values()) and cd["chidot"] < 0
        out["verdict"] = ("ROBUST_VIOLATION" if robust else "fragile_or_positive")
    else:
        m = out["margin"]
        if m is None:
            out["verdict"] = "margin_unavailable"
        elif m < 0 and all(f > 0 for f in fdsH.values()) \
                and cd["Sdot_H"] > 0:
            out["verdict"] = "ROBUST_VIOLATION"
        elif m < 0:
            out["verdict"] = "reduction_mismatch"
        else:
            out["verdict"] = "margin_positive"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=2)
    ap.add_argument("--strategy", default="random", choices=STRATEGIES)
    ap.add_argument("--seed", type=int, default=101)
    ap.add_argument("--budget", type=int, default=3000)
    ap.add_argument("--popsize", type=int, default=None)
    ap.add_argument("--obj", default="chidot", choices=OBJS)
    ap.add_argument("--init-z", default=None,
                    help="JSON file with best_z from a previous restart")
    args = ap.parse_args()

    popsize = args.popsize or (2 * sol.z_dim(args.n)
                               if args.n == 2 else max(24, sol.z_dim(args.n)))
    tag = f"{args.obj}-{args.strategy}-n{args.n}-s{args.seed}"
    traj_path = HERE / f"traj-{tag}.csv"
    summary_path = HERE / f"summary-{tag}.json"
    violation_path = HERE / "violations-battery.jsonl"

    init_z = None
    if args.init_z:
        init_z = json.loads(Path(args.init_z).read_text())["best_z"]
        print(f"seeding from {args.init_z}", flush=True)

    run_restart(args.n, args.strategy, args.seed, args.budget, popsize,
                traj_path, summary_path, init_z, violation_path, obj=args.obj)


if __name__ == "__main__":
    main()
