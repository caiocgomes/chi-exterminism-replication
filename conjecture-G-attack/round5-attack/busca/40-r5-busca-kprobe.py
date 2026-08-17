r"""
Round 5, busca front — K-gated CMA probe (coord Q2: does the violation reach
K_composite = (max_share(b_H) <= 0.85) AND (chi_0 >= 0.40)?).

The unconstrained search (31-r5-busca-cmaes.py) minimizes chidot and slides
into the deep-lobe basin (extreme basket concentration, ms ~ 0.99). It never
tries to satisfy K, so "no in-K violator found" is not an answer to Q2. This
probe forces the K gate: value = chidot when max_share <= 0.85 (and eps in
band), else PENALTY. The search is seeded from the two known K-adjacent
violators:

  seed A (f07 s202): chi=0.3086, max_share=0.7557  — already inside the ms
      gate; question: can chi reach 0.40 there while chidot stays < 0?
  seed B (c2deep2 s101): chi=0.4607, max_share=0.9750 — already above the chi
      gate; question: can ms be pushed below 0.85 while chidot stays < 0?

Every in-gate point with chidot < 0 and chi >= 0.40 is a K violation (Q8
broken on K); the trajectory records max_share/chi per eval and the battery
(FD at 3 h) runs on new records, so the verdict is auditable.

Run: .venv/bin/python 40-r5-busca-kprobe.py --seed-A --budget 6000
     .venv/bin/python 40-r5-busca-kprobe.py --seed-B --budget 6000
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

spec = importlib.util.spec_from_file_location(
    "f3lemma", HERE.parent.parent / "29-round4-F3-lemmaB.py")
f3 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f3)

PENALTY = 1.5
EPS_BAND = (0.10, 0.20)
MS_GATE = 0.85          # K clause 1: max_share(b_H) <= 0.85
CHI_GATE = 0.40         # K clause 2: chi_0 >= 0.40


def objective(z, n, out, seed_tag):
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
    aud = s["_audit"]
    ms, chi = aud["max_share"], s["chi"]
    ob = f3.lemmaB_objects(s, econ, eps)
    out.update(viable=True, chi=chi, r_V=s["r_V"], r_H=s["r_H"],
               max_share=ms, composite=aud["composite"],
               min_q=aud["min_quantity_share"], residual=aud["max_residual"],
               Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"], D2=cd["D2"],
               margin=ob["margin"])
    if not (np.isfinite(cd["chidot"]) and np.isfinite(cd["D2"])):
        return PENALTY, out
    if not (EPS_BAND[0] <= eps <= EPS_BAND[1]):
        return PENALTY, out
    if ms > MS_GATE:                    # the K gate
        return PENALTY, out
    return float(cd["chidot"]), out


def run(seed_tag, budget, popsize, seed):
    from cmaes import CMA

    z0 = np.load(HERE / f"kprobe-seed-{seed_tag}.npy")
    n = 2
    dim = sol.z_dim(n)
    opt = CMA(mean=z0, sigma=0.2, seed=seed, population_size=popsize)

    tag = f"kprobe-{seed_tag}-s{seed}"
    traj = open(HERE / f"traj-{tag}.csv", "w")
    cols = ["eval", "viable", "chidot", "Sdot_V", "Sdot_H", "D2", "chi",
            "r_V", "r_H", "max_share", "composite", "min_q", "residual",
            "margin", "eps"] + [f"z{i}" for i in range(dim)]
    traj.write(",".join(cols) + "\n")

    best = dict(val=np.inf, in_k=None)
    n_in_k_viol = 0
    t0 = time.time()
    vio_path = HERE / "kprobe-violations.jsonl"

    while True:
        solutions = []
        for _ in range(popsize):
            if opt.should_stop():
                break
            z = opt.ask()
            info = {}
            val, info = objective(z, n, info, seed_tag)
            row = [str(opt.generation * popsize + len(solutions)),
                   str(int(info.get("viable", False))), f"{val:.10g}"]
            for k in ("Sdot_V", "Sdot_H", "D2", "chi", "r_V", "r_H",
                      "max_share", "composite", "min_q", "residual",
                      "margin"):
                v = info.get(k)
                row.append("" if v is None else f"{v:.10g}")
            row.append(f"{sol.decode_econ(z, n)[1]:.6g}")
            row += [f"{x:.10g}" for x in z]
            traj.write(",".join(row) + "\n")
            solutions.append((z, val))
            if info.get("viable"):
                is_new_best = val < best["val"]
                if is_new_best:
                    best = dict(val=val, chi=info["chi"], ms=info["max_share"],
                                eps=sol.decode_econ(z, n)[1])
                # K violation = in-gate (already guaranteed by objective)
                # with chi >= 0.40 and chidot < 0
                if val < 0 and info["chi"] >= CHI_GATE:
                    n_in_k_viol += 1
                    print(f"[{tag}] *** K VIOLATION at eval "
                          f"{opt.generation * popsize + len(solutions)}: "
                          f"chidot={val:+.3e} chi={info['chi']:.4f} "
                          f"ms={info['max_share']:.4f} — battery",
                          flush=True)
                    battery = robustness_battery(z, n)
                    with open(vio_path, "a") as f:
                        f.write(json.dumps(dict(tag=tag, z=z.tolist(),
                                                battery=battery)) + "\n")
                elif val < 0 and info["chi"] >= 0.30 \
                        and (best.get("in_k") is None
                             or info["chi"] > best["in_k"]["chi"]):
                    best["in_k"] = dict(chi=info["chi"], ms=info["max_share"],
                                        chidot=val)
        opt.tell(solutions)
        total_evals = opt.generation * popsize
        if total_evals >= budget or opt.should_stop():
            break
        if opt.generation % 10 == 0 and best["val"] < np.inf:
            print(f"[{tag}] gen={opt.generation} evals={total_evals} "
                  f"best_chidot={best['val']:+.6e} "
                  f"in_gate_chi={best.get('in_k', {}).get('chi', float('nan')):.4f} "
                  f"[{time.time()-t0:.0f}s]", flush=True)

    traj.close()
    summary = dict(seed_tag=seed_tag, seed=seed, budget=budget,
                   popsize=popsize, evals=total_evals, best=best,
                   n_in_k_violations=n_in_k_viol,
                   elapsed_s=time.time() - t0)
    Path(HERE / f"summary-{tag}.json").write_text(
        json.dumps(summary, indent=2))
    print(f"[{tag}] DONE evals={total_evals} best={best['val']:+.6e} "
          f"K_violations={n_in_k_viol} [{time.time()-t0:.0f}s]", flush=True)


def robustness_battery(z, n):
    try:
        econ, eps = sol.decode_econ(z, n)
    except (np.linalg.LinAlgError, ValueError, FloatingPointError):
        return dict(verdict="decode_crash")
    out = dict(eps=eps, econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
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
    aud = s["_audit"]
    out["chi"] = s["chi"]
    out["max_share"] = aud["max_share"]
    out["composite"] = aud["composite"]
    out["closed_form"] = dict(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                              Sdot_H=cd["Sdot_H"], D2=cd["D2"])
    fds = {}
    for h in (1e-3, 1e-4, 1e-5):
        fds[str(h)] = sol.chidot_fd(econ, eps, h=h, which="chi")
    if any(f is None for f in fds.values()):
        out["verdict"] = "fd_unavailable"
        return out
    robust = cd["chidot"] < 0 and all(f < 0 for f in fds.values())
    out["fd_chidot"] = fds
    out["verdict"] = ("ROBUST_VIOLATION" if robust else "fragile_or_positive")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed-A", action="store_true", dest="seedA")
    ap.add_argument("--seed-B", action="store_true", dest="seedB")
    ap.add_argument("--budget", type=int, default=6000)
    ap.add_argument("--popsize", type=int, default=None)
    ap.add_argument("--seed", type=int, default=101)
    args = ap.parse_args()
    if not (args.seedA or args.seedB):
        ap.error("need --seed-A or --seed-B")
    popsize = args.popsize or 2 * sol.z_dim(2)
    if args.seedA:
        run("A", args.budget, popsize, args.seed)
    if args.seedB:
        run("B", args.budget, popsize, args.seed)


if __name__ == "__main__":
    main()
