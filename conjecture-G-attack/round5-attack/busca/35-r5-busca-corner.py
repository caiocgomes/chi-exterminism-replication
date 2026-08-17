r"""
Round 5, busca front — delimit the falsification corner (cands 7/13).

The CMA-ES search found in-band canonical economies (canal_A strategy seed 101)
with dchi/dpi_H < 0 (Lemma A failure: dSigma_V/dpi_H < 0). This script maps
the region:

  E1 eps-walk: eps in {0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.197}
     -> where does dSigma_V/dpi_H cross zero? (epsilon=0 theorem says > 0)
  E2 basket-level walk: alpha_H sweep at fixed pi_H (c = pi_H*alpha_H) ->
     is the negative sign confined to tiny basket levels?
  E3 robustness: FD at h in {1e-2, 1e-3, 1e-4, 1e-5, 1e-6} on the candidates;
     closed form vs FD; residuals; ghost margin; composite.

Run: python3 35-r5-busca-corner.py
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location(
    "sol", HERE / "30-r5-busca-solver.py")
sol = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(sol)


def load_candidates():
    path = HERE / "violations-battery.jsonl"
    lines = [json.loads(l) for l in open(path)]
    out = {}
    for i in (7, 13):
        b = lines[i]["battery"]
        econ = {k: (np.array(v) if isinstance(v, list) else v)
                for k, v in b["econ"].items()}
        out[i] = (econ, b["eps"])
    return out


def dot_sigmaV_piH(econ, eps, h=1e-4, _dbg=False):
    """FD of dSigma_V/dpi_H in the canonical linear basket."""
    e = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in econ.items()}
    sp = sol.solve_canonical({**e, "pi_H": e["pi_H"] + h}, eps)
    sm = sol.solve_canonical({**e, "pi_H": e["pi_H"] - h}, eps)
    if _dbg:
        print("  [dbg] pi=%.8f h=%s eps=%.4f sp=%s sm=%s"
              % (e["pi_H"], h, eps, sp is not None, sm is not None), flush=True)
    if sp is None or sm is None:
        return None
    return (sp["Sigma_V"] - sm["Sigma_V"]) / (2 * h)


def dot_sigmaH_piH(econ, eps, h=1e-4):
    e = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in econ.items()}
    sp = sol.solve_canonical({**e, "pi_H": e["pi_H"] + h}, eps)
    sm = sol.solve_canonical({**e, "pi_H": e["pi_H"] - h}, eps)
    if sp is None or sm is None:
        return None
    return (sp["Sigma_H"] - sm["Sigma_H"]) / (2 * h)


def dot_chi_piH(econ, eps, h=1e-4):
    e = {k: v.copy() if isinstance(v, np.ndarray) else v for k, v in econ.items()}
    sp = sol.solve_canonical({**e, "pi_H": e["pi_H"] + h}, eps)
    sm = sol.solve_canonical({**e, "pi_H": e["pi_H"] - h}, eps)
    if sp is None or sm is None:
        return None
    return (sp["chi"] - sm["chi"]) / (2 * h)


def main():
    cands = load_candidates()
    out = {"candidates": {}, "eps_walk": {}, "c_walk": {}, "robustness": {}}

    for i, (econ, eps0) in cands.items():
        # E3: extended FD sweep at the candidate itself
        rob = {}
        for h in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            rob[str(h)] = dict(dchi=dot_chi_piH(econ, eps0, h),
                               dSV=dot_sigmaV_piH(econ, eps0, h),
                               dSH=dot_sigmaH_piH(econ, eps0, h))
        s = sol.solve_canonical(econ, eps0)
        rob["chi"] = s["chi"] if s else None
        rob["min_q"] = s["_audit"]["min_quantity_share"] if s else None
        rob["composite"] = s["_audit"]["composite"] if s else None
        rob["max_res"] = s["_audit"]["max_residual"] if s else None
        rob["r_V"], rob["r_H"] = (s["r_V"], s["r_H"]) if s else (None, None)
        out["robustness"][str(i)] = rob

        # E1: eps-walk
        w = []
        for eps in (0.0, 0.02, 0.05, 0.08, 0.10, 0.12, 0.15, 0.18,
                    float(eps0)):
            dSV = dot_sigmaV_piH(econ, eps, _dbg=True)
            dSH = dot_sigmaH_piH(econ, eps)
            dchi = dot_chi_piH(econ, eps)
            s = sol.solve_canonical(econ, eps)
            w.append(dict(eps=float(eps), dSV=dSV, dSH=dSH, dchi=dchi,
                          chi=s["chi"] if s else None))
        out["eps_walk"][str(i)] = w

        # E2: basket-level walk (alpha_H sweep, pi_H fixed)
        e0 = {k: v.copy() if isinstance(v, np.ndarray) else v
              for k, v in econ.items()}
        c0 = e0["pi_H"] * e0["alpha_H"]
        w = []
        for mult in (1.0, 5.0, 20.0, 80.0, 300.0, 1000.0):
            e = dict(e0)
            e["alpha_H"] = c0 * mult / e0["pi_H"]
            dSV = dot_sigmaV_piH(e, eps0)
            dchi = dot_chi_piH(e, eps0)
            s = sol.solve_canonical(e, eps0)
            w.append(dict(mult=float(mult),
                          alpha_H=float(e["alpha_H"]),
                          c=float(e0["pi_H"] * e["alpha_H"]),
                          dSV=dSV, dchi=dchi,
                          chi=s["chi"] if s else None,
                          max_share=s["_audit"]["max_share"] if s else None))
        out["c_walk"][str(i)] = w

    (HERE / "corner-analysis-results.json").write_text(
        json.dumps(out, indent=1, default=float))

    def fmt(v, spec="+.3e"):
        try:
            return spec % float(v)
        except (TypeError, ValueError):
            return "n/a"
    for i in (7, 13):
        print(f"== candidate {i}")
        print("  E1 eps-walk (dSV / dSH / dchi):")
        for r in out["eps_walk"][str(i)]:
            print("   eps=%.3f dSV=%s dSH=%s dchi=%s chi=%s"
                  % (r["eps"], fmt(r["dSV"]), fmt(r["dSH"]), fmt(r["dchi"]),
                     fmt(r["chi"], "%.4g")))
        print("  E2 c-walk (alpha_H mult -> dSV / dchi):")
        for r in out["c_walk"][str(i)]:
            print("   mult=%5.0f c=%.4f dSV=%s dchi=%s chi=%s maxshare=%s"
                  % (r["mult"], r["c"], fmt(r["dSV"]), fmt(r["dchi"]),
                     fmt(r["chi"], "%.4g"), fmt(r["max_share"], "%.3f")))
        print("  E3 robustness h-sweep:")
        for h, v in out["robustness"][str(i)].items():
            if not isinstance(v, dict):
                continue
            print("   h=%s dchi=%s dSV=%s dSH=%s" % (h, fmt(v["dchi"], "+.4e"),
                                                     fmt(v["dSV"], "+.4e"),
                                                     fmt(v["dSH"], "+.4e")))
        r = out["robustness"][str(i)]
        print("   chi=%.4g min_q=%.3e composite=%.3f max_res=%.1e rV=%.2f rH=%.2f"
              % (r["chi"], r["min_q"], r["composite"], r["max_res"], r["r_V"], r["r_H"]))
    print("results -> corner-analysis-results.json")


if __name__ == "__main__":
    main()
