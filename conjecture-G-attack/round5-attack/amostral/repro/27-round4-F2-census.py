r"""
Round 4, F2: decisive numerical census on the band eps in {0.10, 0.15, 0.20}.

Closed forms (from F1's L4 + the F0 dictionary, linear basket, eta = 0):
  qdot_H   = alpha_H L_H Mtil nu                                  (> 0 exact)
  Wdot     = eps rdot_V tilde_A_HV R_V A_VV R_V A_VH              (>= 0 iff rdot_V >= 0)
  Sdot_V   = pdot_H W q_H + p_H Wdot q_H + p_H W qdot_H           (Lemma A target: > 0)
  Sdot_H   = rdot_H/(1+r_H)^2 p_H q_H
             + (r_H/(1+r_H)) (pdot_H q_H + p_H qdot_H)            (Lemma B target: < 0)
  chidot   = (Sdot_V Sigma_H - Sigma_V Sdot_H) / Sigma^2          (Q8 target: > 0)

Operational basket (rank-one exact chain):
  D_c X    := (dX/dpi)_lin / alpha_H   for any equilibrium scalar X
  lambda_b := (pi_H alpha_H / L_H) D_c Sigma_H        (Lemma B  =>  < 0)
  (dX/dpi)_op = [alpha_H Sigma_H / L_H / (1 - lambda_b)] D_c X
  => sign((dchi/dpi)_op) = sign((dchi/dpi)_lin), multiplier explicit.

Gate A0 (scalar specialization): closed-form solution of the full canonical
system at n_V = n_H = 1 via sympy; numeric agreement with the reference
solver; threshold structure compared to the paper's chi_0^* (which was
derived under different conventions: Convention A, non-WA F2, p_V exogenous
-- so EXACT coincidence is not expected; STRUCTURE is).

Census: ~N economies x 3 eps, n in {2,3}; sign census of (Sdot_V, Sdot_H,
chidot) inside/outside K_composite; decomposition margins; validation of
closed forms vs finite differences; operational multiplier check; worst
cases dumped for F3/F4.

Run: python3 27-round4-F2-census.py [--n-econ 1000] [--seed 2026]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, HERE / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")

EPS_BAND = (0.10, 0.15, 0.20)


# ---------------------------------------------------------------------------
# Closed-form derivatives (linear basket)
# ---------------------------------------------------------------------------

def closed_dots(sol, econ, eps):
    obj = f1.effective_objects(sol, econ, eps)
    cf = f1.l4_closed_form(sol, econ, eps)
    p_H, q_H, r_H = sol["p_H"], sol["q_H"], sol["r_H"]
    alpha_H, L_H = econ["alpha_H"], econ["L_H"]
    nu = econ["eta_compose"]
    A_VV, A_VH, tilde_A_HV = econ["A_VV"], econ["A_VH"], econ["tilde_A_HV"]
    W, Mtil, R_V = obj["Wdg"], obj["Mtil"], obj["R_V"]
    pdot_H, rdot_H, rdot_V = cf["pdot_H"], cf["rdot_H"], cf["rdot_V"]

    qdot_H = alpha_H * L_H * (Mtil @ nu)
    Wdot = eps * rdot_V * tilde_A_HV @ R_V @ A_VV @ R_V @ A_VH

    term_defl = float(pdot_H @ W @ q_H)
    term_wide = float(p_H @ Wdot @ q_H)
    term_vol = float(p_H @ W @ qdot_H)
    Sdot_V = term_defl + term_wide + term_vol

    term_rH = rdot_H / (1.0 + r_H) ** 2 * float(p_H @ q_H)
    term_pq = (r_H / (1.0 + r_H)) * (float(pdot_H @ q_H) + float(p_H @ qdot_H))
    Sdot_H = term_rH + term_pq

    Sig = sol["Sigma_V"] + sol["Sigma_H"]
    chidot = (Sdot_V * sol["Sigma_H"] - sol["Sigma_V"] * Sdot_H) / Sig ** 2

    return dict(Sdot_V=Sdot_V, Sdot_H=Sdot_H, chidot=chidot,
                term_defl=term_defl, term_wide=term_wide, term_vol=term_vol,
                term_rH=term_rH, term_pq=term_pq,
                rdot_H=rdot_H, rdot_V=rdot_V, D2=cf["D2"])


def fd_dots(econ, eps, h=1e-6, basket="linear"):
    kw = dict(eps=eps, eta=0.0, basket=basket)
    pi = econ["pi_H"]
    sp_ = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm_ = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp_ is None or sm_ is None:
        return None
    return dict(
        Sdot_V=(sp_["Sigma_V"] - sm_["Sigma_V"]) / (2 * h),
        Sdot_H=(sp_["Sigma_H"] - sm_["Sigma_H"]) / (2 * h),
        chidot=(sp_["chi"] - sm_["chi"]) / (2 * h),
    )


# ---------------------------------------------------------------------------
# Gate A0: scalar specialization, closed form via sympy
# ---------------------------------------------------------------------------

def scalar_A0():
    """Closed-form scalar (n=1) solution of the canonical WA Convention-B
    system, linear basket; returns the symbolic dchi/dpi and threshold info,
    plus a numeric cross-check against the reference solver."""
    import sympy as sp

    a, b, c, d, l, bm, al, pi, L, eps_s = sp.symbols(
        "a b c d l b_min alpha pi L_H epsilon", positive=True)
    nu = sp.Integer(1)  # eta_compose normalized to 1 at n=1

    b_H = bm + pi * al * nu
    # F3 + F2(WA): p_H = 1/b_H ; (1+r_H) = 1/(c + (b+l) b_H)  [p_V = 1 by F4]
    p_H = 1 / b_H
    inv_one_plus_rH = c + (b + l) * b_H          # = 1/(1+r_H)
    one_plus_rH = 1 / inv_one_plus_rH
    r_H = one_plus_rH - 1
    # F1 + F4: R_V = 1/(eps p_H d)
    # quantity side: (1 - Btil) q_H = b_H L ; Btil = c + eps d b/(1-a)
    Btil = c + eps_s * d * b / (1 - a)
    q_H = b_H * L / (1 - Btil)
    # Sigma_V net = p_H W q_H ; W = eps d (R_V - 1/(1-a)) b = b/p_H - eps d b/(1-a)
    Sigma_V = sp.simplify((b - eps_s * d * b * p_H / (1 - a)) * q_H)
    Sigma_H = (1 - inv_one_plus_rH) * p_H * q_H  # r_H/(1+r_H) = 1 - 1/(1+r_H)
    chi = Sigma_V / (Sigma_V + Sigma_H)
    dchi = sp.simplify(sp.diff(chi, pi))

    # threshold structure: sign of dchi as chi_0 varies. We report dchi and
    # the paper's scalar threshold for comparison; exact coincidence is not
    # expected (different conventions), structure is compared numerically.
    return dict(symbolic=dchi, chi=chi,
                symbols=(a, b, c, d, l, bm, al, pi, L, eps_s))


def scalar_A0_numeric_check(n_pts=60, seed=99):
    """Cross-check the sympy scalar closed form against the reference solver
    at n=1, and report the sign pattern of dchi/dpi vs chi_0."""
    import sympy as sp
    A0 = scalar_A0()
    a, b, c, d, l, bm, al, pi, L, eps_s = A0["symbols"]
    f_dchi = sp.lambdify((a, b, c, d, l, bm, al, pi, L, eps_s),
                         A0["symbolic"], "numpy")
    f_chi = sp.lambdify((a, b, c, d, l, bm, al, pi, L, eps_s),
                        A0["chi"], "numpy")

    rng = np.random.default_rng(seed)
    worst = 0.0
    n_ok = 0
    sign_table = []
    while n_ok < n_pts:
        vals = dict(a=rng.uniform(0.05, 0.6), b=rng.uniform(0.05, 0.5),
                    c=rng.uniform(0.2, 0.7), d=rng.uniform(0.05, 0.5),
                    l=rng.uniform(0.2, 1.0), bm=rng.uniform(0.05, 0.5),
                    al=rng.uniform(0.2, 1.5), pi=rng.uniform(0.05, 0.9),
                    L=1.0)
        eps = float(rng.choice(EPS_BAND))
        econ = dict(A_VV=np.array([[vals["a"]]]), A_HH=np.array([[vals["c"]]]),
                    A_VH=np.array([[vals["b"]]]),
                    tilde_A_HV=np.array([[vals["d"]]]),
                    l_H=np.array([vals["l"]]), b_min=np.array([vals["bm"]]),
                    eta_compose=np.array([1.0]), alpha_H=vals["al"],
                    pi_H=vals["pi"], L_H=1.0)
        sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
        if sol is None or not (0 < sol["chi"] < 1):
            continue
        args = (vals["a"], vals["b"], vals["c"], vals["d"], vals["l"],
                vals["bm"], vals["al"], vals["pi"], 1.0, eps)
        chi_sym = float(f_chi(*args))
        dchi_sym = float(f_dchi(*args))
        fd = fd_dots(econ, eps)
        if fd is None:
            continue
        n_ok += 1
        worst = max(worst,
                    abs(chi_sym - sol["chi"]) / max(sol["chi"], 1e-10),
                    abs(dchi_sym - fd["chidot"]) / max(abs(fd["chidot"]), 1e-10))
        sign_table.append((sol["chi"], np.sign(dchi_sym)))
    neg = [s for s in sign_table if s[1] < 0]
    return dict(worst_relerr=worst,
                n_checked=n_ok,
                n_dchi_negative=len(neg),
                chi0_of_negatives=[round(s[0], 4) for s in neg[:20]])


# ---------------------------------------------------------------------------
# K_composite classification
# ---------------------------------------------------------------------------

def in_K(sol, econ):
    b_H = sol["b_H"]
    max_share = float(b_H.max() / b_H.sum())
    composite = (1.0 + sol["r_V"]) * f0.spectral_radius(econ["A_VV"])
    return (sol["chi"] >= 0.40 and max_share <= 0.85 and composite <= 0.85), \
        dict(max_share=max_share, composite=composite, chi0=sol["chi"])


# ---------------------------------------------------------------------------
# Main census
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-econ", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--n-validate", type=int, default=60)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)

    # --- Gate A0
    print("running gate A0 (scalar closed form)...")
    a0 = scalar_A0_numeric_check()
    print(json.dumps(a0, indent=2))

    # --- census
    counts = dict(K=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0),
                  nonK=dict(n=0, lemmaA_viol=0, lemmaB_viol=0, q8_viol=0))
    margins_K = dict(ratio_defl_over_pos=[], chidot=[], Sdot_V=[], Sdot_H=[])
    worst_cases = []
    val_worst = dict(Sdot_V=0.0, Sdot_H=0.0, chidot=0.0)
    n_validated = 0
    mult_worst = 0.0
    n_mult = 0
    accepted, attempts = 0, 0

    while accepted < args.n_econ and attempts < args.n_econ * 80:
        attempts += 1
        n = 2 if (attempts % 3) else 3
        econ = f0.sample_economy(rng, n)
        for eps in EPS_BAND:
            sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            if sol is None or not (0 < sol["chi"] < 1):
                continue
            cd = closed_dots(sol, econ, eps)
            isK, kinfo = in_K(sol, econ)
            bucket = counts["K" if isK else "nonK"]
            bucket["n"] += 1
            lemA = cd["Sdot_V"] > 0
            lemB = cd["Sdot_H"] < 0
            q8 = cd["chidot"] > 0
            if not lemA:
                bucket["lemmaA_viol"] += 1
            if not lemB:
                bucket["lemmaB_viol"] += 1
            if not q8:
                bucket["q8_viol"] += 1
            if isK:
                pos = cd["term_wide"] + cd["term_vol"]
                margins_K["ratio_defl_over_pos"].append(
                    cd["term_defl"] / max(pos, 1e-300))
                margins_K["chidot"].append(cd["chidot"])
                margins_K["Sdot_V"].append(cd["Sdot_V"])
                margins_K["Sdot_H"].append(cd["Sdot_H"])
            if (not q8) or (isK and (not lemA or not lemB)):
                worst_cases.append(dict(
                    eps=eps, isK=isK, kinfo=kinfo, chidot=cd["chidot"],
                    Sdot_V=cd["Sdot_V"], Sdot_H=cd["Sdot_H"],
                    econ={k: (v.tolist() if isinstance(v, np.ndarray) else v)
                          for k, v in econ.items()}))
            # closed-form validation on a subsample
            if n_validated < args.n_validate and attempts % 17 == 0:
                fd = fd_dots(econ, eps)
                if fd is not None:
                    n_validated += 1
                    for k in val_worst:
                        val_worst[k] = max(val_worst[k], f1.relerr(cd[k], fd[k]))
            # operational multiplier check on a subsample
            if n_mult < 40 and attempts % 23 == 0:
                sol_op = f0.solve_wa_convB(eps=eps, eta=0.0,
                                           basket="operational", **econ)
                if sol_op is not None:
                    fd_op = fd_dots(econ, eps, basket="operational")
                    cd_op = closed_dots(sol_op, econ, eps)  # at op equilibrium
                    if fd_op is not None:
                        # predicted multiplier from rank-one chain
                        Dc_SH = cd_op["Sdot_H"] / econ["alpha_H"]
                        lam_b = econ["pi_H"] * econ["alpha_H"] / econ["L_H"] * Dc_SH
                        pred = (sol_op["Sigma_H"] / econ["L_H"]) / (1.0 - lam_b) \
                            * (cd_op["chidot"] / econ["alpha_H"]) * econ["alpha_H"]
                        # i.e. (alpha Sigma_H/L_H/(1-lam)) * Dc_chi
                        pred = (econ["alpha_H"] * sol_op["Sigma_H"] / econ["L_H"]
                                / (1.0 - lam_b)) * (cd_op["chidot"] / econ["alpha_H"])
                        n_mult += 1
                        mult_worst = max(mult_worst,
                                         f1.relerr(pred, fd_op["chidot"]))
        accepted += 1

    def stats(x):
        if not x:
            return None
        arr = np.array(x)
        return dict(min=float(arr.min()), p05=float(np.percentile(arr, 5)),
                    median=float(np.median(arr)),
                    p95=float(np.percentile(arr, 95)), max=float(arr.max()))

    out = dict(
        gate_A0=a0,
        counts=counts,
        margins_K={k: stats(v) for k, v in margins_K.items()},
        closedform_vs_fd_worst=val_worst, n_validated=n_validated,
        operational_multiplier_worst=mult_worst, n_mult_checked=n_mult,
        n_worst_cases=len(worst_cases),
        seed=args.seed, accepted_econ=accepted,
    )
    (HERE / "27-round4-F2-census-results.json").write_text(
        json.dumps(out, indent=2))
    if worst_cases:
        (HERE / "27-round4-F2-worst-cases.json").write_text(
            json.dumps(worst_cases[:200], indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "gate_A0"}, indent=2))

    gate = (counts["K"]["n"] >= 300
            and counts["K"]["q8_viol"] == 0
            and max(val_worst.values()) <= 5e-4
            and a0["worst_relerr"] <= 1e-6)
    print(f"\nGATE {'PASS' if gate else 'FAIL (inspect)'}")


if __name__ == "__main__":
    main()
