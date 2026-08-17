"""
13-verify-busca-deep — verificacao cruzada do recorde mais fundo do
atk-busca (c2deep2 s202, chidot ~ -302) com a regua da frente amostral.

atk-busca reportou recordes ~4 ordens mais fundos que F14 na mesma bacia
(-43.5 a -257.3/-302.1; cesta linear), com profundidade que cai mas nao
inverte na cesta operacional (-30.1 a -67.4) e 2/6 recordes nao-viáveis na
cesta op. Pergunta da frente: o ponto e um equilibrio interior genuino com
chidot enorme, ou uma derivada explodindo em singularidade de fronteira
(chi -> 0, r -> 0, cesta primitiva)? Protocolo:
  1. decode_econ do atk-busca (z salvo) -> economia exata;
  2. re-solve com a REGUA do round-5 (tol=1e-10, max_outer=2000) e com a
     default (tol=1e-13) para classificar regime D_OUTER;
  3. forma fechada vs FD central multi-h {1e-3,1e-4,1e-5,1e-6} com a regua;
  4. ambas as cestas (linear e operacional);
  5. gates + degenerescencias (chi interior, r >= 1e-6, Sigma > 0, ghost,
     min_q, max_share, in_K, residual F1-F6).

Run: .venv/bin/python 13-verify-busca-deep.py
Output: 13-verify-busca-deep-results.json
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BUSCA = HERE.parent / "busca"


def _load(name, fname, base=HERE):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f2 = _load("f2census", "27-round4-F2-census.py")
li = _load("libinstr", "lib_instrument.py")
s30 = _load("s30", "30-r5-busca-solver.py", base=BUSCA)

HS = [1e-3, 1e-4, 1e-5, 1e-6]
R_MIN = 1e-6
GHOST_RATIO = 1e-3


def fd_dots_regua(econ, eps, h, basket, tol, max_outer):
    """FD central com a regua (tol, max_outer) explicitos."""
    pi = econ["pi_H"]
    kw = dict(eps=eps, eta=0.0, basket=basket, tol=tol, max_outer=max_outer)
    sp_ = f0.solve_wa_convB(**{**econ, "pi_H": pi + h}, **kw)
    sm_ = f0.solve_wa_convB(**{**econ, "pi_H": pi - h}, **kw)
    if sp_ is None or sm_ is None:
        return None
    return dict(
        Sdot_V=(sp_["Sigma_V"] - sm_["Sigma_V"]) / (2 * h),
        Sdot_H=(sp_["Sigma_H"] - sm_["Sigma_H"]) / (2 * h),
        chidot=(sp_["chi"] - sm_["chi"]) / (2 * h),
    )


def verify(record, label):
    z = np.array(record["best_z"])
    econ, eps = s30.decode_econ(z, 2)
    out = dict(label=label, eps=eps, pi_H=econ["pi_H"],
               alpha_H=econ["alpha_H"])
    for name, tol, mo in (("default_tol13", 1e-13, None),
                          ("regua_tol10", 1e-10, 2000)):
        sol, cause = li.solve_wa_convB_instrumented(
            eps=eps, eta=0.0, basket="linear", tol=tol,
            max_outer=mo if mo else 1000, **econ)
        out[name] = dict(ok=sol is not None, cause=cause)
        if sol is not None:
            out[name].update(chi=sol["chi"], r_V=sol["r_V"], r_H=sol["r_H"],
                             Sigma_V=sol["Sigma_V"], Sigma_H=sol["Sigma_H"],
                             residual=sol["system_residual"],
                             max_share=float(sol["b_H"].max() /
                                             sol["b_H"].sum()))
    # regua fixa para o resto
    R = dict(eps=eps, eta=0.0, basket="linear", tol=1e-10, max_outer=2000)
    sol = f0.solve_wa_convB(**econ, **R)
    cd = f2.closed_dots(sol, econ, eps)
    out["closed_linear"] = dict(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                                Sdot_H=cd["Sdot_H"])
    out["gates"] = dict(
        chi_ok=bool(0.0 < sol["chi"] < 1.0),
        rates_ok=bool(sol["r_H"] >= R_MIN and sol["r_V"] >= R_MIN),
        sigma_ok=bool(sol["Sigma_V"] > 0 and sol["Sigma_H"] > 0),
        ghost_ok=bool(GHOST_RATIO < sol["Sigma_V"] / sol["Sigma_H"]
                      < 1.0 / GHOST_RATIO),
        min_q=float(sol["q_H"].min()),
        b_min_min=float(econ["b_min"].min()),
        max_share=float(sol["b_H"].max() / sol["b_H"].sum()),
        chi0=sol["chi"], r_V=sol["r_V"], r_H=sol["r_H"],
        residual=sol["system_residual"],
        in_K=f2.in_K(sol, econ)[0],
    )
    fd_rows = []
    for h in HS:
        fd = fd_dots_regua(econ, eps, h, "linear", 1e-10, 2000)
        if fd is None:
            fd_rows.append(dict(h=h, fd=None))
            continue
        fd_rows.append(dict(
            h=h, chidot=fd["chidot"], Sdot_V=fd["Sdot_V"],
            Sdot_H=fd["Sdot_H"],
            relerr_chidot=f1.relerr(cd["chidot"], fd["chidot"]),
            sign_ok=bool(np.sign(cd["chidot"]) == np.sign(fd["chidot"])),
        ))
    out["fd_linear"] = fd_rows
    # cesta operacional
    sol_op = f0.solve_wa_convB(eps=eps, eta=0.0, basket="operational",
                               tol=1e-10, max_outer=2000, **econ)
    if sol_op is None:
        out["operational"] = dict(ok=False)
    else:
        cd_op = f2.closed_dots(sol_op, econ, eps)
        out["operational"] = dict(
            ok=True, chi=sol_op["chi"], r_V=sol_op["r_V"], r_H=sol_op["r_H"],
            residual=sol_op["system_residual"],
            closed=dict(chidot=cd_op["chidot"], Sdot_V=cd_op["Sdot_V"],
                        Sdot_H=cd_op["Sdot_H"]))
        for h in (1e-3, 1e-4, 1e-5):
            fd = fd_dots_regua(econ, eps, h, "operational", 1e-10, 2000)
            out["operational"].setdefault("fd", []).append(
                dict(h=h, **fd) if fd is not None else dict(h=h, fd=None))
    return out


def main():
    import sys
    fname = sys.argv[1] if len(sys.argv) > 1 else "summary-chidot-c2deep2-n2-s202.json"
    label = fname.replace("summary-chidot-", "").replace(".json", "")
    rec = json.loads((BUSCA / fname).read_text())
    out = dict(source=fname,
               reported=dict(chidot=rec["best"]["val"], chi=rec["best"]["chi"],
                             r_V=rec["best"]["r_V"], r_H=rec["best"]["r_H"],
                             Sdot_V=rec["best"]["Sdot_V"],
                             Sdot_H=rec["best"]["Sdot_H"],
                             residual=rec["best"]["residual"],
                             max_share=rec["best"]["max_share"]),
               verify=verify(rec, label))
    outpath = HERE / f"13-verify-busca-deep-results-{label}.json"
    outpath.write_text(json.dumps(out, indent=2, default=float))
    print(outpath)
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
