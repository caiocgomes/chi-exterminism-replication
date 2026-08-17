"""
14-entry144-zone-characterization — caracterizacao da zona intermediaria do
entry 144 (c2deep2 s101, chidot ~ -43.48, pi_H = 3.76e-4) a pedido do coord.

Pergunta do coord: o criterio de camada-limite do F16 cobre pi_H in
[3e-5, 4e-4]? O entry 144 tem assinatura de camada-limite parcial (FD h=1e-3
morre por pi_H minusculo) MAS o grid do coord achou pi_H = 0.10 viavel
(pi_H >= 0.25 None) — ilha interior de viabilidade (padrao perfil-3),
diferente da bacia do s202 (morre em 1e-3). Rotulo: camada-limite estrito vs
misto ("camada-limite + ilha interior")?

Experimento chave: sweep de pi_H da base (3.76e-4) ate a ilha interior
{1e-3, 3e-3, 1e-2, 3e-2, 0.05, 0.076, 0.10, 0.15, 0.20, 0.25} com a MESMA
economia (so pi_H muda):
  (a) viabilidade + chi + r_V + residual a cada ponto;
  (b) chidot fechado linear a cada ponto — a magnitude -43 colapsa para a
      classe F14 (-1e-3..-2e-2) no interior, ou persiste?
  (c) nos pontos interiores viaveis (pi_H >= 0.01): cesta OPERACIONAL
      fechado vs FD (h=1e-3/1e-4/1e-5) — a divergencia do F16 era so de
      fronteira? no interior o fechado op volta a bater com o FD?

Run: .venv/bin/python 14-entry144-zone-characterization.py
Output: 14-entry144-zone-results.json
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent
BUSCA = HERE.parent / "busca"


def _load(name, fname, base=HERE):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py", base=HERE)
f1 = _load("f1ident", "26-round4-F1-identities.py", base=HERE)
f2 = _load("f2census", "27-round4-F2-census.py", base=HERE)
s30 = _load("s30", "30-r5-busca-solver.py", base=BUSCA)

REGUA = dict(tol=1e-10, max_outer=2000)
SWEEP = [3.76e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.05, 0.076, 0.10, 0.15, 0.20, 0.25]


def find_entry144():
    with open(BUSCA / "violations-battery.jsonl") as f:
        for line in f:
            r = json.loads(line)
            b = r.get("battery", {})
            cd = b.get("closed_form", {}).get("chidot")
            if (b.get("seed") == 101 and r.get("strategy") == "c2deep2"
                    and cd is not None and abs(cd - (-43.48)) < 0.02):
                return r
    raise SystemExit("entry 144 nao encontrado no violations-battery.jsonl")


def solve(econ, eps, basket="linear"):
    return f0.solve_wa_convB(eps=eps, eta=0.0, basket=basket, **REGUA, **econ)


def fd_dots(econ, eps, h, basket):
    pi = econ["pi_H"]
    sp_ = solve({**econ, "pi_H": pi + h}, eps, basket)
    sm_ = solve({**econ, "pi_H": pi - h}, eps, basket)
    if sp_ is None or sm_ is None:
        return None
    return dict(Sdot_V=(sp_["Sigma_V"] - sm_["Sigma_V"]) / (2 * h),
                Sdot_H=(sp_["Sigma_H"] - sm_["Sigma_H"]) / (2 * h),
                chidot=(sp_["chi"] - sm_["chi"]) / (2 * h))


def main():
    r = find_entry144()
    b = r["battery"]
    z = np.array(r["z"])
    econ, eps = s30.decode_econ(z, 2)
    out = dict(entry=144, source="violations-battery.jsonl",
               strategy=r.get("strategy"), seed=b.get("seed"),
               eps=eps, pi_H=econ["pi_H"], alpha_H=econ["alpha_H"],
               reported_chidot=b["closed_form"]["chidot"],
               reported_fd=b.get("fd_chidot"))

    # 1) re-verificacao do ponto base (assinatura amostral)
    sol = solve(econ, eps)
    if sol is None:
        out["base"] = dict(ok=False)
    else:
        cd = f2.closed_dots(sol, econ, eps)
        fd_rows = []
        for h in (1e-3, 1e-4, 1e-5):
            fd = fd_dots(econ, eps, h, "linear")
            if fd is None:
                fd_rows.append(dict(h=h, fd=None))
                continue
            fd_rows.append(dict(
                h=h, chidot=fd["chidot"],
                relerr_chidot=f1.relerr(cd["chidot"], fd["chidot"]),
                sign_ok=bool(np.sign(cd["chidot"]) == np.sign(fd["chidot"]))))
        out["base"] = dict(
            ok=True, residual=sol["system_residual"], chi=sol["chi"],
            r_V=sol["r_V"], r_H=sol["r_H"],
            closed=dict(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                        Sdot_H=cd["Sdot_H"]),
            fd_linear=fd_rows)

    # 2) sweep pi_H -> ilha interior (mesma economia, so pi_H muda)
    sweep_rows = []
    for pi in SWEEP:
        s = solve({**econ, "pi_H": pi}, eps)
        if s is None:
            sweep_rows.append(dict(pi_H=pi, ok=False))
            continue
        row = dict(pi_H=pi, ok=True, chi=s["chi"], r_V=s["r_V"],
                   r_H=s["r_H"], residual=s["system_residual"])
        cd = f2.closed_dots(s, {**econ, "pi_H": pi}, eps)
        row.update(chidot=cd["chidot"], Sdot_V=cd["Sdot_V"],
                   Sdot_H=cd["Sdot_H"])
        # cesta operacional nos pontos interiores (fechado vs FD)
        if pi >= 1e-2:
            sop = solve({**econ, "pi_H": pi}, eps, "operational")
            if sop is None:
                row["operational"] = dict(ok=False)
            else:
                cdop = f2.closed_dots(sop, {**econ, "pi_H": pi}, eps)
                opfd = []
                for h in (1e-3, 1e-4, 1e-5):
                    fd = fd_dots({**econ, "pi_H": pi}, eps, h, "operational")
                    opfd.append(dict(h=h, **fd) if fd is not None
                                else dict(h=h, fd=None))
                row["operational"] = dict(
                    ok=True, chi=sop["chi"],
                    closed=dict(chidot=cdop["chidot"],
                                Sdot_V=cdop["Sdot_V"], Sdot_H=cdop["Sdot_H"]),
                    fd=opfd)
        sweep_rows.append(row)
    out["sweep"] = sweep_rows

    (HERE / "14-entry144-zone-results.json").write_text(
        json.dumps(out, indent=2, default=float))
    print(json.dumps(out, indent=2, default=float))


if __name__ == "__main__":
    main()
