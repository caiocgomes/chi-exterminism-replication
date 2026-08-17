"""
coord — diagnóstico do row 21 da bateria (POOLC S202, eps=0.12, TRIPLE).

Duas perguntas abertas da verificação independente:
  (a) por que f2.fd_dots (amostral) retorna None em todos os h, enquanto a
      bateria registra fd_chidot/fd_SigmaV/fd_SigmaH em 3 h?
  (b) por que minha forma fechada (f2.closed_dots) difere ~0.3% da fechada
      registrada na bateria (mesmas fórmulas, mesmo solver)?

Procedimento: resolve no solver canônico (f0) em pi_H e pi_H +/- h para
h in {1e-3, 1e-4, 1e-5, 1e-6} (cesta linear), imprime viabilidade por lado;
importa o caminho da bateria (30-r5-busca-solver.py) e roda chidot_objective
sobre a MESMA economia; compara as duas formas fechadas sobre o mesmo sol.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ATTACK = HERE.parent.parent
R5 = HERE.parent


def load(name, fname, base):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = load("f0", "25-round4-F0-dictionary.py", ATTACK)
f1 = load("f1", "26-round4-F1-identities.py", ATTACK)
f2 = load("f2", "27-round4-F2-census.py", ATTACK)
solver_r5 = load("solver_r5", "busca/30-r5-busca-solver.py", R5)

GHOST = 1e-3
R_MIN = 1e-6


def load_row21():
    for line in open(R5 / "busca" / "violations-battery.jsonl"):
        rec = json.loads(line)
        b = rec.get("battery")
        if not (isinstance(b, dict) and b):
            continue
        if b["seed"] == 202 and abs(b["eps"] - 0.12) < 1e-3:
            econ = {k: (np.array(v) if isinstance(v, list) else v)
                    for k, v in b["econ"].items()}
            return econ, b
    raise SystemExit("row 21 não encontrada")


def describe(sol, tag):
    if sol is None:
        print(f"  {tag}: None")
        return
    print(f"  {tag}: r_V={sol['r_V']:.4f} r_H={sol['r_H']:.4f} "
          f"chi={sol['chi']:.6e} resid={sol['system_residual']:.2e} "
          f"Sigma_V={sol['Sigma_V']:.4e} Sigma_H={sol['Sigma_H']:.4e}")


def main():
    econ, b = load_row21()
    eps = b["eps"]
    pi = econ["pi_H"]
    print(f"row 21: eps={eps:.6f} pi_H={pi:.6f} alpha_H={econ['alpha_H']:.6f}")
    print(f"registro bateria: closed chidot={b['closed_form']['chidot']:.6e} "
          f"Sdot_V={b['closed_form']['Sdot_V']:.6e} "
          f"Sdot_H={b['closed_form']['Sdot_H']:.6e} "
          f"D2={b['closed_form']['D2']:.4e} verdict={b['verdict']}")
    print(f"fd bateria: chi={b.get('fd_chidot')} "
          f"SV={b.get('fd_SigmaV')} SH={b.get('fd_SigmaH')}")
    print(f"keys extras do registro: "
          f"{[k for k in b if k not in ('battery', 'closed_form', 'fd_chidot', 'fd_SigmaV', 'fd_SigmaH')]}")

    print("\n== (a) solver canônico f0 em pi_H e pi_H +/- h (cesta linear) ==")
    sol0 = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
    describe(sol0, "pi_H (base)")
    for h in (1e-3, 1e-4, 1e-5, 1e-6):
        sp = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                               **{**econ, "pi_H": pi + h})
        sm = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear",
                               **{**econ, "pi_H": pi - h})
        describe(sp, f"pi_H+{h:.0e}")
        describe(sm, f"pi_H-{h:.0e}")

    print("\n== (b) caminho da bateria (30-r5-busca-solver.py) na mesma econ ==")
    # chidot_objective roda solve_canonical (f0 + full_audit) + f2_closed_dots
    # (deles) + chidot_fd em {1e-3, 1e-4, 1e-5}
    try:
        obj = solver_r5.chidot_objective(econ, eps, verify_hs=(1e-3, 1e-4, 1e-5))
        if not obj.get("viable"):
            print("chidot_objective: não viável (solve_canonical None)")
        else:
            print(f"sol deles: resid={obj['sol']['system_residual']:.2e} "
                  f"chi={obj['sol']['chi']:.6e}")
            cd = obj["cd"]
            print(f"fechada deles: Sdot_V={cd['Sdot_V']:.9e} "
                  f"Sdot_H={cd['Sdot_H']:.9e} chidot={cd['chidot']:.9e} "
                  f"D2={cd['D2']:.4e}")
            print(f"fd deles: {obj['fd_chi']}  fd_SigmaV(1e-4)={obj['fd_SigmaV']}  "
                  f"fd_SigmaH(1e-4)={obj['fd_SigmaH']}  "
                  f"fd_consistent={obj['fd_consistent']}")
    except Exception as e:
        print(f"chidot_objective: EXCEPTION {type(e).__name__}: {e}")

    print("\n== (c) duas formas fechadas sobre o MESMO sol (f0 base) ==")
    if sol0 is not None:
        cd_amostral = f2.closed_dots(sol0, econ, eps)
        cd_busca = solver_r5.f2_closed_dots(sol0, econ, eps)
        for k in ("Sdot_V", "Sdot_H", "chidot", "D2"):
            a, c = cd_amostral[k], cd_busca[k]
            rel = abs(a - c) / max(abs(c), 1e-300)
            print(f"  {k}: amostral={a:.9e}  busca={c:.9e}  |rel|={rel:.2e}")

    print("\n== (d) auditoria do registro: full_audit na base ==")
    if sol0 is not None:
        ok, info, res = solver_r5.full_audit(econ, sol0, eps)
        print(f"  full_audit ok={ok} max_res={max(res.values()):.2e} "
              f"info={info}")

    print("\n== (e) gates na base (régua do veredito) ==")
    if sol0 is not None:
        q_shares = np.concatenate([sol0["q_H"] / max(sol0["q_H"].sum(), 1e-300),
                                   sol0["q_V"] / max(sol0["q_V"].sum(), 1e-300)])
        b_H = sol0["b_H"]
        print(f"  r_V={sol0['r_V']:.4f} (>1e-6: {sol0['r_V'] > R_MIN}) "
              f"r_H={sol0['r_H']:.4f} (>1e-6: {sol0['r_H'] > R_MIN})")
        print(f"  min share q: {q_shares.min():.3e} (>1e-3: {q_shares.min() > GHOST})")
        print(f"  max_share(b_H): {b_H.max() / b_H.sum():.6f}  "
              f"chi={sol0['chi']:.6f} (0<chi<1: {0 < sol0['chi'] < 1})")


if __name__ == "__main__":
    main()
