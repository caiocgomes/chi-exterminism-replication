r"""
r5-06-paper-conventions-symbolic.py -- T12: gate de simbolos do paper.

Certifica D1-D7 com sympy (n = 2, coeficientes literais) usando EXATAMENTE
as convencoes do paper -- F1-F6 como em 25-round4-F0-conventions.md sec. 1
(eta = 0, banda eps), com os mesmos simbolos e a mesma formulacao, nao
versoes simplificadas. Historico: os 3 artefatos de convencao (-2.31,
+2.67, -4.5e-5) vieram de solvers divergindo do texto do paper.

Convencoes do paper (eta = 0):
  F1: p_V (I - (1+r_V) A_VV) = eps * p_H * tilde_A_HV        (sem (1+r_V) no RHS)
  F2 (wage-advanced): p_H (I - (1+r_H) A_HH) = (1+r_H)(p_V A_VH + w l_H)
  F3: w = p_H b_H = 1
  F4: e^T p_V = 1
  F5 (Convention B, L_H exogeno): q_H = (I - A_HH)^{-1}[eps tilde_A_HV q_V + b_H L_H]
  F6: q_V = (I - A_VV)^{-1} A_VH q_H
  Sigma_V = p_V A_VH q_H - eps p_H tilde_A_HV q_V      (liquido)
  Sigma_H = r_H/(1+r_H) p_H q_H
  R_V = (I-(1+r_V)A_VV)^{-1},  W_V = (I-A_VV)^{-1}
  Bhat = A_HH + eps tilde_A_HV R_V A_VH
  Btil = A_HH + eps tilde_A_HV W_V A_VH
  W    = Bhat - Btil

Dicionario D1-D7 (afirmacoes do paper, sec. 3):
  D1: p_V = eps p_H tilde_A_HV R_V
  D2: p_H (I - (1+r_H) Bhat) = (1+r_H) w l_H
  D3: (I - Btil) q_H = b_H L_H
  D4: W = eps r_V tilde_A_HV R_V A_VV W_V A_VH        (>= 0 entrywise)
  D5: p_V A_VH q_H = p_H (Bhat - A_HH) q_H
  D6: Sigma_V = p_H W q_H
  D7: p_H (I - A_HH) q_H - p_V A_VH q_H - w l_H q_H = r_H/(1+r_H) p_H q_H

Metodo: p_V, q_V e q_H sao SIMBOLOS LIVRES. Cada D_k e verificado como
teorema de F1-F6 via a cadeia de derivacao explicita (D_k expresso em
termos dos F-residuos, que se anulam em equilibrio):

  D1 = F1 . R_V                              (preco V: so F1)
  D2 = F2 + (1+r_H) . D1 . A_VH              (F1 + F2)
  D3 = F5 + eps AHV W_V . F6                 (F5 + F6)
  D4 = 0                                     (identidade de resolventes,
                                               sem equilibrio nenhum)
  D5 = D1 . A_VH . q_H                       (de D1)
  D6 = D1 . A_VH . q_H - eps p_H AHV W_V F6  (D1 + F6 + D4)
  (1+r_H) D7 = F2 . q_H                      (de F2, dual WA)

A cada identidade, sp.cancel exato (sem tolerancia). Os residuos F1, F2,
F5, F6 sao as formas com p_V/q_V/q_H livres -- "equilibrio" e exatamente
F1 = F2 = F5 = F6 = 0.

Fingerprints de convencao errada (com os simbolos do paper):
  wrong_F1 (fator (1+r_V) no RHS, artefato -2.31):
     F1': p_V (I-(1+r_V)A_VV) = (1+r_V) eps p_H tilde_A_HV
     -> D1 residual = r_V eps p_H tilde_A_HV R_V;
        D2 residual = (1+r_H) r_V eps p_H tilde_A_HV R_V A_VH
  wrong_F2 (nao-wage-advanced, o bug dos solvers da certificacao, F0 sec.2):
     F2': p_H (I-(1+r_H)A_HH) = p_V A_VH + w l_H   (sem (1+r_H))
     -> D7 residual = r_H [p_H A_HH q_H - p_H q_H/(1+r_H)]
  wrong_F5 (q_H = (I-Btil)^{-1} b_H sem L_H, artefato +2.67):
     -> D3 residual = (1 - L_H) b_H
  wrong_qH em geral (qualquer q_H, so F1+F6): D6 residual = D1 A_VH q_H -
     eps p_H AHV W_V F6(q_H) -- identidade que SOBREVIVE a q_H errado.

Run:  .venv/bin/python r5-06-paper-conventions-symbolic.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
OUT = HERE / "r5-06-paper-conventions-results.json"

N = 2  # gate pedido: n=2 com coeficientes literais


def sym(name, rows, cols):
    return sp.Matrix(rows, cols, lambda i, j: sp.Symbol(f"{name}{i}{j}"))


def symc(name, n):
    return sp.Matrix(n, 1, lambda i, j: sp.Symbol(f"{name}{i}"))


def symr(name, n):
    return sp.Matrix(1, n, lambda i, j: sp.Symbol(f"{name}{j}"))


def main():
    t0 = time.time()
    results = {"D_checks": [], "fingerprints": []}
    I_V = sp.eye(N)
    I_H = sp.eye(N)
    # simbolos do paper (mesmos nomes); pV, qV0, qH LIVRES
    A_VV, A_HH = sym("AVV", N, N), sym("AHH", N, N)
    A_VH, AHV = sym("AVH", N, N), sym("AHV", N, N)
    lH, bH = symc("lH", N), symc("bH", N)
    qH, qV0 = symc("qH", N), symc("qV", N)
    pV, pH = symr("pV", N), symr("pH", N)
    eps, rV, rH, w, LH = sp.symbols("eps rV rH w LH")

    R = (I_V - (1 + rV) * A_VV).inv()
    W_V = (I_V - A_VV).inv()

    # --- F-residuos (equilibrio = F1 = F2 = F5 = F6 = 0) ---
    F1 = pV * (I_V - (1 + rV) * A_VV) - eps * pH * AHV
    F2 = pH * (I_H - (1 + rH) * A_HH) - (1 + rH) * (pV * A_VH + w * lH.T)
    F5 = (I_H - A_HH) * qH - eps * AHV * qV0 - bH * LH
    F6 = (I_V - A_VV) * qV0 - A_VH * qH

    Bhat = A_HH + eps * AHV * R * A_VH
    Btil = A_HH + eps * AHV * W_V * A_VH
    Wdg = Bhat - Btil
    SigmaV = (pV * A_VH * qH)[0] - eps * (pH * AHV * qV0)[0]

    # --- afirmacoes do paper ---
    D1 = pV - eps * pH * AHV * R
    D2 = pH * (I_H - (1 + rH) * Bhat) - (1 + rH) * w * lH.T
    D3 = (I_H - Btil) * qH - bH * LH
    D4 = Wdg - eps * rV * AHV * R * A_VV * W_V * A_VH
    D5 = (pV * A_VH * qH)[0] - (pH * (Bhat - A_HH) * qH)[0]
    D6 = SigmaV - (pH * Wdg * qH)[0]
    D7 = ((pH * (I_H - A_HH) - pV * A_VH - w * lH.T) * qH)[0] \
        - (rH / (1 + rH)) * (pH * qH)[0]

    def zero(name, expr, label, bucket="D_checks"):
        e = sp.expand(expr)
        flat = ([sp.cancel(x) for x in e]
                if isinstance(e, sp.MatrixBase) else [sp.cancel(e)])
        bad = [x for x in flat if x != 0]
        results[bucket].append((name, "OK" if not bad else "FAIL",
                                len(flat), len(bad), label))
        return not bad

    ok = True
    ok &= zero("D1", D1 - F1 * R, "D1 = F1 . R_V  (de F1)")
    ok &= zero("D2", D2 - F2 - (1 + rH) * (pV - eps * pH * AHV * R) * A_VH,
               "D2 = F2 + (1+rH) D1 A_VH  (F1+F2)")
    ok &= zero("D3", D3 - F5 - eps * AHV * W_V * F6,
               "D3 = F5 + eps AHV W_V F6  (F5+F6)")
    ok &= zero("D4", D4,
               "W = eps rV AHV R A_VV W_V A_VH  (identidade de resolventes)")
    ok &= zero("D5", D5 - (D1 * A_VH * qH)[0], "D5 = D1 . A_VH q_H  (de D1)")
    ok &= zero("D6", D6 - (D1 * A_VH * qH)[0] + eps * (pH * AHV * W_V * F6)[0],
               "D6 = D1 A_VH q_H - eps pH AHV W_V F6  (D1+F6+D4)")
    ok &= zero("D7", (1 + rH) * D7 - (F2 * qH)[0],
               "(1+rH) D7 = F2 q_H  (dual WA, so F2)")

    # --- fingerprints de convencao errada ---
    fp = results["fingerprints"]
    # wrong_F1: F1 com (1+r_V) no RHS -> residuos exatos
    pV_w = eps * (1 + rV) * pH * AHV * R
    F2w = pH * (I_H - (1 + rH) * A_HH) - (1 + rH) * (pV_w * A_VH + w * lH.T)
    D2_w = pH * (I_H - (1 + rH) * Bhat) - (1 + rH) * w * lH.T
    ok &= zero("wF1_D1", pV_w - eps * pH * AHV * R
               - rV * eps * pH * AHV * R,
               "wrong_F1: D1 residual = rV eps pH AHV R_V", bucket="fingerprints")
    ok &= zero("wF1_D2", D2_w - F2w - (1 + rH) * (pV_w - eps * pH * AHV * R) * A_VH,
               "wrong_F1: D2 residual = (1+rH) rV eps pH AHV R_V A_VH",
               bucket="fingerprints")
    # wrong_F2 (nao-WA): pH(I-(1+rH)A_HH) = pV A_VH + w lH (sem (1+rH))
    # -> D7_w = F2' q_H + rH [pH A_HH q_H - pH q_H/(1+rH)]
    F2w = pH * (I_H - (1 + rH) * A_HH) - pV * A_VH - w * lH.T
    D7_w = ((pH * (I_H - A_HH) - pV * A_VH - w * lH.T) * qH)[0] \
        - (rH / (1 + rH)) * (pH * qH)[0]
    ok &= zero("wF2_D7", D7_w - (F2w * qH)[0]
               - (rH * (pH * A_HH * qH)[0] - (rH / (1 + rH)) * (pH * qH)[0]),
               "wrong_F2: D7 residual = F2' q_H + rH[pH A_HH q_H - pH q_H/(1+r_H)]",
               bucket="fingerprints")
    # wrong_F5 (sem L_H): qH = (I-Btil)^{-1} bH -> D3 residual = (1-LH) bH
    qH_w = (I_H - Btil).inv() * bH
    ok &= zero("wF5_D3", (I_H - Btil) * qH_w - bH * LH - (1 - LH) * bH,
               "wrong_F5: D3 residual = (1-LH) b_H", bucket="fingerprints")
    # wrong_qH geral: D6 sobrevive para QUALQUER qH (so F1+F6)
    qH_any = symc("qW", N)
    qV_w = symc("qVw", N)
    F6_w = (I_V - A_VV) * qV_w - A_VH * qH_any
    SigmaV_w = (pV * A_VH * qH_any)[0] - eps * (pH * AHV * qV_w)[0]
    ok &= zero("wF5_D6", SigmaV_w - (pH * Wdg * qH_any)[0]
               - (D1 * A_VH * qH_any)[0] + eps * (pH * AHV * W_V * F6_w)[0],
               "wrong_qH: D6 residual = D1 A_VH q_H - eps pH AHV W_V F6 "
               "(so F1+F6; sobrevive a q_H errado)", bucket="fingerprints")

    results["GATE_PASS"] = bool(ok)
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    n_fail = sum(1 for x in results["D_checks"] + results["fingerprints"]
                 if x[1] == "FAIL")
    print(f"D-checks: {len(results['D_checks'])}  "
          f"fingerprints: {len(results['fingerprints'])}  FAIL: {n_fail}")
    print(f"GATE {'PASS' if ok else 'FAIL'} -> {OUT}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
