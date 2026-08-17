r"""
r5-08-band-edge-census.py -- T8: borda superior da banda (eps >= 0.2).

O claim do round 4 e o Q8 na banda eps in [0.1, 0.2]. T8 pede delimitar
onde as identidades do dicionario D1-D7 degeneram. Hipoteses desta frente:
  (H1) D1-D7 sao TEOREMAS de F1-F6 (certificados em r5-06) -- portanto
       EXATOS em qualquer equilibrio, para qualquer eps onde o equilibrio
       existe. Nao ha degeneracao algebrica para eps > 0.
  (H2) A viabilidade colapsa com eps: dois canais de inviabilidade
       (H-block: (p_V A_VH + l_H) M_H b > 1;  V-block: eps p_H AHV W_V e > 1),
       ambos crescentes em eps. O canal V domina em eps grande.
  (H3) Em eps = 0 exato o dicionario degenera (R_V singular, D1 forca
       p_V = 0 contradizendo F4) -- ja documentado em r5-03 (785 economias,
       erro <= 1.3e-14 no fechamento eps -> 0+; p_V -> autovetor de Perron).

Censo: eps in {0.10 (referencia), 0.2, 0.21, 0.25, 0.3, 0.5, 0.9}
       x n in {2, 3}, sampler r5_common.sample_economy.
Metricas por celula:
  - taxa de viabilidade (ate 400 viaveis ou 4000 tentativas)
  - pior residual D1-D7 entre viaveis (dictionary_residuals)
  - diagnostico de inviabilidade: solver instrumentado registra o primeiro
    gate que rejeita (V_no_root / H_no_root / Btil_spectral / qH_neg /
    no_convergence) + os valores dos dois canais no ponto de falha
  - canal V: eps * p_H * AHV * W_V * e   (viabilidade V exige <= 1)
  - canal H: (p_V A_VH + l_H) * M_H * b  (viabilidade H exige <= 1)
  - wedge max (Canal B nunca se realiza: ver r5-03; r_V -> 0 entre viaveis)
  - chi (Sigma_V share) para contexto.

Run: .venv/bin/python r5-08-band-edge-census.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "r5-08-band-edge-results.json"

import r5_common as rc

MAX_TRIES = 4000
MAX_OK = 400


def diag_solve(econ, eps, eta=0.0, max_outer=200):
    """Replica solve_wa_conv registrando o primeiro gate que rejeita.

    Returns dict(ok=True, sol=...) or dict(ok=False, reason=..., V_chan=...,
    H_chan=..., r_H=..., r_V=...) com os canais avaliados no ponto de falha.
    """
    n_V = econ["A_VV"].shape[0]
    n_H = econ["A_HH"].shape[0]
    A_VV, A_HH = econ["A_VV"], econ["A_HH"]
    A_VH, AHV = econ["A_VH"], econ["tilde_A_HV"]
    l_H, b_min = econ["l_H"], econ["b_min"]
    eta_compose, alpha_H, pi_H = econ["eta_compose"], econ["alpha_H"], econ["pi_H"]
    L_H = econ["L_H"]
    rho_VV = rc.spectral_radius(A_VV)
    rho_HH = rc.spectral_radius(A_HH)
    if not (0.0 < rho_VV < 1.0 and 0.0 < rho_HH < 1.0):
        return dict(ok=False, reason="spectral_gate")
    r_V_min = 1.0 / rho_VV - 1.0
    r_H_max = 1.0 / rho_HH - 1.0
    I_V, I_H = np.eye(n_V), np.eye(n_H)
    W_V = np.linalg.solve(I_V - A_VV, I_V)
    M_H = np.linalg.solve(I_H - A_HH, I_H)

    def V_chan(p_H):
        # canal V: eps * p_H * AHV * W_V * e <= 1 (f(0) = p_V(0) e - 1)
        return float(eps * (p_H @ AHV @ W_V).sum())

    def H_chan(p_V):
        # canal H: (p_V A_VH + l_H) M_H b <= 1 (f(0) = p_H(0) b - 1)
        return float(((p_V @ A_VH + l_H) @ M_H) @ b_min)

    def p_V_of(r_V, p_H):
        M = I_V - (1.0 + r_V) * A_VV
        rhs = eps * (p_H @ AHV)
        try:
            p_V = np.linalg.solve(M.T, rhs)
        except np.linalg.LinAlgError:
            return None
        if (p_V < -1e-12).any():
            return None
        return p_V

    def solve_V_block(p_H):
        def f(r_V):
            p_V = p_V_of(r_V, p_H)
            if p_V is None:
                return np.nan
            return float(p_V.sum()) - 1.0
        lo, hi = 0.0, r_V_min * (1.0 - 1e-9)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_V = 0.5 * (lo + hi)
        return p_V_of(r_V, p_H), r_V

    def solve_H_block(p_V, b_H):
        rhs0 = p_V @ A_VH + l_H

        def p_H_of(r_H):
            M = I_H - (1.0 + r_H) * A_HH
            try:
                p_H = np.linalg.solve(M.T, (1.0 + r_H) * rhs0)
            except np.linalg.LinAlgError:
                return None
            if (p_H < 0).any():
                return None
            return p_H

        def f(r_H):
            p_H = p_H_of(r_H)
            if p_H is None:
                return np.nan
            return float(p_H @ b_H) - 1.0
        lo, hi = 1e-9, r_H_max * (1.0 - 1e-6)
        f_lo, f_hi = f(lo), f(hi)
        if np.isnan(f_lo) or np.isnan(f_hi) or f_lo > 0 or f_hi < 0:
            return None, None
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            if np.isnan(f_mid):
                return None, None
            if f_mid < 0:
                lo = mid
            else:
                hi = mid
            if hi - lo < 1e-16 * max(1.0, hi):
                break
        r_H = 0.5 * (lo + hi)
        return p_H_of(r_H), r_H

    b_H = b_min.copy()
    p_H = np.ones(n_H)
    p_V = r_V = r_H = None
    for it in range(max_outer):
        p_V_new, r_V_new = solve_V_block(p_H)
        if p_V_new is None:
            return dict(ok=False, reason="V_no_root",
                        V_chan=V_chan(p_H), H_chan=H_chan(p_V) if p_V is not None else None)
        p_H_new, r_H_new = solve_H_block(p_V_new, b_H)
        if p_H_new is None:
            return dict(ok=False, reason="H_no_root",
                        V_chan=V_chan(p_H), H_chan=H_chan(p_V_new))
        Btil = A_HH + eps * AHV @ W_V @ A_VH
        if rc.spectral_radius(Btil) >= 1.0:
            return dict(ok=False, reason="Btil_spectral",
                        V_chan=V_chan(p_H_new), H_chan=H_chan(p_V_new))
        q_H = np.linalg.solve(I_H - Btil, b_H * L_H)
        if (q_H < 0).any():
            return dict(ok=False, reason="qH_negative",
                        V_chan=V_chan(p_H_new), H_chan=H_chan(p_V_new))
        dp = (np.linalg.norm(p_V_new - p_V) if p_V is not None else np.inf) \
            + (np.linalg.norm(p_H_new - p_H) if p_H is not None else np.inf) \
            + np.linalg.norm(b_H - (b_min + pi_H * alpha_H * eta_compose))
        p_V, r_V, p_H, r_H = p_V_new, r_V_new, p_H_new, r_H_new
        b_H = b_min + pi_H * alpha_H * eta_compose
        if dp < 1e-13:
            break
    else:
        return dict(ok=False, reason="no_convergence",
                    V_chan=V_chan(p_H), H_chan=H_chan(p_V))
    q_V = W_V @ (A_VH @ q_H)
    revenue_V = float(p_V @ A_VH @ q_H)
    cost_V = eps * float(p_H @ AHV @ q_V)
    Sigma_V = revenue_V - cost_V
    Sigma_H = (r_H / (1.0 + r_H)) * float(p_H @ q_H)
    if Sigma_V + Sigma_H <= 0:
        return dict(ok=False, reason="sigma_le_0",
                    V_chan=V_chan(p_H), H_chan=H_chan(p_V))
    chi = Sigma_V / (Sigma_V + Sigma_H)
    M_V = I_V - (1.0 + r_V) * A_VV
    rhs1 = eps * (p_H @ AHV)
    res = [np.max(np.abs(p_V @ M_V - rhs1))]
    M_Hc = I_H - (1.0 + r_H) * A_HH
    res.append(np.max(np.abs(p_H @ M_Hc - (1.0 + r_H) * (p_V @ A_VH + l_H))))
    res.append(abs(float(p_H @ b_H) - 1.0))
    res.append(abs(float(p_V.sum()) - 1.0))
    res.append(np.max(np.abs((I_H - A_HH) @ q_H
                             - eps * AHV @ q_V - b_H * L_H)))
    res.append(np.max(np.abs((I_V - A_VV) @ q_V - A_VH @ q_H)))
    sol = dict(p_V=p_V, p_H=p_H, r_V=r_V, r_H=r_H, q_H=q_H, q_V=q_V,
               b_H=b_H, Sigma_V=Sigma_V, Sigma_H=Sigma_H, chi=chi,
               system_residual=float(max(res)))
    return dict(ok=True, sol=sol,
                V_chan=V_chan(p_H), H_chan=H_chan(p_V))


def census_cell(rng, n, eps):
    n_try = n_ok = 0
    n_reasons = {}
    worst = {f"D{k}": 0.0 for k in range(1, 8)}
    worst_sys = 0.0
    max_wedge = 0.0
    max_Vchan = 0.0
    max_Hchan = 0.0
    min_rV = np.inf
    chis = []
    while n_try < MAX_TRIES and n_ok < MAX_OK:
        econ = rc.sample_economy(rng, n)
        n_try += 1
        d = diag_solve(econ, eps)
        if not d["ok"]:
            n_reasons[d["reason"]] = n_reasons.get(d["reason"], 0) + 1
            continue
        n_ok += 1
        sol = d["sol"]
        comp, _, notes = rc.dictionary_residuals(sol, econ, eps, eta=0.0)
        for k in range(1, 8):
            worst[f"D{k}"] = max(worst[f"D{k}"], comp[f"D{k}"])
        worst_sys = max(worst_sys, sol["system_residual"])
        max_wedge = max(max_wedge, notes["W_max_entry"])
        max_Vchan = max(max_Vchan, d["V_chan"])
        max_Hchan = max(max_Hchan, d["H_chan"])
        min_rV = min(min_rV, sol["r_V"])
        chis.append(sol["chi"])
    chis = np.array(chis)
    return dict(n_try=n_try, n_ok=n_ok,
                viability=n_ok / n_try if n_try else 0.0,
                reasons=n_reasons, worst_residuals=worst, worst_sys=worst_sys,
                max_wedge=max_wedge, max_Vchan=max_Vchan, max_Hchan=max_Hchan,
                min_rV=min_rV,
                chi_median=float(np.median(chis)) if len(chis) else None,
                chi_max=float(chis.max()) if len(chis) else None)


def main():
    t0 = time.time()
    rng = np.random.default_rng(20260816)
    results = {}
    for n in (2, 3):
        for eps in (0.10, 0.2, 0.21, 0.25, 0.3, 0.5, 0.9):
            key = f"n{n}_eps{eps}"
            results[key] = census_cell(rng, n, eps)
            r = results[key]
            print(f"{key}: viable {r['n_ok']}/{r['n_try']} "
                  f"({r['viability']:.3f}) reasons={r['reasons']} "
                  f"worst_res={max(r['worst_residuals'].values()):.2e}")
    results["runtime_s"] = round(time.time() - t0, 1)
    OUT.write_text(json.dumps(results, indent=1, default=str))
    print(f"-> {OUT}  ({results['runtime_s']}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
