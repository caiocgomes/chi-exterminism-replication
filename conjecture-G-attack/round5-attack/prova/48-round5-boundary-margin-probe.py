# Round 5, atk-prova — Target A: margem de fronteira em dois termos
# (verificacao sobre economias aleatorias da receita do memo 45)
#
# Formula exata no limite de fronteira (memo 46 sec. 4.5, reducao Wronskiana):
#   margem_inf = [ eps*vhat*mhat*(gS_b) - ge*(1-rho)*W_M ] / (ge*bhat^2)
#   W_M = (vT.M.eta)(vT.b_min) - (vT.eta)(vT.M.b_min)   (independente de c)
#   vT = Perron esquerdo de B_hat, rho = rho(B_hat), M = M_til = (I-B_til)^{-1}
# Teste: razao R = |correcao| / termo_lider  < 1  em todas as amostras?
#   margem_obs (Lemma B no ponto profundo) vs margem_inf (formula) -> O(delta).

import importlib.util
import json
from pathlib import Path
import numpy as np

HERE = Path("outputs/.drafts/conjecture-G-attack/round5-attack/prova")
ROUND4 = HERE.parent.parent

def _load(name, fname):
    spec = importlib.util.spec_from_file_location(name, ROUND4 / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")


def perron(Bhat):
    ev, evec = np.linalg.eig(Bhat)
    k = int(np.argmax(np.abs(ev)))
    evL, evecL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evL)))
    u = np.abs(np.real(evec[:, k])); u = u / u.sum()
    vT = np.abs(np.real(evecL[:, kL])); vT = vT / vT.sum()
    return float(np.real(ev[k])), u, vT


def sample_econ(rng):
    """Receita do memo 45 (script 45): n_V = 1, n_H = 2, acoplamento assimetrico."""
    A_VV = np.array([[0.40, 0.02], [0.03, 0.30]]) * rng.uniform(0.8, 1.2)
    A_HH = np.array([[rng.uniform(0.55, 0.85), rng.uniform(0.05, 0.35)],
                     [rng.uniform(0.05, 0.35), rng.uniform(0.05, 0.45)]])
    A_VH = np.array([[rng.uniform(0.001, 0.05), rng.uniform(0.001, 0.05)],
                     [rng.uniform(0.1, 0.6), rng.uniform(0.1, 0.6)]])
    tilde_A_HV = np.array([[rng.uniform(0.01, 0.12), rng.uniform(0.1, 0.4)],
                           [rng.uniform(0.01, 0.12), rng.uniform(0.01, 0.12)]])
    l_H = np.array([rng.uniform(0.01, 0.2), rng.uniform(0.1, 0.6)])
    b_min = np.array([rng.uniform(0.02, 0.12), rng.uniform(0.05, 0.15)])
    eta = rng.dirichlet(np.ones(2)) * rng.uniform(0.3, 0.9)
    return dict(A_VV=A_VV, A_HH=A_HH, A_VH=A_VH, tilde_A_HV=tilde_A_HV,
                l_H=l_H, b_min=b_min, eta_compose=eta,
                alpha_H=float(rng.uniform(0.05, 1.5)), pi_H=float(rng.uniform(0.05, 0.9)),
                L_H=1.0)


def boundary_terms(sol, econ, eps, obj, ob):
    """Termos da formula exata da margem de fronteira + identidade L."""
    rho, u, vT = perron(obj["Bhat"])
    delta = 1.0 - (1.0 + sol["r_H"]) * rho
    R_V, W, Mtil = obj["R_V"], obj["Wdg"], obj["Mtil"]
    W_V = np.linalg.solve(np.eye(econ["A_VV"].shape[0]) - econ["A_VV"], np.eye(econ["A_VV"].shape[0]))
    b_H = sol["b_H"]; bmin = econ["b_min"]; eta = econ["eta_compose"]
    g = sol["p_V"] @ econ["A_VV"] @ R_V
    ge = float(g.sum())
    bhat = float(vT @ b_H); vhat = float(vT @ eta)
    mhat = float(vT @ econ["tilde_A_HV"] @ R_V @ np.ones(econ["A_VV"].shape[0]))
    gSb = float(g @ econ["A_VH"] @ Mtil @ b_H)
    # identidade L: eps*L(x) = vT.x - (1-rho)*vT.M.x  (check em eta e b)
    Lid_eta = (float(vT @ eta) - (1 - rho) * float(vT @ Mtil @ eta)) / eps
    Lid_b = (bhat - (1 - rho) * float(vT @ Mtil @ b_H)) / eps
    WM = float(vT @ Mtil @ eta) * float(vT @ bmin) - float(vT @ eta) * float(vT @ Mtil @ bmin)
    leading = eps * vhat * mhat * gSb / (ge * bhat * bhat)
    correction = -(1 - rho) * WM / (bhat * bhat)
    margin_inf = leading + correction
    ratio = abs(correction) / leading if leading > 0 else float("inf")
    return dict(rho=rho, delta=delta, r_H=sol["r_H"], ge=ge, bhat=bhat, vhat=vhat,
                mhat=mhat, gSb=gSb, WM=WM, Lid_eta=Lid_eta, Lid_b=Lid_b,
                leading=leading, correction=correction, margin_inf=margin_inf,
                margin_obs=ob["margin"], ratio=ratio, sign_WM=np.sign(WM))


def main():
    rng = np.random.default_rng(20260816)
    S_DEEP = 0.03          # ponto profundo (delta ~ delta(1)*S_DEEP)
    rows = []
    n_solved = 0
    n_dead = 0
    n_dead_deep = 0
    for i in range(150):
        econ = sample_econ(rng)
        try:
            sol1 = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econ)
            econD = dict(econ); econD["l_H"] = S_DEEP * econ["l_H"]
            solD = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econD)
        except Exception:
            n_dead += 1
            continue
        if sol1 is None or solD is None:
            n_dead += 1
            continue
        n_solved += 1
        try:
            objD = f1.effective_objects(solD, econD, 0.15)
            obD = f3.lemmaB_objects(solD, econD, 0.15)
        except Exception:
            n_dead_deep += 1
            continue
        t = boundary_terms(solD, econD, 0.15, objD, obD)
        t["i"] = i
        rows.append(t)

    ratios = [r["ratio"] for r in rows]
    margins_obs = [r["margin_obs"] for r in rows]
    margins_inf = [r["margin_inf"] for r in rows]
    drift = [abs(a - b) for a, b in zip(margins_inf, margins_obs)]
    lid_err = [max(abs(r["Lid_eta"] - float(r["Lid_eta"])), 0.0) for r in rows]
    # erro da identidade L: compara com valor direto de L via W
    n_pos_WM = sum(1 for r in rows if r["sign_WM"] > 0)
    n_neg_WM = sum(1 for r in rows if r["sign_WM"] < 0)
    n_pos_corr = sum(1 for r in rows if r["correction"] > 0)

    out = dict(
        n_samples=150, n_solved=n_solved, n_dead=n_dead, n_dead_deep=n_dead_deep,
        S_DEEP=S_DEEP,
        ratio_max=float(max(ratios)), ratio_med=float(np.median(ratios)),
        ratio_p90=float(np.quantile(ratios, 0.90)),
        n_ratio_ge_1=sum(1 for r in ratios if r >= 1.0),
        n_margin_inf_leq_0=sum(1 for r in margins_inf if r <= 0.0),
        n_margin_obs_leq_0=sum(1 for r in margins_obs if r <= 0.0),
        margin_inf_min=float(min(margins_inf)),
        margin_obs_min=float(min(margins_obs)),
        drift_max=float(max(drift)), drift_med=float(np.median(drift)),
        sign_WM_pos=n_pos_WM, sign_WM_neg=n_pos_WM and 0 or 0,  # placeholder
        n_correction_positive=n_pos_corr,
        rows=[{k: (float(v) if isinstance(v, (np.floating, np.integer)) else v)
               for k, v in r.items()} for r in rows],
    )
    out["sign_WM_neg"] = n_neg_WM
    out.pop("sign_WM_pos", None)
    out["n_WM_pos"] = n_pos_WM
    out["n_WM_neg"] = n_neg_WM
    (HERE / "48-round5-boundary-margin-probe-results.json").write_text(
        json.dumps(out, indent=1))
    print(f"solved={n_solved} dead={n_dead} dead_deep={n_dead_deep}")
    print(f"ratio max={out['ratio_max']:.4f} med={out['ratio_med']:.5f} p90={out['ratio_p90']:.4f} "
          f"n(>=1)={out['n_ratio_ge_1']}")
    print(f"margin_inf min={out['margin_inf_min']:.4f} (n<=0: {out['n_margin_inf_leq_0']}) | "
          f"margin_obs min={out['margin_obs_min']:.4f} (n<=0: {out['n_margin_obs_leq_0']})")
    print(f"drift |formula-obs| max={out['drift_max']:.5f} med={out['drift_med']:.6f}")
    print(f"WM: pos={n_pos_WM} neg={n_neg_WM} | correction>0: {n_pos_corr}")


if __name__ == "__main__":
    main()
