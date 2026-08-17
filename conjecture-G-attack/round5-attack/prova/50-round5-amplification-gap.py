# Round 5, atk-prova — Target A: forma de gap de amplificacao para |W_M|
# (memo 49): margin_inf > 0  <=>  |Delta_amp| < T, com
#   Delta_amp := (vT.M.eta_c)/(vT.eta_c) - (vT.M.b_min)/(vT.b_min)
#   T := eps*(vT.m)*(g.A_VH.M.b)/(ge*bhat*(1-rho))
# E o fato estrutural (1-rho)*|W_M| <= (1-rho)/(1-rho(B_til))*O(basket) <= O(basket):
# a amplificacao do resolvente cancela com a supressao (1-rho).
# Tambem: alinhamento cos(angle(b_min, eta_c)) e correlacao com W_M.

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


def main():
    rng = np.random.default_rng(20260816)
    S_DEEP = 0.03
    rows = []
    n_viable = n_dead = 0
    for i in range(150):
        econ = sample_econ(rng)
        try:
            sol1 = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econ)
        except Exception:
            sol1 = None
        if sol1 is None:
            n_dead += 1
            continue
        econD = dict(econ); econD["l_H"] = S_DEEP * econ["l_H"]
        try:
            solD = f0.solve_wa_convB(eps=0.15, eta=0.0, basket="linear", **econD)
        except Exception:
            solD = None
        if solD is None:
            n_dead += 1
            continue
        n_viable += 1
        obj = f1.effective_objects(solD, econD, 0.15)
        ob = f3.lemmaB_objects(solD, econD, 0.15)
        rho, u, vT = perron(obj["Bhat"])
        delta = 1.0 - (1.0 + solD["r_H"]) * rho
        R_V, Mtil, Bhat, Btil = obj["R_V"], obj["Mtil"], obj["Bhat"], obj["Btil"]
        b_H = solD["b_H"]; bmin = econ["b_min"]; eta = econ["eta_compose"]
        g = solD["p_V"] @ econ["A_VV"] @ R_V; ge = float(g.sum())
        bhat = float(vT @ b_H); vhat = float(vT @ eta)
        vbmin = float(vT @ bmin)
        mhat = float(vT @ econ["tilde_A_HV"] @ R_V @ np.ones(2))
        gSb = float(g @ econ["A_VH"] @ Mtil @ b_H)
        WM = float(vT @ Mtil @ eta) * vbmin - vhat * float(vT @ Mtil @ bmin)
        rho_Btil = f0.spectral_radius(Btil) if hasattr(f0, "spectral_radius") else float(
            np.max(np.abs(np.linalg.eigvals(Btil))))
        Damp = float(vT @ Mtil @ eta) / vhat - float(vT @ Mtil @ bmin) / vbmin
        T = 0.15 * mhat * gSb / (ge * bhat * (1 - rho))
        ratio = abs(Damp) / T if T > 0 else float("inf")
        # alinhamento
        cosang = float(np.dot(bmin, eta) / (np.linalg.norm(bmin) * np.linalg.norm(eta)))
        # fator de cancelamento resolvente: (1-rho)/(1-rho(B_til))
        canc = (1 - rho) / (1 - rho_Btil)
        # cota grosseira da correcao sem amplificacao:
        # |(1-rho)*WM| <= canc * (vbmin*||eta|| + vhat*||bmin||) * ||vT||  (cota da memo)
        crude = canc * (vbmin * np.linalg.norm(eta) + vhat * np.linalg.norm(bmin)) * np.linalg.norm(vT)
        rows.append(dict(
            i=i, rho=rho, delta=delta, r_H=solD["r_H"], ge=ge, bhat=bhat,
            vbmin=vbmin, vhat=vhat, mhat=mhat, gSb=gSb, WM=WM, Damp=Damp,
            T=T, ratio=ratio, cosang=cosang, rho_Btil=rho_Btil, canc=canc,
            crude=crude, corr_abs=abs((1 - rho) * WM),
            margin_inf=ob["margin"], rho_s=ob["v"] * ob["Delta"] / (ob["D2"] * (ob["Ttil"] + ob["Om_eta"]))))

    ratios = [r["ratio"] for r in rows]
    cosangs = [r["cosang"] for r in rows]
    canc = [r["canc"] for r in rows]
    corr = [r["corr_abs"] for r in rows]
    crudes = [r["crude"] for r in rows]
    out = dict(
        n_samples=150, n_viable=n_viable, n_dead=n_dead,
        ratio_max=float(max(ratios)), ratio_med=float(np.median(ratios)),
        n_ratio_ge_1=sum(1 for r in ratios if r >= 1.0),
        cos_min=float(min(cosangs)), cos_p05=float(np.quantile(cosangs, 0.05)),
        cos_med=float(np.median(cosangs)),
        canc_max=float(max(canc)), canc_med=float(np.median(canc)),
        crude_ratio_max=float(max(c / c2 for c, c2 in zip(corr, crudes))),
        n_margin_leq_0=sum(1 for r in rows if r["margin_inf"] <= 0.0),
        rows=rows,
    )
    (HERE / "50-round5-amplification-gap-results.json").write_text(json.dumps(out, indent=1))
    print(f"viable={n_viable} dead={n_dead}")
    print(f"ratio |Damp|/T: max={out['ratio_max']:.4f} med={out['ratio_med']:.5f} n(>=1)={out['n_ratio_ge_1']}")
    print(f"cos(angle b_min, eta_c): min={out['cos_min']:.4f} p05={out['cos_p05']:.4f} med={out['cos_med']:.5f}")
    print(f"canc (1-rho)/(1-rho(Btil)): max={out['canc_max']:.4f} med={out['canc_med']:.5f}")
    print(f"crude-bound cover: max |corr|/crude = {out['crude_ratio_max']:.4f} (<=1 significa cota valida)")
    print(f"margem <= 0: {out['n_margin_leq_0']}")


if __name__ == "__main__":
    main()
