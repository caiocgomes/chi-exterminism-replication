# Round 5, atk-prova — fechamento da anomalia "Btil.M - I = 2.84" no ponto
# profundo n_H=3 (memo 47 sec. 6). A identidade correta de M=(I-Btil)^{-1}
# e Btil.M = M - I; logo Btil.M - I = M - 2I != 0 trivialmente (o check
# original estava mal posto). Verifica nas tres quantidades + rota profunda
# numa economia n_H=3 viavel (amostrada ate achar, como o search do script 47).

import importlib.util
from pathlib import Path
import numpy as np

HERE = Path("outputs/.drafts/conjecture-G-attack/round5-attack/prova")
ROUND4 = HERE.parent.parent


def _load(name, fname, base=ROUND4):
    spec = importlib.util.spec_from_file_location(name, base / fname)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


f0 = _load("f0dict", "25-round4-F0-dictionary.py")
f1 = _load("f1ident", "26-round4-F1-identities.py")
f3 = _load("f3lemmaB", "29-round4-F3-lemmaB.py")
s47 = _load("s47", "47-round5-D2-nH3-search.py", base=HERE)


def perron(Bhat):
    ev = np.linalg.eigvals(Bhat)
    k = int(np.argmax(np.abs(ev)))
    evL, evecL = np.linalg.eig(Bhat.T)
    kL = int(np.argmax(np.abs(evL)))
    vT = np.abs(np.real(evecL[:, kL])); vT = vT / vT.sum()
    return float(np.real(ev[k])), vT


def find_viable(rng_seed, n_max=20000):
    s47.rng = np.random.default_rng(rng_seed)
    for i in range(n_max):
        econ = s47.sample_nV1(3, rho_max=0.98)
        for eps in (0.10, 0.15, 0.20):
            try:
                sol = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econ)
            except Exception:
                sol = None
            if sol is not None and 0.0 < sol["chi"] < 1.0:
                return econ, eps, sol, i
    return None, None, None, None


def main():
    econ, eps, sol, i = find_viable(20260818)
    assert econ is not None, "nenhuma economia viavel achada"
    print(f"economia viavel no draw {i}, eps={eps}, rho_HH="
          f"{f0.spectral_radius(econ['A_HH']):.4f}, chi={sol['chi']:.5f}")

    # rota profunda l_H -> s*l_H
    for s in (1.0, 0.01, 0.001):
        econD = dict(econ)
        econD["l_H"] = s * econ["l_H"]
        solD = f0.solve_wa_convB(eps=eps, eta=0.0, basket="linear", **econD)
        assert solD is not None
        obj = f1.effective_objects(solD, econD, eps)
        ob = f3.lemmaB_objects(solD, econD, eps)
        Btil, Mtil = obj["Btil"], obj["Mtil"]
        I = np.eye(Btil.shape[0])
        M_clean = np.linalg.solve(I - Btil, I)
        rho, vT = perron(obj["Bhat"])
        res_corr = float(np.max(np.abs((I - Btil) @ Mtil - I)))
        res_corr_clean = float(np.max(np.abs((I - Btil) @ M_clean - I)))
        res_wrong = float(np.max(np.abs(Btil @ Mtil - I)))
        M2I = float(np.max(np.abs(Mtil - 2.0 * I)))
        Mmax = float(np.max(np.abs(Mtil)))
        mism = float(np.max(np.abs(Mtil - M_clean)))
        eta = econ["eta_compose"]
        L = float(vT @ econD["tilde_A_HV"] @ (obj["R_V"] - obj["W_V"]) @ econD["A_VH"] @ Mtil @ eta)
        lid = abs(eps * L - (float(vT @ eta) - (1.0 - rho) * float(vT @ Mtil @ eta)))
        delta = 1.0 - (1.0 + solD["r_H"]) * rho
        print(f"s={s:g}: chi={solD['chi']:.5f} r_H={solD['r_H']:.5f} "
              f"delta={delta:.3e} D2={float(ob['D2']):.4g} delta*D2={delta*float(ob['D2']):.4f} "
              f"margem={float(ob['margin']):.4f}")
        print(f"   (I-Btil)M - I  = {res_corr:.2e}  (clean) {res_corr_clean:.2e}   <- o check correto")
        print(f"   Btil.M - I     = {res_wrong:.6g}   (== |M-2I| {M2I:.6g}; |M|max {Mmax:.4g})  <- o check mal posto")
        print(f"   mismatch M vs inv(I-Btil) = {mism:.2e}   L-identity |diff| = {lid:.2e}")


if __name__ == "__main__":
    main()
