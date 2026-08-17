"""Re-validar com cláusulas HONESTAS (excluindo pi_H/eps triviais) em sample fresco.
Usa seed DIFERENTE da Etapa 5 original do main script para sample fresco independente."""
import json, sys, time
from pathlib import Path
import numpy as np

HERE = Path('/Users/cgomes/Documents/Ideias/marx-automacao-exterminismo/outputs/.drafts/conjecture-G-attack')
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'adversarial-search'))
sys.path.insert(0, str(HERE))

from adversarial_search import Economy, Encoding, solve_full, viability_check
import importlib.util
_spec = importlib.util.spec_from_file_location("_beta2_helpers", HERE / "06-frente-beta2-operational.py")
_beta2 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(_beta2)
align_bH_AVH = _beta2.align_bH_AVH

def is_K_composite(econ, chi_0):
    max_share = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    return max_share <= 0.85 and chi_0 >= 0.40

def compute_min_G2(econ, eta, eps, pi_H, h=1e-5):
    nV = econ.A_VV.shape[0]; nH = econ.A_HH.shape[0]
    G2 = np.full((nV, nH), float("nan"))
    for k in range(nV):
        for j in range(nH):
            A_VH_p = econ.A_VH.copy(); A_VH_p[k, j] += h
            A_VH_m = econ.A_VH.copy(); A_VH_m[k, j] -= h
            try:
                q_V_p = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_p @ econ.q_H)
                q_V_m = np.linalg.solve(np.eye(nV) - econ.A_VV, A_VH_m @ econ.q_H)
            except np.linalg.LinAlgError:
                return None
            if (q_V_p <= 0).any() or (q_V_m <= 0).any():
                return None
            econ_p = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_p,
                tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V, l_H=econ.l_H,
                b_min=econ.b_min, eta_compose=econ.eta_compose, alpha_H=econ.alpha_H,
                q_H=econ.q_H, q_V=q_V_p, lambda_V=econ.lambda_V)
            econ_m = Economy(A_VV=econ.A_VV, A_HH=econ.A_HH, A_VH=A_VH_m,
                tilde_A_HV=econ.tilde_A_HV, tilde_l_V=econ.tilde_l_V, l_H=econ.l_H,
                b_min=econ.b_min, eta_compose=econ.eta_compose, alpha_H=econ.alpha_H,
                q_H=econ.q_H, q_V=q_V_m, lambda_V=econ.lambda_V)
            sp = solve_full(econ_p, eta=eta, eps=eps, pi_H=pi_H)
            sm = solve_full(econ_m, eta=eta, eps=eps, pi_H=pi_H)
            if sp is None or sm is None:
                return None
            G2[k, j] = (sp["chi"] - sm["chi"]) / (2 * h)
    return float(G2.min())

def compute_vars(econ, eta, eps, pi_H, sol0=None, sol_static=None):
    if sol0 is None: sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None: return None
    if sol_static is None: sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None: return None
    chi_0 = sol0["chi"]; b_H_eq = sol0["b_H"]; r_V = sol0["r_V"]
    eigvals_VV = np.linalg.eigvals(econ.A_VV)
    abs_eig_sorted = np.sort(np.abs(eigvals_VV))[::-1]
    rho_VV = float(abs_eig_sorted[0].real)
    composto = (1.0 + r_V) * rho_VV
    primitivity_gap = float(abs_eig_sorted[1].real / max(abs_eig_sorted[0].real, 1e-15))
    nV = econ.A_VV.shape[0]
    M = np.eye(nV) - (1.0 + r_V) * econ.A_VV
    try:
        Minv = np.linalg.inv(M); sv = np.linalg.svd(Minv, compute_uv=False)
        S_V_exact = float(sv[0])
    except np.linalg.LinAlgError:
        return None
    S_V_spectral = 1.0/(1.0 - composto) if composto < 1.0 else float("inf")
    al_info = align_bH_AVH(b_H_eq, econ.A_VH); align = abs(al_info["cos_dep"])
    max_share_eq = float(b_H_eq.max() / max(b_H_eq.sum(), 1e-15))
    max_share_bmin = float(econ.b_min.max() / max(econ.b_min.sum(), 1e-15))
    SV_align_max = S_V_exact * align * max_share_eq
    return {"rho_VV": rho_VV, "r_V": float(r_V), "composto": float(composto),
            "primitivity_gap": float(primitivity_gap), "S_V_exact": S_V_exact,
            "S_V_spectral": float(S_V_spectral) if np.isfinite(S_V_spectral) else None,
            "S_V_ratio": float(S_V_exact/S_V_spectral) if np.isfinite(S_V_spectral) else None,
            "align": float(align), "max_share_eq": float(max_share_eq),
            "max_share_bmin": float(max_share_bmin), "SV_align_max": float(SV_align_max),
            "pi_H": float(pi_H), "eps": float(eps), "eta": float(eta),
            "chi_0": float(chi_0), "K_ok": is_K_composite(econ, chi_0)}

print('=== Re-validation com cláusulas honestas ===')
encoding = Encoding(n_V=2, n_H=2, scenario="C")
# SEED DIFERENTE da Etapa 5 (que é 99999) — usar 88888 para fresco verdadeiro
rng = np.random.default_rng(20260430 + 88888)
fresh = []
n_target = 500; n_tried = 0; max_tries = 18000
t0 = time.time()
while len(fresh) < n_target and n_tried < max_tries:
    n_tried += 1
    theta = rng.normal(0, 1.5, encoding.dim)
    decoded = encoding.decode(theta)
    if decoded is None: continue
    econ, eta, eps, pi_H = decoded
    ok, _ = viability_check(econ, eta, eps)
    if not ok: continue
    sol0 = solve_full(econ, eta=eta, eps=eps, pi_H=pi_H)
    if sol0 is None: continue
    sol_static = solve_full(econ, eta=0.0, eps=0.0, pi_H=0.0)
    if sol_static is None: continue
    chi_0 = sol0["chi"]
    if not is_K_composite(econ, chi_0): continue
    min_G2 = compute_min_G2(econ, eta, eps, pi_H)
    if min_G2 is None: continue
    cv = compute_vars(econ, eta, eps, pi_H, sol0, sol_static)
    if cv is None: continue
    cv["min_G2"] = float(min_G2)
    cv["label"] = "safe" if min_G2 > 0 else "fals"
    fresh.append(cv)
    if len(fresh) % 50 == 0:
        print(f'  {len(fresh)}/{n_target} (tried {n_tried}, t={time.time()-t0:.0f}s)')

n_safe = sum(1 for f in fresh if f["label"] == "safe")
n_fals_fresh = sum(1 for f in fresh if f["label"] == "fals")
print(f'\nFresh sample: n={len(fresh)}, safe={n_safe}, fals={n_fals_fresh}, tried={n_tried}')

# Save
with open(HERE / '18-obs2-fresh-data-honest.json', 'w') as f:
    json.dump({'n_fresh': len(fresh), 'n_safe': n_safe, 'n_fals': n_fals_fresh, 'fresh': fresh}, f, indent=2)

# Cláusulas a testar
clauses_to_test = [
    ('CL_A: align >= 0.4484 AND S_V_ratio >= 1.001',
        [('align', '>=', 0.4484), ('S_V_ratio', '>=', 1.001)]),
    ('CL_B: align >= 0.4484 AND primitivity_gap >= 0.04189',
        [('align', '>=', 0.4484), ('primitivity_gap', '>=', 0.04189)]),
    ('CL_C: composto <= 0.8867 (1D, fechado)',
        [('composto', '<=', 0.8867)]),
    ('CL_D: primitivity_gap >= 0.04189 (1D)',
        [('primitivity_gap', '>=', 0.04189)]),
    ('CL_E: align >= 0.6931 (1D)',
        [('align', '>=', 0.6931)]),
    ('CL_F: rho_VV <= 0.7984 (1D)',
        [('rho_VV', '<=', 0.7984)]),
    ('CL_G: composto <= 0.85 OR primitivity_gap >= 0.05 (composta-OR — não usa AND)',
        None),  # special-case
    ('CL_H: composto <= 0.8867 AND primitivity_gap >= 0.04189',
        [('composto', '<=', 0.8867), ('primitivity_gap', '>=', 0.04189)]),
    ('CL_I: composto <= 0.95 AND primitivity_gap >= 0.04189 (relax composto)',
        [('composto', '<=', 0.95), ('primitivity_gap', '>=', 0.04189)]),
    ('CL_J: align >= 0.4672 AND primitivity_gap >= 0.04189 AND composto <= 0.95 (3D)',
        [('align', '>=', 0.4672), ('primitivity_gap', '>=', 0.04189), ('composto', '<=', 0.95)]),
]

print('\n=== TPR/FPR em sample fresh (n_safe={}, n_fals={}) ==='.format(n_safe, n_fals_fresh))
for name, cl in clauses_to_test:
    if cl is None:
        # CL_G special: OR — composto <= 0.85 OR primitivity_gap >= 0.05
        n_safe_pass = 0; n_fals_pass = 0
        for f in fresh:
            ok = (f.get('composto', 1.0) <= 0.85) or (f.get('primitivity_gap', 0.0) >= 0.05)
            if ok:
                if f["label"] == "safe": n_safe_pass += 1
                else: n_fals_pass += 1
    else:
        n_safe_pass = 0; n_fals_pass = 0
        for f in fresh:
            ok = True
            for vn, dr, t in cl:
                v = f.get(vn)
                if v is None: ok = False; break
                if dr == "<=" and v > t: ok = False; break
                if dr == ">=" and v < t: ok = False; break
            if ok:
                if f["label"] == "safe": n_safe_pass += 1
                else: n_fals_pass += 1
    tpr = n_safe_pass / max(n_safe, 1); fpr = n_fals_pass / max(n_fals_fresh, 1)
    print(f'  {name:80s} TPR={tpr*100:.1f}% ({n_safe_pass}/{n_safe}) FPR={fpr*100:.1f}% ({n_fals_pass}/{n_fals_fresh})')

# Save final results
import json
out = {
    'n_safe_fresh': n_safe, 'n_fals_fresh': n_fals_fresh,
    'clauses_results': []
}
for name, cl in clauses_to_test:
    if cl is None: continue
    n_safe_pass = 0; n_fals_pass = 0
    for f in fresh:
        ok = True
        for vn, dr, t in cl:
            v = f.get(vn)
            if v is None: ok = False; break
            if dr == "<=" and v > t: ok = False; break
            if dr == ">=" and v < t: ok = False; break
        if ok:
            if f["label"] == "safe": n_safe_pass += 1
            else: n_fals_pass += 1
    tpr = n_safe_pass / max(n_safe, 1); fpr = n_fals_pass / max(n_fals_fresh, 1)
    out['clauses_results'].append({'name': name, 'clause': cl, 'tpr': tpr, 'fpr': fpr,
                                    'n_safe_pass': n_safe_pass, 'n_fals_pass': n_fals_pass})

with open(HERE / '18-obs2-fresh-honest-clauses.json', 'w') as f:
    json.dump(out, f, indent=2)
print('\n=> Saved fresh-honest-clauses.json')
