"""
Closed-form Bi(c) for the chi-vetorial conjecture in the Sraffa-Leontief hybrid system.

Theta_i(c, q_H) = q_H^T B_i(c) q_H  (pure quadratic — no constant or linear term)

Sign convention: ∂(1/χ)/∂c_i  has the same sign as Theta_i.
Conjecture 1  ⇔  q_H^T B_i(c) q_H < 0  for all q_H > 0  (B_i strictly copositive-negative).

Closed form:
  M = (I - ρ* A)^{-1}        with ρ*(c) defined by ρ* c M b_H = 1
  ψ_b = M b_H
  S = c M b_H + ρ* c MAM b_H = ∂_ρ Φ |_{ρ*}
  
Row vectors (1×n):
  r = c - l_H                            (Σ_V = r q_H)
  h = (ρ* - 1) c M                       (Σ_H = h q_H)
  w = (ρ* - 1) e_i^T M                   (∂c_i Σ_H direct channel)
  v = -(ρ* ψ_b,i / S) c [M + (ρ*-1) MAM]   (∂c_i Σ_H via ρ* channel)

B_i (un-symmetric form):
  Θ_i = ((v+w) q) (r q) - (h q) q_i = q^T [(v+w)^T r] q - q^T [e_i h] q
  
B_i^sym = (1/2)[(v+w)^T r + r^T (v+w)] - (1/2)[e_i h + h^T e_i^T]
"""

import numpy as np
from scipy.optimize import brentq

def solve_rho_star(A, b_H, c, eps=1e-6):
    """Solve ρ* c (I - ρ A)^{-1} b_H = 1 in the hybrid regime ρ* > 1."""
    n = len(b_H)
    eig_max = np.max(np.abs(np.linalg.eigvals(A)))
    rho_max = 1 / eig_max
    def Phi(rho):
        M = np.linalg.inv(np.eye(n) - rho * A)
        return rho * (c @ M @ b_H) - 1.0
    return brentq(Phi, 1.0 + eps, rho_max - eps)

def build_B_i(A, b_H, c, l_H, i_idx, rho_star=None, return_pieces=False):
    """
    Build the symmetric matrix B_i^sym(c) such that Θ_i(c, q) = q^T B_i^sym q.
    Sign convention: Θ_i < 0 ⇔ ∂χ/∂c_i > 0 (Conjecture 1).
    """
    n = len(b_H)
    c = np.asarray(c, float).reshape(n)
    l_H = np.asarray(l_H, float).reshape(n)
    b_H = np.asarray(b_H, float).reshape(n)
    if rho_star is None:
        rho_star = solve_rho_star(A, b_H, c)
    M = np.linalg.inv(np.eye(n) - rho_star * A)
    psi_b = M @ b_H
    S = c @ M @ b_H + rho_star * c @ M @ A @ M @ b_H
    
    # Row vectors (stored as 1D arrays)
    r = (c - l_H)
    h = (rho_star - 1) * (c @ M)
    w = (rho_star - 1) * M[i_idx, :]   # (e_i^T M) = i-th row of M
    v = -(rho_star * psi_b[i_idx] / S) * (c @ M + (rho_star - 1) * c @ M @ A @ M)
    
    e_i = np.zeros(n); e_i[i_idx] = 1.0
    vw = v + w
    
    # Outer products
    T1 = np.outer(vw, r)        # (v+w)^T r
    T2 = np.outer(e_i, h)       # e_i h
    
    # Symmetric form
    B_sym = 0.5 * (T1 + T1.T) - 0.5 * (T2 + T2.T)
    
    if return_pieces:
        return B_sym, dict(rho_star=rho_star, M=M, psi_b=psi_b, S=S, 
                           r=r, h=h, v=v, w=w, e_i=e_i, T1=T1, T2=T2)
    return B_sym, rho_star

def theta_i(A, b_H, c, l_H, q_H, i_idx):
    """Direct compute Θ_i = q^T B_i q (sanity check)."""
    B, _ = build_B_i(A, b_H, c, l_H, i_idx)
    return q_H @ B @ q_H

def chi_partial_ci(A, b_H, c, l_H, q_H, i_idx, h=1e-6):
    """Numerical ∂χ/∂c_i via central differences (for validation)."""
    n = len(b_H)
    def chi(c):
        rho = solve_rho_star(A, b_H, c)
        M = np.linalg.inv(np.eye(n) - rho * A)
        Sigma_V = (c - l_H) @ q_H
        Sigma_H = (rho - 1) * c @ M @ q_H
        return Sigma_V / (Sigma_V + Sigma_H)
    cp = c.copy(); cp[i_idx] += h
    cm = c.copy(); cm[i_idx] -= h
    return (chi(cp) - chi(cm)) / (2*h)

# ============= Validation =============
if __name__ == "__main__":
    print("=" * 70)
    print("Validation: B_i closed-form vs sympy / finite differences")
    print("=" * 70)
    
    np.random.seed(42)
    test_cases = []
    
    # Case 0: n=2 baseline
    test_cases.append(dict(
        A=np.array([[0.2, 0.1], [0.1, 0.2]]),
        b=np.array([1.0, 1.0]),
        c=np.array([0.2, 0.3]),
        l=np.array([0.1, 0.1]),
    ))
    # 4 random n=3 cases
    for _ in range(20):
        if len(test_cases) >= 5: break
        n = 3
        A = np.random.uniform(0.05, 0.25, (n, n))
        eig = np.max(np.abs(np.linalg.eigvals(A)))
        if eig > 0.7: continue
        b = np.random.uniform(0.5, 1.5, n)
        c = np.random.uniform(0.05, 0.3, n)
        l = c * np.random.uniform(0.2, 0.5, n)
        try:
            rho = solve_rho_star(A, b, c)
            if rho < 1.05 or rho > 1/eig - 0.05: continue
            test_cases.append(dict(A=A, b=b, c=c, l=l))
        except:
            continue
    
    for k, tc in enumerate(test_cases):
        A, b, c, l = tc['A'], tc['b'], tc['c'], tc['l']
        n = len(b)
        i = 0
        B, rho_s = build_B_i(A, b, c, l, i)
        # Test 1: B is symmetric
        sym_err = np.max(np.abs(B - B.T))
        # Test 2: q^T B q matches finite-diff numerator
        q_test = np.random.uniform(0.1, 2.0, n)
        T_via_B = q_test @ B @ q_test
        # Reference: compute Σ_V, Σ_H, ∂(1/χ)/∂c_i numerically via finite differences
        # ∂(1/χ)/∂c_i has same sign as Θ_i / Σ_V^2 ; so Θ_i = D^2 · ∂(1/χ)/∂c_i
        def inv_chi(c_):
            r = solve_rho_star(A, b, c_)
            M_ = np.linalg.inv(np.eye(n) - r * A)
            Sv = (c_ - l) @ q_test
            Sh = (r - 1) * c_ @ M_ @ q_test
            return 1 + Sh / Sv
        h_fd = 1e-6
        cp = c.copy(); cp[i] += h_fd
        cm = c.copy(); cm[i] -= h_fd
        d_inv_chi = (inv_chi(cp) - inv_chi(cm)) / (2 * h_fd)
        Sv = (c - l) @ q_test
        T_via_FD = d_inv_chi * Sv ** 2
        rel_err = abs(T_via_B - T_via_FD) / max(abs(T_via_B), abs(T_via_FD), 1e-10)
        eigvals = np.linalg.eigvalsh(B)
        bBb = b @ B @ b
        # Conjecture quick check
        from scipy.optimize import minimize as mini
        def neg_qBq(z):
            q = np.exp(z) / np.sum(np.exp(z))
            return -(q @ B @ q)
        best = -np.inf
        for _ in range(5):
            r0 = np.random.randn(n)
            res = mini(neg_qBq, r0, method='Nelder-Mead')
            q = np.exp(res.x) / np.sum(np.exp(res.x))
            best = max(best, q @ B @ q)
        # Vertices too
        for j in range(n):
            best = max(best, B[j,j])
        conj = "OK" if best < 1e-8 else "VIOLATION"
        print(f"\nCase {k} (n={n}, ρ*={rho_s:.3f}):")
        print(f"  sym_err={sym_err:.2e}, rel_err(B vs FD)={rel_err:.2e}")
        print(f"  eigvals(B)={eigvals.round(4)}, b^T B b={bBb:+.4f}")
        print(f"  max_{{q∈simplex}} q^T B q = {best:+.4f}  [{conj}]")

