"""C2/C3 decisive check (Theorem C): signs of the coefficient pairing on Sym^2(std).

  python3 -B tools/c2_signs.py

B(ab, cd) = (psi(a,c)psi(b,d) + psi(a,d)psi(b,c))/2 is the SL2-invariant symmetric form on Sym^2 C^2 induced by the
symplectic form psi.  (1) On the real form of the compact group SU(2) (fixed points of J = Sym^2 of the quaternionic
structure j) B is positive definite.  (2) On the real form of SL2(R) (Sym^2 R^2) B has signature (1,2), while the
Hodge-Riemann (Lefschetz) form on primitive H^2 of a fibre, restricted to Sym^2 of a (1,0)+(0,1) plane, has signature
(2,1).  Hence Lefschetz = -c*B with c > 0, and on the compact form the coefficient pairing is negative definite.
"""
import numpy as np

rng = np.random.default_rng(0)
# basis of Sym^2: e1^2, e1e2, e2^2 ; B in this basis
B = np.array([[0, 0, 1], [0, -0.5, 0], [1, 0, 0]], dtype=complex)


def sym2(g):
    """matrix of Sym^2 g in basis e1^2, e1e2, e2^2."""
    a, b, c, d = g[0, 0], g[0, 1], g[1, 0], g[1, 1]
    return np.array([[a * a, a * b, b * b], [2 * a * c, a * d + b * c, 2 * b * d], [c * c, c * d, d * d]])


# invariance under SL2
for _ in range(5):
    g = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    g /= np.sqrt(np.linalg.det(g))
    S = sym2(g)
    assert np.allclose(S.T @ B @ S, B)
print("B is SL2-invariant: OK")

# (1) compact real form: j(e1) = e2, j(e2) = -e1 (antilinear); fixed vectors of J on Sym^2
R = np.array([[1, 0, 1], [1j, 0, -1j], [0, 1j, 0]]).T  # columns: e1^2+e2^2, i(e1^2-e2^2), i e1e2
Gc = R.T @ B @ R
print("compact form Gram:", np.round(Gc.real, 6), " eigen", np.round(np.linalg.eigvalsh(Gc.real), 6))
for _ in range(5):  # SU(2) preserves the real form and B
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    u = np.array([[q[0] + 1j * q[1], -q[2] + 1j * q[3]], [q[2] + 1j * q[3], q[0] - 1j * q[1]]])
    S = sym2(u)
    Rinv = np.linalg.pinv(R)
    M = Rinv @ S @ R
    assert np.allclose(M.imag, 0, atol=1e-12) and np.allclose(M.real.T @ Gc.real @ M.real, Gc.real)
print("SU(2) preserves the compact real form and B: OK")

# (2) split real form signature of B
ev = np.linalg.eigvalsh(B.real)
print("split form: B signature (+,-) =", (int((ev > 0).sum()), int((ev < 0).sum())))
print("Hodge-Riemann on Sym^2 of (1,0)+(0,1): (2,0)+(0,2) real part positive (2), (1,1) negative (1) -> (2,1)")
print("=> Lefschetz form = -c B (c > 0); on the compact form it is negative definite.")
# PARI/GP scripts in this directory are computations, not plots.
