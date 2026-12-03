"""Helm-Tian-Xiao (ANT 11 (2017), Thm 6.8, Lemma 6.11, Thm C at q = -1): intersection matrix of the supersingular
cycles Y_1..Y_n on the unitary Shimura variety Sh_{1,n-1} (dimension 2(n-1)) on a pi-isotypic part.

  python3 -B tools/htx_gram.py

Normalized entries (gamma_i = Satake / p^{n-1}, s_k elementary symmetric):
  i <= j: m_ij = s_n^{-1} sum_{l=0}^{min(i-1,n-j)} [n+i-j-2l]_{-1} s_{j-i+l} s_{n-l}
  i >  j: m_ij = s_n^{-1} sum_{l=0}^{min(j-1,n-i)} [n+j-i-2l]_{-1} s_l s_{n+j-i-l}
The true matrix is p^{-(n+1)} D m D with D = diag(p^{(n+1)i - i^2}) (positive congruence), so signatures agree.
HSC predicts: (-1)^{n-1} m positive definite (middle codimension n-1) on cuspidal pi-parts.
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261129)


def qint(r, q=-1.0):
    return sum(q ** (r - 1 - 2 * k) for k in range(r)) if r > 0 else 0.0


def esym(g):
    n = len(g)
    s = [1.0 + 0j] + [0j] * n
    for x in g:
        for k in range(n, 0, -1):
            s[k] = s[k] + s[k - 1] * x
    return s


def mat(g):
    n = len(g)
    s = esym(g)
    M = np.zeros((n, n), dtype=complex)
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            if i <= j:
                M[i - 1, j - 1] = sum(qint(n + i - j - 2 * l) * s[j - i + l] * s[n - l] for l in range(min(i - 1, n - j) + 1))
            else:
                M[i - 1, j - 1] = sum(qint(n + j - i - 2 * l) * s[l] * s[n + j - i - l] for l in range(min(j - 1, n - i) + 1))
    return M / s[n]


def sig(H):
    ev = np.linalg.eigvalsh((H + H.conj().T) / 2)
    return int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), float(np.max(np.abs(H - H.conj().T)))


if __name__ == "__main__":
    for n in (2, 3, 4, 5, 6):
        good = bad = 0
        herm = 0.0
        for _ in range(2000):
            g = np.exp(2j * np.pi * rng.random(n))
            pos, neg, h = sig((-1) ** (n - 1) * mat(g))
            herm = max(herm, h)
            if pos == n:
                good += 1
            else:
                bad += 1
        # non-tempered: one pair gamma, 1/conj(gamma) off the circle (unitary-group duality keeps Hermitian form)
        offs = []
        for r in (1.2, 2.0):
            g = list(np.exp(2j * np.pi * rng.random(n)))
            g[0] = r * g[0]
            g[1] = g[0] / abs(g[0]) ** 2  # 1/conj
            offs.append(sig((-1) ** (n - 1) * mat(np.array(g)))[:2])
        print(f"n={n} (dim {2*(n-1)}, codim {n-1}): tempered random 2000: definite {good}, not {bad}; max|M-M*| {herm:.1e}; off-circle signatures {offs}")


def lagrange_gram_exact(n):
    """Exact check (sympy, gamma-bar = 1/gamma on the unit circle): (-1)^{n-1} M = U U^*, where column k of U is the
    coefficient vector of prod_{j != k} (x - gamma_j).  Hence (-1)^{n-1} M is a Gram matrix (R6 explicit form)."""
    import sympy as sp  # noqa: PLC0415

    g = sp.symbols(f"g1:{n + 1}")
    s = [sp.Integer(1)] + [sp.Integer(0)] * n
    for x in g:
        for k in range(n, 0, -1):
            s[k] = s[k] + s[k - 1] * x

    def qi(r):
        return sum((-1) ** (r - 1 - 2 * k) for k in range(r)) if r > 0 else 0

    M = sp.zeros(n, n)
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            if i <= j:
                M[i - 1, j - 1] = sum(qi(n + i - j - 2 * l) * s[j - i + l] * s[n - l] for l in range(min(i - 1, n - j) + 1)) / s[n]
            else:
                M[i - 1, j - 1] = sum(qi(n + j - i - 2 * l) * s[l] * s[n + j - i - l] for l in range(min(j - 1, n - i) + 1)) / s[n]
    X = sp.symbols("X")
    U = sp.zeros(n, n)
    for k in range(n):
        P = sp.Poly(sp.prod([X - g[j] for j in range(n) if j != k]), X)
        for i in range(n):
            U[i, k] = P.coeff_monomial(X ** i)
    Ustar = U.T.subs({gi: 1 / gi for gi in g}, simultaneous=True)
    D = ((-1) ** (n - 1) * M - U * Ustar).applyfunc(lambda e: sp.simplify(sp.together(e)))
    return D == sp.zeros(n, n)


def bezoutian_identity_exact(n):
    """Exact check: HTX unnormalized matrix (Thm 6.8 at q = -1, [r]_{-1} = (-1)^{r-1} r) equals
    -Bez(P, x P')[i-1, n-j] (column index reversed), P = prod (x - gamma_i).  Since Bez(P, xP')(x, y) =
    sum_k gamma_k P_k(x) P_k(y) with P_k = P / (x - gamma_k), this is the Lagrange Gram form on the unit circle; by
    Hermite / Schur-Cohn the inertia counts Satake pairs off the unit circle (R9)."""
    import sympy as sp  # noqa: PLC0415

    g = sp.symbols(f"g1:{n + 1}")
    x, y = sp.symbols("x y")
    P = sp.prod([x - gi for gi in g])
    Q = x * sp.diff(P, x)
    B = sp.Poly(sp.cancel((Q * P.subs(x, y) - Q.subs(x, y) * P) / (x - y)), x, y)
    s = [sp.Integer(1)] + [sp.Integer(0)] * n
    for xx in g:
        for k in range(n, 0, -1):
            s[k] = s[k] + s[k - 1] * xx

    def qi(r):
        return (-1) ** (r - 1) * r if r > 0 else 0

    for i in range(1, n + 1):
        for j in range(1, n + 1):
            if i <= j:
                m = sum(qi(n + i - j - 2 * l) * s[j - i + l] * s[n - l] for l in range(min(i - 1, n - j) + 1))
            else:
                m = sum(qi(n + j - i - 2 * l) * s[l] * s[n + j - i - l] for l in range(min(j - 1, n - i) + 1))
            if sp.expand(m + B.coeff_monomial(x ** (i - 1) * y ** (n - j))) != 0:
                return False
    return True
