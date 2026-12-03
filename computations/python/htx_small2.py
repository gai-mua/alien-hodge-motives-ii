"""Unitary family, small rank: hermitian form of (-1)^(n-1) M on the circle written with s_k, conj(s_k) = s_{n-k}/s_n;
eigenvalue bound lambda_min >= min |P'(g_k)|^2 / n^2 tested; explicit examples at rational points of the circle."""
import sympy as sp, numpy as np, random, cmath
from htx_small import mtilde

def Mnum(g):
    n = len(g)
    c = np.poly(g)  # leading first
    s = [1] + [(-1) ** k * c[k] for k in range(1, n + 1)]
    m = np.array(sp.Matrix(mtilde(n, [sp.nsimplify(0)] * 0 + s)).evalf().tolist(), dtype=complex) if False else None
    return s

def mt_num(n, s):
    m = np.zeros((n, n), dtype=complex)
    q = lambda r: (-1) ** (r - 1) * r
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            t = 0
            if i <= j:
                for l in range(0, min(i - 1, n - j) + 1):
                    t += q(n + i - j - 2 * l) * s[j - i + l] * s[n - l]
            else:
                for l in range(0, min(j - 1, n - i) + 1):
                    t += q(n + j - i - 2 * l) * s[l] * s[n + j - i - l]
            m[i - 1, j - 1] = t
    return m

def form(g):
    n = len(g)
    c = np.poly(g)
    s = [1] + [(-1) ** k * c[k] for k in range(1, n + 1)]
    return (-1) ** (n - 1) * mt_num(n, s) / s[n]

random.seed(1)
worst = 1e9
for n in range(2, 8):
    for _ in range(3000):
        g = [cmath.exp(1j * random.uniform(0, 2 * np.pi)) for _ in range(n)]
        H = form(g)
        H = (H + H.conj().T) / 2
        lam = np.linalg.eigvalsh(H).min()
        dP = [np.prod([g[k] - g[j] for j in range(n) if j != k]) for k in range(n)]
        bound = min(abs(x) ** 2 for x in dP) / n ** 2
        worst = min(worst, lam / bound)
    print('n', n, 'min ratio lambda_min / bound so far', worst)

# explicit rational points
pts = {'a': (3 + 4j) / 5, 'b': (5 + 12j) / 13, 'c': -1 + 0j, 'd': (8 + 15j) / 17}
for name, g in [('n3', [pts['a'], pts['b'], pts['c']]), ('n2', [pts['a'], pts['b']]), ('n4', [pts['a'], pts['b'], pts['c'], pts['d']])]:
    H = form(g)
    print(name, np.round(H, 6))
    print(' eig', np.round(np.linalg.eigvalsh((H + H.conj().T) / 2), 6))
    print(' det', np.round(np.linalg.det(H), 8), ' disc', np.round(np.prod([abs(g[i] - g[j]) ** 2 for i in range(len(g)) for j in range(i + 1, len(g))]), 8))
