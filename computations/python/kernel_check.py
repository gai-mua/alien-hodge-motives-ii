"""Unitary alien form as a reproducing kernel; Pontryagin index; Cohn's theorem test.
(1) H = U Pi_sigma U^* equals the coefficient matrix of K_sigma(x,y) = sum_k P_k(x) conj(P_{sigma k}(y)), and K_sigma reproduces
    the indefinite form [f,g] = sum_k w_k f(g_k) conj(g(g_{sigma k})), w_k = 1/(P'(g_k) conj P'(g_{sigma k})).
(2) Cohn: P self-inversive with distinct roots; all roots on the circle iff all roots of P' in the closed disc."""
import numpy as np, cmath, random
random.seed(7); np.random.seed(7)

def params(n, k):
    g = []
    for _ in range(k):
        r = random.uniform(1.1, 3); t = random.uniform(0, 2 * np.pi)
        g += [r * cmath.exp(1j * t), cmath.exp(1j * t) / r]
    while len(g) < n:
        g.append(cmath.exp(1j * random.uniform(0, 2 * np.pi)))
    return np.array(g)

def sigma_of(g):
    n = len(g); s = []
    for k in range(n):
        tgt = 1 / np.conj(g[k])
        s.append(int(np.argmin(abs(g - tgt))))
    return s

def lagU(g):
    n = len(g); U = np.zeros((n, n), complex)
    for k in range(n):
        c = np.poly(np.delete(g, k))[::-1]  # ascending coefficients
        U[:, k] = c
    return U

worst1 = worst2 = 0
cohn_ok = 0; cohn_tot = 0
for n in range(2, 8):
    for k in range(0, n // 2 + 1):
        for _ in range(200):
            g = params(n, k); s = sigma_of(g); U = lagU(g)
            Pi = np.zeros((n, n)); [Pi.__setitem__((a, s[a]), 1) for a in range(n)]
            H = U @ Pi @ U.conj().T
            # reproducing test with random f of degree < n
            dP = np.array([np.prod([g[a] - g[b] for b in range(n) if b != a]) for a in range(n)])
            w = 1 / (dP * np.conj(dP[s]))
            f = np.random.randn(n) + 1j * np.random.randn(n)
            x = complex(np.random.randn(), np.random.randn())
            fx = np.polyval(f[::-1], x)
            # K(y, x) as polynomial in y: coefficients H[:, j] conj(x^j) ... K(y,x)=sum_ij H_ij y^i conj(x)^j
            Kyx = lambda y: sum(H[i, j] * y ** i * np.conj(x) ** j for i in range(n) for j in range(n))
            val = sum(w[a] * np.polyval(f[::-1], g[a]) * np.conj(Kyx(g[s[a]])) for a in range(n))
            worst1 = max(worst1, abs(val - fx) / (1 + abs(fx)))
            # signature
            ev = np.linalg.eigvalsh((H + H.conj().T) / 2)
            neg = int(sum(ev < -1e-9 * max(1, abs(ev).max())))
            worst2 = max(worst2, abs(neg - k))
            # Cohn: self-inversive -> roots of P' in closed disc iff k == 0
            dr = np.roots(np.polyder(np.poly(g)))
            inside = bool(np.all(abs(dr) <= 1 + 1e-9))
            cohn_tot += 1; cohn_ok += (inside == (k == 0))
print('reproducing defect', worst1, ' signature defect', worst2, ' Cohn agreement', cohn_ok, '/', cohn_tot)
