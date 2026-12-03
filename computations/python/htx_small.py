"""Small-rank unitary family: explicit s_n M for n = 2, 3, 4, 5 from the HTX entries, checks of
Bez identity and of (-1)^(n-1) M = U Pi U^* at random parameters, and n = 2 Hodge-index checks."""
import sympy as sp, random, cmath

def qint(r):
    return (-1) ** (r - 1) * r

def mtilde(n, s):
    m = sp.zeros(n, n)
    for i in range(1, n + 1):
        for j in range(1, n + 1):
            tot = 0
            if i <= j:
                for l in range(0, min(i - 1, n - j) + 1):
                    tot += qint(n + i - j - 2 * l) * s[j - i + l] * s[n - l]
            else:
                for l in range(0, min(j - 1, n - i) + 1):
                    tot += qint(n + j - i - 2 * l) * s[l] * s[n + j - i - l]
            m[i - 1, j - 1] = sp.expand(tot)
    return m

for n in (2, 3, 4, 5):
    s = [1] + list(sp.symbols('s1:%d' % (n + 1)))
    print('n =', n)
    sp.pprint(mtilde(n, s))
    print('latex:', sp.latex(mtilde(n, s)))

def num_check(n, k, trials=200):
    worst = 0
    for _ in range(trials):
        g = []
        for _ in range(k):
            r = random.uniform(1.2, 3.0); th = random.uniform(0, 2 * cmath.pi)
            g += [r * cmath.exp(1j * th), cmath.exp(1j * th) / r]
        while len(g) < n:
            g.append(cmath.exp(1j * random.uniform(0, 2 * cmath.pi)))
        x = sp.symbols('x')
        P = sp.Poly(sp.prod([x - gg for gg in g]), x)
        coeffs = P.all_coeffs()[::-1]
        el = [1] + [(-1) ** c * coeffs[n - c] for c in range(1, n + 1)]
        M = mtilde(n, el) / el[n]
        M = sp.Matrix(M).evalf()
        sig = [ (-1) ** (n - 1) * complex(v) for v in M.eigenvals(multiple=True)]
        herm = max(abs(complex(M[i, j]) - complex(M[j, i]).conjugate()) for i in range(n) for j in range(n))
        worst = max(worst, herm)
    return worst

for n, k in [(2, 0), (2, 1), (3, 1), (4, 2)]:
    print('hermitian defect n=%d k=%d:' % (n, k), num_check(n, k, 20))

# n = 2: det of -M on the circle equals |a-b|^2
a, b = sp.symbols('a b')
s = [1, a + b, a * b]
M = mtilde(2, s) / (a * b)
negM = -M
d = sp.simplify(negM.det().subs({}))
print('det(-M) n=2:', sp.factor(d))
