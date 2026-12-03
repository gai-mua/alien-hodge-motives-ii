"""Layer I invariants of the alien forms G(T) of the fourfold of Theorem B: pivots, discriminant, Hasse invariants
at all relevant primes, and the product formula. Also the trivial part of codimension two."""
from fractions import Fraction as Fr
from sympy import factorint, Matrix, Rational

def G4(T):
    return [[4, T, -2, T*T, -2*T, T],
            [T, 4, -2*T, T, -2, T*T],
            [-2, -2*T, 4, -2, T, -2*T],
            [T*T, T, -2, 4, -2*T, T],
            [-2*T, -2, T, -2*T, 4, -2],
            [T, T*T, -2*T, T, -2, 4]]

def pivots(A):
    n = len(A); M = Matrix(A)
    minors = [Rational(1)] + [M[:k, :k].det() for k in range(1, n + 1)]
    return [Fr(int((minors[k] / minors[k-1]).p), int((minors[k] / minors[k-1]).q)) for k in range(1, n + 1)]

def sqfree(x):
    x = Fr(x); num, den = x.numerator, x.denominator
    v = num * den
    s = -1 if v < 0 else 1
    out = 1
    for p, e in factorint(abs(v)).items():
        if e % 2: out *= p
    return s * out

def vp(a, p):
    k = 0
    while a % p == 0:
        a //= p; k += 1
    return k, a

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def hilbert(a, b, p):
    a, b = sqfree(a), sqfree(b)
    if p == 'inf':
        return -1 if (a < 0 and b < 0) else 1
    al, u = vp(a, p); be, v = vp(b, p)
    if p != 2:
        r = (-1) ** (al * be * ((p - 1) // 2))
        r *= legendre(u, p) ** be * legendre(v, p) ** al
        return r
    eps = lambda x: ((x - 1) // 2) % 2
    om = lambda x: ((x * x - 1) // 8) % 2
    e = eps(u) * eps(v) + al * om(v) + be * om(u)
    return (-1) ** (e % 2)

def hasse(d, p):
    r = 1
    for i in range(len(d)):
        for j in range(i + 1, len(d)):
            r *= hilbert(d[i], d[j], p)
    return r

def report(name, d):
    disc = 1
    for x in d: disc *= x
    primes = {2}
    for x in d:
        for q in factorint(abs(x.numerator)).keys(): primes.add(q)
        for q in factorint(abs(x.denominator)).keys(): primes.add(q)
    primes = sorted(primes)
    hs = {p: hasse(d, p) for p in primes}
    hinf = hasse(d, 'inf')
    prod = hinf
    for p in primes: prod *= hs[p]
    print(name, 'pivots', [str(x) for x in d])
    print('   disc class', sqfree(disc), ' Hasse', hs, ' inf', hinf, ' product', prod, ' negatives', sum(1 for x in d if x < 0))

for T in (Fr(-8, 9), Fr(-16, 9), Fr(6, 25), Fr(-38, 25)):
    A = [[Rational(x.numerator, x.denominator) if isinstance(x, Fr) else Rational(x) for x in row] for row in G4(T)]
    report('T=%s' % T, pivots(A))

# blind twin: same finite invariants, four negative squares
report('twin <1,1,1,1> vs <-1,-1,-1,-1>', [Fr(-1)] * 4)
report('reference <1,1,1,1>', [Fr(1)] * 4)
