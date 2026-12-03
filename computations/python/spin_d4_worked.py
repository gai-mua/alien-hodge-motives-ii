"""Worked example d = 4: the six twisted singlet link vectors in the convention of Def. spin-vector (left end i, right end
i+s, w = up_i down_j - down_i up_j, twisted by z, z^{-1} when i+s >= d), listed by their nonzero coordinates, and the exact
check <v_a, v_b> = (-1)^{d/2} (-2)^{m0} (z + 1/z)^{mT} with no gauge."""
import itertools, sympy as sp
from tl_gram import loops

z = sp.symbols('z', nonzero=True)
d = 4
order = [(-3, 3, 1, -1), (-1, -3, 3, 1), (-1, 1, -1, 1), (1, -1, -3, 3), (1, -1, 1, -1), (3, 1, -1, -3)]

def vec(a):
    v = {}
    arcs = [(i, (i + a[i]) % d, i + a[i] >= d) for i in range(d) if a[i] > 0]
    for ch in itertools.product((0, 1), repeat=len(arcs)):
        sp_ = ['?'] * d; c = sp.Integer(1)
        for (i, j, seam), x in zip(arcs, ch):
            if x == 0:
                sp_[i], sp_[j] = 'u', 'd'; c *= (z if seam else 1)
            else:
                sp_[i], sp_[j] = 'd', 'u'; c *= (-(1 / z) if seam else -1)
        v[''.join(sp_)] = v.get(''.join(sp_), 0) + c
    return v

def inner(u, v):
    # conjugate-linear in the first argument, |z| = 1: conj(z) = 1/z
    return sp.simplify(sum(sp.sympify(u.get(k, 0)).subs(z, 1 / z) * v.get(k, 0) for k in set(u) | set(v)))

V = [vec(a) for a in order]
for a, v in zip(order, V):
    print(a, {k: sp.simplify(c) for k, c in sorted(v.items())})
ok = True
for i, a in enumerate(order):
    row = []
    for j, b in enumerate(order):
        m0, mT = loops(a, b, d)
        target = (-1) ** (d // 2) * (-2) ** m0 * (z + 1 / z) ** mT
        val = inner(V[i], V[j])
        ok &= sp.simplify(val - target) == 0
        row.append(sp.factor(val))
    print(row)
print('exact identity without gauge:', ok)
