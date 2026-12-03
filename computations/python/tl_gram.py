"""Periodic semi-meander Gram matrices of Tian-Xiao (Duke 2019, Sec. 3.2, Thm 3.5) for r = g/2.

  python3 -B tools/tl_gram.py

<a|b> = (-2)^{m0(a,b)} T^{mT(a,b)}; by TX Thm 4.3(3)/4.4 the intersection matrix of the Goren-Oort cycles on the
pi-isotypic part equals Delta * G(T) * Delta (Delta positive diagonal, entries p^{l(a)/2}) tensor the Petersson form
on the definite Shimura set, with T^2 = (alpha+beta)^2/(alpha beta) = 4 cos^2(theta) under Ramanujan.
We record the signature of G(T) on the Ramanujan interval |T| < 2.
"""
import itertools
import sys

import numpy as np


def meanders(g):
    out = []
    odd = [s for s in range(1, g) if s % 2 == 1]

    def rec(sig, i):
        while i < g and sig[i] is not None:
            i += 1
        if i == g:
            arcs = [(j, j + sig[j]) for j in range(g) if sig[j] > 0]
            ext = [(a + k * g, b + k * g) for (a, b) in arcs for k in (-1, 0, 1)]
            for (a, b), (c, d) in itertools.combinations(ext, 2):
                if a < c < b < d or c < a < d < b:
                    return
            out.append(tuple(sig))
            return
        for s in odd:
            for sgn in (1, -1):
                j = (i + sgn * s) % g
                if j == i or sig[j] is not None:
                    continue
                new = list(sig)
                new[i] = sgn * s
                new[j] = -sgn * s
                rec(new, i + 1)

    rec([None] * g, 0)
    return sorted(set(out))


def loops(a, b, g):
    seen = set()
    m0 = mT = 0
    for x0 in range(g):
        if x0 in seen:
            continue
        x = x0
        while True:
            seen.add(x % g)
            x = x + a[x % g]
            seen.add(x % g)
            x = x + b[x % g]
            if x % g == x0:
                break
        if x == x0:
            m0 += 1
        else:
            mT += 1
    return m0, mT


def gram(g, T):
    M = meanders(g)
    G = np.zeros((len(M), len(M)))
    for i, a in enumerate(M):
        for j, b in enumerate(M):
            m0, mT = loops(a, b, g)
            G[i, j] = (-2.0) ** m0 * T ** mT
    return M, G


def spin_vector(a, g, phi):
    """Twisted singlet link state of semi-meander `a` in (C^2)^{tensor g}: each arc (i -> j) carries
    |up_i down_j> - |down_i up_j>; an arc crossing the seam is twisted by e^{+-i phi}."""
    v = np.zeros(2 ** g, complex)
    arcs = [(i, (i + a[i]) % g, (i + a[i]) >= g) for i in range(g) if a[i] > 0]
    for choice in itertools.product((0, 1), repeat=len(arcs)):
        spins = [None] * g
        c = 1 + 0j
        for (i, j, seam), ch in zip(arcs, choice):
            spins[i], spins[j] = (0, 1) if ch == 0 else (1, 0)
            c *= 1 if ch == 0 else -1
            if seam:
                c *= np.exp(1j * phi) if ch == 0 else np.exp(-1j * phi)
        v[sum(s << k for k, s in enumerate(spins))] += c
    return v


def spin_realization_residual(g, phi):
    """max | (-1)^{g/2} G(2 cos phi) - E (V V^*) E | for the sign gauge E (R8: Gram realization)."""
    M, G = gram(g, 2 * np.cos(phi))
    V = np.array([spin_vector(a, g, phi) for a in M])
    Gs = V.conj() @ V.T
    R = (-1) ** (g // 2) * G
    e = np.sign((R[0] / Gs[0]).real)
    return float(np.max(np.abs(R - np.outer(e, e) * Gs)))


def minors(g):
    """Exact leading principal minors of (-1)^{g/2} G(T) (sympy); positive on |T| < 2 is Sylvester's criterion."""
    import sympy as sp  # noqa: PLC0415

    T = sp.symbols("T")
    M = meanders(g)
    G = sp.Matrix(len(M), len(M), lambda i, j: (-2) ** loops(M[i], M[j], g)[0] * T ** loops(M[i], M[j], g)[1])
    s = (-1) ** (g // 2)
    return [sp.factor((s * G)[:k, :k].det()) for k in range(1, len(M) + 1)]


if __name__ == "__main__":
    if "--spin" in sys.argv:
        for g in (2, 4, 6, 8, 10):
            print("g", g, "spin realization residuals", [f"{spin_realization_residual(g, ph):.1e}" for ph in (0.3, 1.1, 2.0, 2.9)])
    if "--minors" in sys.argv:
        for k, m in enumerate(minors(4), 1):
            print("g=4 minor", k, m)
    for g in (2, 4, 6, 8):
        M, _ = gram(g, 0.0)
        line = []
        for T in (0.0, 0.5, 1.0, 1.5, 1.9, 1.99, 2.5):
            _, G = gram(g, T)
            ev = np.linalg.eigvalsh(G)
            line.append(f"T={T}: (+{int((ev > 1e-9).sum())},-{int((ev < -1e-9).sum())},0:{int((abs(ev) <= 1e-9).sum())})")
        print(f"g={g} cycles={len(M)} | " + "  ".join(line))
