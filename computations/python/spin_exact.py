"""Exact verification of the spin-chain Gram identity (SC2 R12, Theorem A, quaternionic family).

  python3 -B tools/spin_exact.py [gmax]

For every pair (a, b) of periodic semi-meanders with g nodes and g/2 arcs, compute exactly, as a Laurent polynomial in
z = e^{i phi} (with conj z = 1/z), the inner product <v_a, v_b> of the twisted singlet link states, and compare with
(-1)^{g/2} (-2)^{m0(a,b)} (z + 1/z)^{mT(a,b)}.  Integer arithmetic only.
"""
import itertools
import sys
from collections import defaultdict
from math import comb

import tl_gram as TL


def state(a, g):
    """dict: spin configuration (int) -> Laurent polynomial {exponent: coeff}."""
    arcs = [(i, (i + a[i]) % g, (i + a[i]) >= g) for i in range(g) if a[i] > 0]
    out = {}
    for choice in itertools.product((0, 1), repeat=len(arcs)):
        spins = [0] * g
        sign, e = 1, 0
        for (i, j, seam), ch in zip(arcs, choice):
            spins[i], spins[j] = (0, 1) if ch == 0 else (1, 0)
            if ch == 1:
                sign = -sign
            if seam:
                e += 1 if ch == 0 else -1
        key = sum(s << k for k, s in enumerate(spins))
        out.setdefault(key, defaultdict(int))
        out[key][e] += sign
    return out


def inner(va, vb):
    res = defaultdict(int)
    for k, pa in va.items():
        pb = vb.get(k)
        if pb is None:
            continue
        for ea, ca in pa.items():
            for eb, cb in pb.items():
                res[eb - ea] += ca * cb  # conj(z^ea) z^eb
    return {e: c for e, c in res.items() if c}


def target(m0, mT, g):
    res = defaultdict(int)
    for k in range(mT + 1):
        res[mT - 2 * k] += comb(mT, k)
    s = (-1) ** (g // 2) * (-2) ** m0
    return {e: s * c for e, c in res.items() if c}


def check(g):
    M = TL.meanders(g)
    V = [state(a, g) for a in M]
    bad = 0
    for i, a in enumerate(M):
        for j in range(i, len(M)):
            m0, mT = TL.loops(a, M[j], g)
            if inner(V[i], V[j]) != target(m0, mT, g):
                bad += 1
    return len(M), bad


if __name__ == "__main__":
    gmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
    for g in range(2, gmax + 1, 2):
        n, bad = check(g)
        print(f"g={g}: {n} semi-meanders, {n * (n + 1) // 2} pairs, mismatches {bad}")
