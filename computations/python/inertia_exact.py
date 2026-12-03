"""Exact inertia of (-1)^{d/2} G(T) at T = +3 and T = -3 (integer matrices), d = 2..10, by symmetric Gaussian elimination
over the rationals with diagonal pivoting and 2x2 pivots when needed (Sylvester's law of inertia).
Since det G(T) = +-(T^2-4)^{t_d} is nonzero for |T| > 2, the inertia is constant on (2, oo) and on (-oo, -2)."""
from fractions import Fraction as Fr
import sys, time
from tl_gram import meanders, loops

def gram_int(g, T):
    M = meanders(g)
    s = (-1) ** (g // 2)
    G = [[Fr(s * (-2) ** loops(a, b, g)[0] * T ** loops(a, b, g)[1]) for b in M] for a in M]
    return G

TWO = 0
def inertia(A):
    A = [row[:] for row in A]
    n = len(A); pos = neg = zero = 0
    idx = list(range(n))
    while idx:
        # find a nonzero diagonal pivot
        k = next((i for i in idx if A[i][i] != 0), None)
        if k is not None:
            p = A[k][k]
            if p > 0: pos += 1
            else: neg += 1
            rest = [i for i in idx if i != k]
            for i in rest:
                if A[i][k] != 0:
                    f = A[i][k] / p
                    rowk = A[k]
                    rowi = A[i]
                    for j in rest:
                        if rowk[j] != 0:
                            rowi[j] -= f * rowk[j]
            idx = rest
            continue
        # all diagonal zero: find off-diagonal nonzero, use 2x2 pivot (one positive, one negative)
        pair = next(((i, j) for i in idx for j in idx if i < j and A[i][j] != 0), None)
        if pair is None:
            zero += len(idx); break
        i0, j0 = pair
        # replace row/col i0 by i0 + j0 to create a nonzero diagonal 2*A[i0][j0]
        global TWO
        TWO += 1
        d_new = A[i0][i0] + 2 * A[i0][j0] + A[j0][j0]
        for j in idx:
            if j != i0:
                A[i0][j] += A[j0][j]
        for j in idx:
            if j != i0:
                A[j][i0] = A[i0][j]
        A[i0][i0] = d_new
    return pos, neg, zero

for g in (2, 4, 6, 8, 10):
    for T in (3, -3):
        t0 = time.time()
        print(g, T, inertia(gram_int(g, T)), 'two-pivots', TWO, '%.1fs' % (time.time() - t0)); sys.stdout.flush()
