"""SC2 R0 checks (2026-11-29). System python3 (sympy).

  python3 -B tools/r0_spin_test.py

1. Node-1 S block: is W = Sym^2 / Ad^0 of a weight-3 newform?  Test: a_q^2 = chi(q) q^2 (tW + 2) must lie in a
   fixed number field, so the square classes must form a finite set.  (Result 11-29: 84 classes in 166 primes: refuted.)
2. Rank-7 R block: square class of the discriminant of the spin-factor trace quadratic at det = +1 primes.  Equals
   disc(R_B) by SO(4) = (SL2 x SL2)/mu2 (a forced identity, recorded as a structural check, not modularity evidence).
"""
import json
from fractions import Fraction as F
from pathlib import Path

from sympy import Poly, Rational, factor_list, factorint, symbols

DATA = Path(__file__).resolve().parents[2] / "out" / "m5" / "v20"
x = symbols("x")


def sqf(n):
    n = F(n)
    a = n.numerator * n.denominator
    s = 1
    for p, e in factorint(abs(a)).items():
        if e % 2:
            s *= p
    return s * (1 if a > 0 else -1)


def node1_sym2():
    d = json.load(open(DATA / "h2-exact-1000.json", encoding="utf-8"))
    cls = set()
    for r in d:
        q, t = r["q"], F(r["tW"])
        chi = 1 if q % 4 == 1 else -1
        A = chi * q * q * (t + 2)
        cls.add(sqf(A) if A else 0)
    print("node-1 S: primes", len(d), "distinct square classes of a_q^2:", len(cls))


def rank7_spin():
    d = json.load(open(DATA / "rank7-exact-v2.json", encoding="utf-8"))
    for wi, w in enumerate(d):
        blk = w["world"]["blocks"]["-1"]
        disc = 1
        for a in blk[2]:
            disc *= a
        seen = []
        for r in w["rows"]:
            for f in r["fits"]:
                co = [Rational(c) for c in f["rest"]]
                P = Poly(sum(c * x ** (len(co) - 1 - i) for i, c in enumerate(co)), x)
                for g, e in factor_list(P)[1]:
                    g = Poly(g, x)
                    if g.degree() != 4:
                        continue
                    c = [F(int(Rational(a).p), int(Rational(a).q)) for a in g.all_coeffs()]
                    c = [a / c[0] for a in c]
                    s, P2 = -c[1], c[2] - 2
                    seen.append((r["p"], sqf((P2 + 4) ** 2 - 4 * s * s)))
        print("world", wi, "disc(R_B) class", sqf(disc), "spin-trace classes", seen)


if __name__ == "__main__":
    node1_sym2()
    rank7_spin()
