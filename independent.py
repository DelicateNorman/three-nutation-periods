"""Independent integer proof of the two half-open covers.

Use Python 3, NumPy and SymPy. No external input, floating point tests,
precomputed polynomials, or reference counts are required.
"""

from collections import Counter
from functools import lru_cache
from math import comb

import numpy as np
import sympy as s


def need(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


a, b, v, t, z = s.symbols("a b v t z")


def derive(side):
    m = side * v
    A = a * (1 - m) ** 2
    B = (a + b) * (1 + m) ** 2
    linear = b - 2 * m
    h0 = 2 * a + b + 2 * m * b - m * m
    U = m + z
    f = (1 - U**2) * (h0 + t - linear * U - U**2) - A * (1 + U) - B * (1 - U)
    d0 = 1 - m * m
    D = d0 + 2 * a + b * (1 - m)
    shifted = t * (d0 - 2 * m * z - z * z) - z * z * (D - (2 * m + b) * z - z * z)
    need(s.expand(shifted - f) == 0, "quartic translation")

    # Monic quartic in the displacement z.
    def pp(x):
        return s.Poly(x, t, a, b, v, domain=s.ZZ)

    p, q, r, s0 = map(pp, (2 * m + b, -D - t, -2 * m * t, t * d0))
    I = 12 * s0 - 3 * p * r + q * q
    J = 72 * q * s0 + 9 * p * q * r - 27 * r * r - 27 * p * p * s0 - 2 * q * q * q
    L = 4 * I**3 - J**2
    d = lambda x: x.diff(t)
    H = 2 * I * d(J) - 3 * J * d(I)
    # Direct determinant form of the scalar equation.
    num = (
        36 * H * L * d(d(L)) - 3 * H * (d(L) ** 2 - 4 * I * H**2) - 36 * L * d(L) * d(H)
    )
    minus36R = num.exquo(12 * L)
    need(minus36R.degree(t) == 6, "degree")
    by = [{} for _ in range(7)]
    for (k, *idx), val in minus36R.terms():
        by[6 - k][tuple(idx)] = val
    C = [s.Poly.from_dict(item, a, b, v, domain=s.ZZ) for item in by]
    need(C[0] == 839808, "leading term")
    return C


def pol(f):
    return s.Poly(f, a, b, v, domain=s.ZZ)


def prim(f):
    content, result = f.primitive()
    need(content > 0, "zero polynomial")
    return result


def build(side):
    C = derive(side)
    P = C[4]
    Q = C[5].exquo(pol(1 - v**2))
    Z = C[6].exquo(pol((1 - v**2) ** 2))
    tests = dict(zip(("C1", "C2", "C3", "P", "Q", "Z"), C[1:4] + [P, Q, Z]))

    # Newton sums of the roots multiplied by the leading coefficient.
    e = [C[i] * 839808 ** (i - 1) for i in range(1, 7)]
    p = [pol(6)]
    for k, g in enumerate(e, 1):
        p.append(-k * g - sum(e[i - 1] * p[k - i] for i in range(1, k)))

    def centered(k):
        return sum(comb(k, i) * p[i] * (-p[1]) ** (k - i) * 6**i for i in range(k + 1))

    def schur(i, j):
        return 6 * p[i + j] - p[i] * p[j]

    S4 = centered(4)
    tests["mix"] = prim(centered(2) ** 2 - S4) + pol(2048 * b) * prim(schur(1, 1))

    d = [(60 // comb(6, i)) * f for i, f in enumerate(C)]
    if side == 1:
        tests["S4"] = S4
        for k in (3, 4):
            tests[f"N{k}"] = d[k] ** 2 - d[k - 1] * d[k + 1]
        # Determinant of 6 times the Schur complement of p[0].
        # This is 36 times the four-by-four determinant.
        r, w, u, h, y, q = (schur(i, j) for i in (1, 2, 3) for j in range(i, 4))
        tests["H4"] = r * (h * q - y * y) - w * (w * q - u * y) + u * (w * y - u * h)
    else:
        for k in (0, 1):
            r, w, u, h = d[k : k + 4]
            tests[f"G{k}"] = (
                4 * (w * w - r * u) * (u * u - w * h) - (w * u - r * h) ** 2
            )
        den = pol(1 - v)
        d1 = pol(2 * a - b + 6)
        base = pol(a + b)
        V = (Q - 2 * base * P).exquo(den)
        H = 54 * pol((a + 2) ** 2) * C[3] + V
        j = pol(H.eval(v, 1).as_expr()).exquo(d1)
        p0 = -pol(P.eval(v, 1).as_expr()).exquo(d1)
        need(
            p0 == pol(419904 * (a + b) * (8 * a + b * b + 4 * b + 4) ** 2),
            "boundary identity",
        )
        tests["V"] = V
        tests["W"] = (p0 * H + j * P).exquo(den)
        tests["K"] = (2 * base * p0 * H + j * Q).exquo(den)
    return tests


@lru_cache(None)
def row(i, j):
    # Coefficients of x^i (x+2)^i (1+x)^j.
    out = [0] * (2 * i + j + 1)
    for p in range(i + 1):
        for q in range(j + 1):
            out[i + p + q] += comb(i, p) * 2 ** (i - p) * comb(j, q)
    return out


@lru_cache(None)
def matrix(n, branch):
    # Column i transforms the monomial y^i. Clear denominators to degree n-1.
    if branch == 2:  # v=y/(1+y) at the root
        T = [
            [comb(n - 1 - i, j - i) if i <= j else 0 for i in range(n)]
            for j in range(n)
        ]
    elif branch == 1:  # lower half, y=x/(2+x)
        T = [
            [
                2 ** (n - 1 - j) * comb(n - 1 - i, j - i) if i <= j else 0
                for i in range(n)
            ]
            for j in range(n)
        ]
    elif branch == 0:  # upper half, y=1+2x
        T = [[2**j * comb(i, j) for i in range(n)] for j in range(n)]
    else:
        raise ValueError("branch")
    return np.array(T, dtype=object)


def move(poly, axis, branch):
    F = np.moveaxis(poly, axis, 0)
    n = len(F)
    G = matrix(n, branch) @ F.reshape(n, -1)
    return np.moveaxis(G.reshape(F.shape), 0, axis)


def init(poly):
    # a=x(x+2), b=y(1+x), v=z/(1+z). All entries are Python integers.
    f = prim(poly)
    n = max(2 * i + j for i, j, k in f.monoms())
    T = np.zeros((n + 1, int(f.degree(b)) + 1, int(f.degree(v)) + 1), dtype=object)
    for (i, j, k), coeff in f.terms():
        for l, c in enumerate(row(i, j)):
            T[l, j, k] += int(coeff) * c
    return move(T, 2, 2)


def sign(F, open_x):
    # A coefficient on the x axis suffices exactly when x is strictly positive.
    active = F[:, 0, 0] if open_x else F[:1, 0, 0]
    if active.min() < 0 and F.max() <= 0:
        return -1
    if active.max() > 0 and F.min() >= 0:
        return 1
    return 0


def exclude(polys, open_x):
    # With five variations the alternating template can flip once, after
    # index r. Allow all remaining r in [lo,hi], including r=6 (no flip).
    lo, hi = 0, 6
    for i, (name, F) in enumerate(polys.items(), 1):
        if name == "W":
            if hi == 0 and sign(F, open_x) < 0 and sign(polys["K"], open_x) < 0:
                return "pair"
            break
        u = sign(F, open_x)
        if not u:
            continue
        if i <= 6:
            if u == (-1) ** i:
                lo = max(lo, i)
            else:
                hi = min(hi, i - 1)
            if lo > hi:
                return "variation"
        elif u < 0 and (name != "V" or hi == 0):
            return name
    return None


def cover(side, limit=24):
    counts = Counter()
    levels = Counter()
    pending = [({name: init(f) for name, f in build(side).items()}, "")]
    while pending:
        p, path = pending.pop()
        # Each compact interval is left closed and right open, except that
        # the global first-coordinate endpoint zero is excluded.
        hit = exclude(p, "0" not in path[::3])
        if hit:
            levels[len(path)] += 1
            counts[hit] += 1
            continue
        need(len(path) < limit, f"unresolved side {side} path {path}")
        for d in (0, 1):
            pending.append(
                ({i: move(f, len(path) % 3, d) for i, f in p.items()}, path + str(d))
            )
    depth = max(levels)
    need(
        sum(m * 2 ** (depth - l) for l, m in levels.items()) == 2**depth, "cover volume"
    )
    print(
        "side",
        side,
        "leaves",
        sum(counts.values()),
        "max depth",
        depth,
        sorted(counts.items()),
        flush=True,
    )
    return counts


if __name__ == "__main__":
    for side in (1, -1):
        cover(side)
