"""Exact exclusion of five positive roots. No numerical tolerances or saved tree."""

from flint import fmpz_mpoly_ctx
from itertools import permutations
from collections import Counter
from math import comb, prod

if not __debug__:
    raise ValueError("Run without -O")
ctx = fmpz_mpoly_ctx.get(("t", "a", "b", "v"))
t, a, b, v = ctx.gens()


def exact(f, g):
    q = f // g
    assert q * g == f
    return q


def primitive(f):
    return exact(f, int(f.content()))


def build(side):
    m = side * v
    A = a * (1 - m) ** 2
    B = (a + b) * (1 + m) ** 2
    h = t + 2 * a + b + 2 * m * b - m * m
    q = b - 2 * m
    r = -1 - h
    s = B - A - q
    u = h - A - B
    I = 12 * u - 3 * q * s + r**2
    J = 72 * r * u + 9 * q * r * s - 27 * s**2 - 27 * q**2 * u - 2 * r**3

    def d(f):
        return f.derivative(0)

    L = 4 * I**3 - J**2
    D = 2 * I * d(J) - 3 * J * d(I)
    F = D * (3 * d(d(L)) + d(J) ** 2 - 9 * I * d(I) ** 2) - 3 * d(L) * d(D)
    assert F.degrees()[0] == 6
    C = [
        ctx.from_dict({(0, *idx[1:]): z for idx, z in F.terms() if idx[0] == 6 - i})
        for i in range(7)
    ]
    assert C[0] == 839808
    P = C[4]
    Q = exact(C[5], 1 - v * v)
    Z = exact(C[6], (1 - v * v) ** 2)
    checks = dict(zip(["C1", "C2", "C3", "P", "Q", "Z"], C[1:4] + [P, Q, Z]))
    p = [6 + 0 * a]
    for k in range(1, 7):
        p.append(
            -sum(C[i] * C[0] ** (i - 1) * p[k - i] for i in range(1, k))
            - k * C[k] * C[0] ** (k - 1)
        )

    def moment(k):
        return sum(comb(k, i) * 6**i * p[i] * (-p[1]) ** (k - i) for i in range(k + 1))

    S4 = moment(4)
    checks["mix"] = primitive(moment(2) ** 2 - S4) + 2048 * b * primitive(
        6 * p[2] - p[1] ** 2
    )
    c = [exact(f * 60, comb(6, i)) for i, f in enumerate(C)]
    if side == 1:
        checks["S4"] = S4
        for i in (3, 4):
            checks["N" + str(i)] = c[i] ** 2 - c[i - 1] * c[i + 1]
        checks["H4"] = sum(
            (-1) ** sum(pi[i] > pi[j] for j in range(4) for i in range(j))
            * prod(p[i + pi[i]] for i in range(4))
            for pi in permutations(range(4))
        )
    else:
        for i in (0, 1):
            r, s, u, w = c[i : i + 4]
            checks["G" + str(i)] = (
                4 * (s * s - r * u) * (u * u - s * w) - (s * u - r * w) ** 2
            )
        V = exact(Q - 2 * (a + b) * P, 1 - v)
        H = 54 * (a + 2) ** 2 * C[3] + V
        j = exact(H.subs({3: 1}), 2 * a - b + 6)
        p0 = exact(-P.subs({3: 1}), 2 * a - b + 6)
        assert p0 == 419904 * (a + b) * (8 * a + b * b + 4 * b + 4) ** 2
        checks["V"] = V
        checks["W"] = exact(p0 * H + j * P, 1 - v)
        checks["K"] = exact(2 * (a + b) * p0 * H + j * Q, 1 - v)
    return checks


def reverse(f, i, n):
    return ctx.from_dict({k[:i] + (n - k[i],) + k[i + 1 :]: z for k, z in f.terms()})


def transform(f, i, low, mult=2):
    # upper substitution z=1+mult*w, lower z=w/(w+mult)
    n = f.degrees()[i]
    args = list(ctx.gens())
    args[i] = 1 + mult * args[i]
    if low:
        f = reverse(f, i, n)
    f = f.compose(*args)
    return reverse(f, i, n) if low else f


def strict_sign(f, open_x):
    sign = 0
    active = False
    for (_, i, j, k), value in f.terms():
        s = 1 if value > 0 else -1
        if sign and s != sign:
            return 0
        sign = s
        if j == k == 0 and (open_x or i == 0):
            active = True
    return sign if active else 0


def exclude(sign, names):
    cuts = set(range(7))
    for i, name in enumerate(names[:6], 1):
        s = sign(name)
        if s:
            cuts = {r for r in cuts if s == (-1) ** (i + int(i > r))}
        if not cuts:
            return "variation"
    for name in names[6:]:
        if name in ("V", "W", "K"):
            break
        if sign(name) < 0:
            return name
    if cuts == {0} and "V" in names:
        if sign("V") < 0:
            return "V"
        if sign("W") < 0 and sign("K") < 0:
            return "pair"


def run(side, limit=25):
    tests = build(side)
    polys = {
        k: transform(primitive(f.compose(t, a * (2 + a), b * (1 + a), v)), 3, True, 1)
        for k, f in tests.items()
    }
    names = list(polys)
    leaves = Counter()
    depths = Counter()

    def visit(get, depth, open_x):
        rule = exclude(lambda name: strict_sign(get(name), open_x), names)
        if rule:
            leaves[rule] += 1
            depths[depth] += 1
            return
        if depth >= limit:
            raise ValueError("Unresolved box")
        axis = 1 + depth % 3
        for low in [True, False]:
            cache = {}

            def child(name):
                if name not in cache:
                    cache[name] = transform(get(name), axis, low)
                return cache[name]

            visit(child, depth + 1, open_x and (axis != 1 or low))

    visit(polys.__getitem__, 0, True)
    print(
        "side",
        side,
        "leaves",
        sum(leaves.values()),
        "max depth",
        max(depths),
        sorted(leaves.items()),
        flush=True,
    )
    return leaves


if __name__ == "__main__":
    for side in [1, -1]:
        run(side)
