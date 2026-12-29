"""Exhaustive sign checks and tests of failure paths."""

from itertools import product
import verify as V


def main():
    names = ["C1", "C2", "C3", "P", "Q", "Z", "V", "W", "K"]
    good = 0
    for sig in product((-1, 0, 1), repeat=6):
        row = [1] + [s for s in sig if s]
        if sum(p * q < 0 for p, q in zip(row, row[1:])) >= 5:
            good += 1
            # Any subset of the signs can be unknown to the tree.
            for mask in range(64):
                signs = dict(
                    zip(
                        names,
                        [s if (mask >> i) & 1 else 0 for i, s in enumerate(sig)]
                        + [0] * 3,
                    )
                )
                assert V.exclude(signs.get, names) is None
                if sig[0] == 1:
                    assert sig == (1, -1, 1, -1, 1, -1)
    print("Compatible ternary sign strings tested with all masks", good)
    a, b, v = V.a, V.b, V.v
    for x in [a, b, v]:
        assert V.strict_sign(-x, False) == 0
        assert V.strict_sign(-x, True) == (-1 if x == a else 0)
        assert V.strict_sign(x - 1, False) == 0
    assert V.strict_sign(a * a + a * b * v, True) == 1
    assert V.strict_sign(a * a + a * b * v, False) == 0
    f = 9 * a**3 * b * v + 3 * b * b * v - a + 1
    for i, x in enumerate([a, b, v], 1):
        n = f.degrees()[i]
        upper = V.transform(f, i, False)
        lower = V.transform(f, i, True)
        for z in (0, 1, 3):
            point = [0, 2, 3, 4]
            point[i] = z
            ans = 0
            for k, c in f.terms():
                q = int(c) * (z + 2) ** (n - k[i])
                for exponent, base in zip(k, point):
                    q *= base**exponent
                ans += q
            assert lower(*point) == ans
            check = point.copy()
            check[i] = 1 + 2 * z
            assert upper(*point) == f(*check)
    print("Open edge, internal seams and 18 coordinate substitutions passed")
    for action in (lambda: V.exact(1 + a * v, 1 - v), lambda: V.run(-1, 0)):
        try:
            action()
        except (AssertionError, ValueError):
            continue
        raise AssertionError("Failed to reject control")
    row = dict(zip(names, [1, 0, 0, 0, 0, 0, 0, -1, 0]))
    assert V.exclude(row.get, names) is None
    row["K"] = -1
    assert V.exclude(row.get, names) == "pair"
    row["C1"] = 0
    assert V.exclude(row.get, names) is None
    print("Inexact quotient, premature stop and invalid uses of the pair rejected")


if __name__ == "__main__":
    main()
