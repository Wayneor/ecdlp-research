"""Reconstruct the T-0008/S-00025 polynomial without importing its artifact.

The public report defines S4 from the two quadratics in X at (x1,x2)
and (x3,xR). Build their Sylvester determinant by the Leibniz formula,
independently of its source's closed-form quadratic resultant.
"""
import hashlib
import itertools
from collections import defaultdict


VARIABLES = ("a", "b", "x1", "x2", "x3", "xR")
SHIFTS = tuple(32 ** i for i in range(len(VARIABLES)))


def quadratic(u, v):
    a, b = SHIFTS[:2]
    # Each multivariate exponent vector is encoded as six base-32 digits.
    # The coefficient products in each determinant term have degrees below 32.
    return (
        {2*u: 1, u+v: -2, 2*v: 1},
        {2*u+v: -2, u+2*v: -2, a+u: -2, a+v: -2, b: -4},
        {2*u+2*v: 1, a+u+v: -2, 2*a: 1, b+u: -4, b+v: -4},
    )


def determinant_expansion():
    f = quadratic(*SHIFTS[2:4])
    g = quadratic(*SHIFTS[4:6])
    matrix = [(*f, {}), ({}, *f), (*g, {}), ({}, *g)]
    sums = defaultdict(int)
    for columns in itertools.permutations(range(4)):
        inversions = sum(i > j for i, j in itertools.combinations(columns, 2))
        sign = (-1) ** inversions
        terms = [matrix[row][col].items() for row, col in enumerate(columns)]
        for (i, c0), (j, c1), (k, c2), (l, c3) in itertools.product(*terms):
            sums[i+j+k+l] += sign * c0 * c1 * c2 * c3
    return {tuple((key // power) % 32 for power in SHIFTS): value
            for key, value in sums.items() if value}


def canonical_digest(poly):
    # ASCII, ascending exponent tuple, comma separated, coefficient last, LF.
    lines = (",".join(map(str, (*idx, c))) + "\n" for idx, c in sorted(poly.items()))
    return hashlib.sha256("".join(lines).encode("ascii")).hexdigest()


if __name__ == "__main__":
    from symbolic import expanded_s4

    expanded = determinant_expansion()
    result = {(a, b, x, y, z, r): c for (x, y, z, r, a, b), c in expanded_s4().items()}
    if result != expanded:
        raise ValueError("Coefficient mismatch with reconstructed T-0008 polynomial")
    print(len(expanded), canonical_digest(expanded))
