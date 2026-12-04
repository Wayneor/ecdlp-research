"""Exact Semaev S4 and its elementary-symmetric representation, in sparse form."""

from collections import defaultdict
from functools import lru_cache
from math import comb


def variables(count):
    """Return each variable as a sparse integer polynomial."""
    return tuple(
        {tuple(int(j == i) for j in range(count)): 1}
        for i in range(count)
    )


def accumulate(poly, key, value):
    total = poly.get(key, 0) + value
    if total:
        poly[key] = total
    else:
        poly.pop(key, None)


def add(left, right, factor=1):
    result = left.copy()
    for key, coefficient in right.items():
        accumulate(result, key, factor * coefficient)
    return result


def mul(left, right):
    result = {}
    for u, cu in left.items():
        for v, cv in right.items():
            exponents = tuple(i + j for i, j in zip(u, v))
            accumulate(result, exponents, cu * cv)
    return result


def square(polynomial):
    return mul(polynomial, polynomial)


def s3_coefficients(x, y, a, b):
    """Coefficients of T^2, T, 1 in S3(x,y,T) for Y^2=X^3+aX+b."""
    xy = mul(x, y)
    x_plus_y = add(x, y)
    leading = square(add(x, y, -1))
    middle = add(mul(x_plus_y, add(xy, a)), b, 2)
    middle = {key: -2 * coefficient for key, coefficient in middle.items()}
    constant = add(square(add(xy, a, -1)), mul(b, x_plus_y), -4)
    return leading, middle, constant


def expanded_s4():
    x1, x2, x3, r, a, b = variables(6)
    A, B, C = s3_coefficients(x1, x2, a, b)
    D, E, F = s3_coefficients(x3, r, a, b)
    # Determinant of the 4-by-4 Sylvester matrix for quadratics.
    af_cd = add(mul(A, F), mul(C, D), -1)
    ae_bd = add(mul(A, E), mul(B, D), -1)
    bf_ce = add(mul(B, F), mul(C, E), -1)
    return add(square(af_cd), mul(ae_bd, bf_ce), -1)


x, y, z = variables(3)
ELEMENTARY = (
    add(add(x, y), z),
    add(add(mul(x, y), mul(x, z)), mul(y, z)),
    mul(mul(x, y), z),
)


@lru_cache(maxsize=None)
def elementary_product(i, j, k):
    result = {(0, 0, 0): 1}
    for base, power in zip(ELEMENTARY, (i, j, k)):
        for _ in range(power):
            result = mul(result, base)
    return result


def symmetrize(expanded):
    # Fixing a monomial of R,a,b gives an independent symmetric polynomial.
    slices = defaultdict(dict)
    for exponents, coefficient in expanded.items():
        slices[exponents[3:]][exponents[:3]] = coefficient

    result = {}
    for tail, remaining in slices.items():
        while remaining:
            leading = max(remaining)
            i, j, k = leading
            if not i >= j >= k:
                raise ValueError("Input polynomial is not symmetric in x1,x2,x3")
            # e1^(i-j) e2^(j-k) e3^k has leading term x1^i x2^j x3^k.
            powers = (i - j, j - k, k)
            coefficient = remaining[leading]
            result[powers + tail] = coefficient
            for key, value in elementary_product(*powers).items():
                accumulate(remaining, key, -coefficient * value)
    return result


def trinomial_terms(power):
    """Exponents and coefficients of (u+v+w)^power."""
    for i in range(power + 1):
        for j in range(power - i + 1):
            yield (i, j, power - i - j), comb(power, i) * comb(power - i, j)


def reexpand(symmetric):
    """Substitute e1,e2,e3 via their multinomial expansions."""
    result = {}
    for (i, j, k, r, a, b), coefficient in symmetric.items():
        for (u, v, w), c1 in trinomial_terms(i):
            for (xy, xz, yz), c2 in trinomial_terms(j):
                powers = (u + xy + xz + k, v + xy + yz + k, w + xz + yz + k)
                accumulate(result, powers + (r, a, b), coefficient * c1 * c2)
    return result


def build_forms():
    """Return S4 in (x1,x2,x3,R,a,b) and (e1,e2,e3,R,a,b), respectively."""
    expanded = expanded_s4()
    symmetric = symmetrize(expanded)
    if reexpand(symmetric) != expanded:
        raise ArithmeticError("Coefficient mismatch after elementary substitution")
    return expanded, symmetric
