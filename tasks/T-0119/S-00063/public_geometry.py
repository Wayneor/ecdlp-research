"""Reproduce the geometry preview using only public curve coefficients and order metadata."""
import json
from math import isqrt
from pathlib import Path


def main():
    curve = json.loads(Path(__file__).with_name("geometry_input.json").read_text(encoding="utf-8"))
    p, a, b, order = (int(curve[k]) for k in ("p", "a", "b", "published_order"))
    assert p > 3 and b % p and (4*a**3 + 27*b*b) % p and (p+1-order)**2 <= 4*p
    symbol = pow(b, (p-1)//2, p)
    assert symbol in (1, p-1)
    zero_points = 1 + (1 if symbol == 1 else -1)
    hasse = isqrt(4*p)
    # Among all affine points with nonzero x there are at least p-H-2.
    # |n_square-n_nonsquare| <= H+1 by the companion-curve identity.
    lower_population = p-hasse-2
    assert lower_population > 0
    # Exact check that (H+1)/(2*(p-H-2)) < 3.30 * 10^(-39).
    assert (hasse+1)*10**41 < 330*2*lower_population
    t = p+1-order
    n2 = p*p+1-(t*t-2*p)
    assert n2 == order*(p+1+t) and (n2-order) % 2 == 0
    return dict(ok=True, instance=curve["instance"], x_zero_points=zero_points,
                max_abs_square_fraction_minus_half="3.30e-39 (strict)",
                bound_numerator=str(hasse+1), bound_denominator=str(2*lower_population),
                degree2_rational_from_published_order=str(n2),
                degree2_closed_from_published_order=str((n2-order)//2))


if __name__ == "__main__":
    print(json.dumps(main()))
