"""Exhaustive x-coordinate distribution check for the smallest public curve I-016.

Run this optional, independent check with python3 i016_exact.py.
Both point populations have odd order, so each affine x in a support has
exactly two preimages. Uniform affine points induce uniform supported x's.
"""
import json


P, A, B = 11224163, 7375863, 12814
G = (2182593, 2348868)
N = 2244733


def subgroup_support():
    flags = bytearray(P)
    gx, gy = G
    x, y = G
    for k in range(1, (N + 1) // 2):
        if flags[x]:
            raise ArithmeticError("Repeated x before exhausting inverse pairs")
        flags[x] = 1
        if k == 1:
            slope = (3*x*x + A) * pow(2*y, -1, P) % P
        else:
            slope = (y-gy) * pow(x-gx, -1, P) % P
        next_x = (slope*slope - x - gx) % P
        next_y = (slope*(x-next_x) - y) % P
        if k == (N-1)//2 and (x, (-y) % P) != (next_x, next_y):
            raise ArithmeticError("Endpoint does not reflect across the x-axis")
        x, y = next_x, next_y
    return flags


def exact():
    if (G[1]**2 - G[0]**3 - A*G[0] - B) % P:
        raise ArithmeticError("Generator off curve")
    subgroup = subgroup_support()
    squares = bytearray(P)
    for y in range(1, (P + 1)//2):
        squares[y*y % P] = 1
    size_h = (N - 1)//2
    size_e = (5*N - 1)//2
    h16, e16 = [0]*16, [0]*16
    h5, e5 = [0]*5, [0]*5
    ch = ce = dfield = dcurve = 0
    for x, in_h in enumerate(subgroup):
        rhs = ((x*x + A)*x + B) % P
        if rhs == 0:
            raise ArithmeticError("Unexpected rational 2-torsion")
        in_e = squares[rhs]
        if in_h:
            if not in_e:
                raise ArithmeticError("Subgroup coordinate absent from curve")
            h16[x % 16] += 1
            h5[x % 5] += 1
        if in_e:
            e16[x % 16] += 1
            e5[x % 5] += 1
        ch += in_h
        ce += in_e
        dfield = max(dfield, abs(P*ch - (x+1)*size_h))
        dcurve = max(dcurve, abs(size_e*ch - size_h*ce))
    if (ch, ce) != (size_h, size_e):
        raise ArithmeticError("Unexpected support sizes")
    return {
        "ok": True, "instance": "I-016", "p": P,
        "subgroup_x_support": ch, "full_curve_x_support": ce,
        "exact_ks_subgroup_vs_field": dfield/(P*ch),
        "exact_ks_subgroup_vs_full_curve": dcurve/(ce*ch),
        "total_variation_subgroup_vs_field": 1-ch/P,
        "total_variation_subgroup_vs_full_curve": 1-ch/ce,
        "low_nibble_counts": {"subgroup": h16, "full_curve": e16},
        "mod_five_counts": {"subgroup": h5, "full_curve": e5},
    }


if __name__ == "__main__":
    print(json.dumps(exact(), sort_keys=True))
