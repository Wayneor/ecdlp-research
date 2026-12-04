"""Verify square, nonsquare and zero x-coordinate counts on short Weierstrass curves.

Write chi(0)=0. For E:y^2=x^3+a*x+b with b nonzero and nonzero
discriminant in odd characteristic, C:v^2=b*u^3+a*u^2+1 is nonsingular.
The two right-hand cubics have the same polynomial discriminant,
-4*a^3-27*b^2. Both projective models add one point at infinity.

Let D be the number of affine pairs on E with nonzero square x minus
the number with nonsquare x. Summing the fibre size 1+chi(x^3+a*x+b)
against chi(x), its constant part vanishes. For x != 0 the remaining
summand equals chi(1+a/x^2+b/x^3), since x*(x^3+a*x+b) is x^4
times that expression. Invert x and then insert the missing u=0:
D=-t_C-1. Also n_zero=1+chi(b), and n_square+n_nonsquare=p-t_E-n_zero.
Thus n_square=(p-t_E-t_C-chi(b)-2)/2, and
n_nonsquare=(p-t_E+t_C-chi(b))/2.
"""

import hashlib
import json
from math import isqrt


def chi(n, p):
    a = pow(n % p, (p-1)//2, p)
    if a == p-1:
        return -1
    if a not in (0, 1):
        raise ArithmeticError("Euler character expected prime modulus")
    return a


def direct_counts(p, a, b, squares):
    """Literally enumerate affine (x,y) pairs. Classify x by the square set."""
    square = nonsquare = zero = 0
    for x in range(p):
        rhs = ((x*x+a)*x+b) % p
        for y in range(p):
            if y*y % p == rhs:
                if x == 0:
                    zero += 1
                elif x in squares:
                    square += 1
                else:
                    nonsquare += 1
    return square, nonsquare, zero


def predicted_counts(p, a, b):
    """Independently compute both traces by Euler sums; no affine pair table."""
    t_E = -sum(chi((x*x+a)*x+b, p) for x in range(p))
    # U=b*u, V=b*v gives the monic model V^2=U^3+a*U^2+b^2.
    t_C = -sum(chi((u+a)*u*u+b*b, p) for u in range(p))
    cb = chi(b, p)
    numerators = p-t_E-t_C-cb-2, p-t_E+t_C-cb
    if any(v % 2 for v in numerators):
        raise ArithmeticError("nonintegral predicted count")
    return (numerators[0]//2, numerators[1]//2, 1+cb), t_E, t_C


def check_prime(p, digest):
    squares = {y*y % p for y in range(1, p)}
    checked = {}
    with_two_torsion = 0
    min_d = max_d = None
    for a in range(p):
        for b in range(1, p):
            if (4*a**3 + 27*b*b) % p == 0:
                continue
            found = direct_counts(p, a, b, squares)
            predicted, t_E, t_C = predicted_counts(p, a, b)
            D = found[0]-found[1]
            assert found == predicted and D == -t_C-1, (p, a, b, found, predicted)
            assert (D+1)**2 <= 4*p and t_E*t_E <= 4*p
            with_two_torsion += any(((x*x+a)*x+b) % p == 0 for x in range(p))
            min_d = D if min_d is None else min(D, min_d)
            max_d = D if max_d is None else max(D, max_d)
            checked[a,b] = found, t_E, t_C
            record = json.dumps([p,a,b,*found,t_E,t_C],separators=(",",":"))+"\n"
            digest.update(record.encode("ascii"))

    scaling_pairs = twist_pairs = nonsquare_twists = 0
    for (a,b), (found,t_E,t_C) in checked.items():
        for d in range(1,p):
            # (x,y)->(d^2*x,d^3*y) preserves the square class of x.
            mapped = (a*pow(d,4,p) % p, b*pow(d,6,p) % p)
            assert checked[mapped] == (found,t_E,t_C)
            scaling_pairs += 1
            # In the quadratic twist (d^2*a,d^3*b) the companion isomorphism
            # is (u,v)->(u/d,v), even for a nonsquare twisting parameter.
            twist = (a*pow(d,2,p) % p, b*pow(d,3,p) % p)
            other, te, tc = checked[twist]
            sign = 1 if d in squares else -1
            assert te == sign*t_E and tc == t_C and other[0]-other[1] == found[0]-found[1]
            twist_pairs += 1
            nonsquare_twists += (sign == -1)
    return dict(p=p, models=len(checked), rational_two_torsion=with_two_torsion,
                min_difference=min_d, max_difference=max_d, scalings=scaling_pairs,
                twists=twist_pairs, nonsquare_twists=nonsquare_twists)


def main():
    primes = [p for p in range(3,44,2) if all(p%d for d in range(2,isqrt(p)+1))]
    digest = hashlib.sha256()
    rows = [check_prime(p,digest) for p in primes]
    return dict(ok=True, primes=len(rows), models=sum(r["models"] for r in rows),
                models_with_rational_two_torsion=sum(r["rational_two_torsion"] for r in rows),
                scalings=sum(r["scalings"] for r in rows), twists=sum(r["twists"] for r in rows),
                nonsquare_twists=sum(r["nonsquare_twists"] for r in rows),
                digest=digest.hexdigest(), rows=rows)


if __name__ == "__main__":
    print(json.dumps(main(),separators=(",",":")))
