"""Reproduce the group-law checks and ordinary isogeny volcano examples."""

import json
import random

from velu import Velu, add, j_invariant, mul, on_curve, order, square_root


CASES = (
    # p, a, b, ell, a generator of a rational cyclic kernel
    (32771, 2, 3, 2, (32770, 0)),
    (32771, 2, 6, 3, (21662, 7307)),  # dual kernel has no rational generator
    (65521, 2, 7, 3, (524, 51320)),
    (65537, 2, 4, 5, (21820, 55785)),  # dual kernel x-polynomial is irreducible
    (65521, 2, 2, 5, (43644, 51857)),
)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def random_point(curve,rng):
    p,a,b = curve
    while True:
        x = rng.randrange(p)
        y = square_root(x**3+a*x+b,p)
        if y is not None:
            return x, (y if rng.getrandbits(1) else -y) % p


def sum_reference(curve, kernel, point):
    """Vélu's original translated-point sums, independent of the rational formula."""
    if point in kernel:
        return None
    p,_,_ = curve
    xx, yy = point
    for q in kernel:
        if q is not None:
            x,y = add(curve,point,q)
            xx += x-q[0]
            yy += y-q[1]
    return xx%p, yy%p


def rational_kernel_roots(curve,h):
    p,a,b = curve
    if len(h) == 2:
        roots = [-h[0]%p]
    else:
        root = square_root(h[1]**2-4*h[0],p)
        roots = [] if root is None else [(-h[1]+z)*pow(2,-1,p)%p for z in (root,-root)]
    rational_points = 1
    for x in roots:
        y = square_root(x**3+a*x+b,p)
        if y is not None:
            rational_points += 1 if y == 0 else 2
    return len(roots), rational_points


def check_maps(case, seed):
    p,a,b,ell,generator = case
    curve = p,a,b
    phi = Velu(curve,generator,ell)
    target = phi.target
    dual = phi.dual()
    rng = random.Random(seed)
    source_order, target_order = order(curve), order(target)
    require(source_order == target_order, "rational point counts differ")
    require(len(set(phi.kernel)) == ell, "kernel cardinality")
    for q in phi.kernel:
        require(phi(q) is None and dual(phi(q)) == mul(curve,ell,q), "kernel image")
    require(dual(None) is None, "dual at infinity")
    for E, mapping in ((curve,phi),(target,dual)):
        t = random_point(E,rng)
        neg = t[0], -t[1]%p
        for u,v in ((None,None),(t,None),(None,t),(t,t),(t,neg)):
            require(mapping(add(E,u,v)) == add(mapping.target,mapping(u),mapping(v)),
                    "identity, double or opposite pair")
    # The degree on the x-line of [ell] is ell^2, as is the degree of a
    # composition of two ell-isogenies. More than 2*ell^2 distinct regular
    # x values force equality by the polynomial root bound. A signed non-2-
    # torsion image resolves the remaining +/- choice for the curve maps.
    found = [set(),set()]
    signed = [False,False]
    trials = 256
    for _ in range(trials):
        P,Q = random_point(curve,rng),random_point(curve,rng)
        U,V = random_point(target,rng),random_point(target,rng)
        for X in (P,Q):
            image = phi(X)
            require(on_curve(target,image), "off codomain")
            require(image == sum_reference(curve,phi.kernel,X), "Vélu translation sum")
            require((image is None) == (X in phi.kernel), "unexpected rational kernel point")
        require(phi(add(curve,P,Q)) == add(target,phi(P),phi(Q)), "homomorphism")
        require(dual(add(target,U,V)) == add(curve,dual(U),dual(V)), "dual homomorphism")
        require(on_curve(curve,dual(U)), "off dual codomain")
        for i,E,X,composition in ((0,curve,P,dual(phi(P))),(1,target,U,phi(dual(U)))):
            check = mul(E,ell,X)
            require(composition == check, "dual composition differs from multiplication")
            if check is not None:
                found[i].add(X[0])
                signed[i] |= check[1] != 0
    require(all(len(s)>2*ell**2 for s in found) and all(signed), "composition identity bound")
    roots, epoints = rational_kernel_roots(target,dual.back.h)
    if (p,ell) in ((32771,3),(65537,5)):
        require(epoints == 1, "expected a geometric, nonsplit dual kernel")
    if (p,ell) == (65537,5):
        require(roots == 0, "expected an irreducible quadratic dual kernel")
    return {
        "p":p, "a":a, "b":b, "ell":ell, "generator":generator,
        "target":target, "j_source":j_invariant(curve), "j_target":j_invariant(target),
        "order_source":source_order, "order_target":target_order,
        "kernel_size":ell, "kernel_poly":phi.h, "dual_kernel_poly":dual.back.h,
        "dual_rational_kernel_size":epoints, "dual_rational_kernel_x_roots":roots,
        "forward_random_homomorphisms":trials, "dual_random_homomorphisms":trials,
        "forward_point_sum_comparisons":2*trials, "exceptional_homomorphisms":10,
        "forward_back_regular_distinct_x":len(found[0]),
        "back_forward_regular_distinct_x":len(found[1]),
        "max_degree_difference_numerator":2*ell**2,
    }


def main():
    from volcano import check_volcanoes, classical
    cases = [check_maps(case,920000+i) for i,case in enumerate(CASES)]
    for rec in cases:
        p, ell, src, dst = rec["p"], rec["ell"], rec["j_source"], rec["j_target"]
        phi_value = sum(c*pow(src,i,p)*pow(dst,k,p) for (i,k),c in classical(ell).items())
        require(phi_value % p == 0, "quotient j-invariant fails the classical modular equation")
        rec["classical_equation_verified"] = True
    volcanoes = check_volcanoes()
    print(json.dumps({"ok":True, "map_cases":cases, "volcanoes":volcanoes},
                     sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    main()
