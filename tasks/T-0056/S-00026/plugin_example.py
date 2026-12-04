import math


def bsgs_x_only(E, P, Q, n, rng):
    m = math.isqrt((n - 1) // 2) + 1
    table = {}
    J = P
    for j in range(1, m + 1):
        table.setdefault(J[0], j)
        J = E.add(J, P)
    with E.setup_phase():
        G = E.neg(E.mul(2 * m, P))
    Y = Q
    for i in range(m + 2):
        if Y is None:
            return (2 * m * i) % n
        j = table.get(Y[0])
        if j is not None:
            for s in (j, -j):
                k = (2 * m * i + s) % n
                if E.mul(k, P) == Q:
                    return k
        Y = E.add(Y, G)
    raise RuntimeError("not found")
