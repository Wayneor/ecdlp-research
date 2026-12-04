import math

GOLDEN = 0x9E3779B97F4A7C15
MASK64 = (1 << 64) - 1


class _Degenerate(Exception):
    pass


def _relation(a1, b1, a2, b2, n):
    db = (b2 - b1) % n
    if not db:
        raise _Degenerate
    return (a1 - a2) * pow(db, -1, n) % n


def _rho(E, P, Q, n, rng, r, fresh, max_walks):
    dbits = n.bit_length() // 4
    dmask = (1 << dbits) - 1
    window = 4 << dbits
    add = E.add
    for walk in range(max_walks):
        if walk == 0:
            with E.setup_phase():
                A = [rng.randrange(n) for _ in range(r)]
                B = [rng.randrange(n) for _ in range(r)]
                R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
        else:
            A = [rng.randrange(n) for _ in range(r)]
            B = [rng.randrange(n) for _ in range(r)]
            R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
        seen = {}
        try:
            new_trail = True
            while True:
                if new_trail:
                    a, b = rng.randrange(n), rng.randrange(n)
                    if walk == 0 and not seen and not fresh:
                        with E.setup_phase():
                            X = E.mul2(a, P, b, Q)
                    else:
                        X = E.mul2(a, P, b, Q)
                    steps, limit, anchor = 0, window, None
                    new_trail = False
                if X is None:
                    raise _Degenerate
                x = X[0]
                if x & dmask == 0:
                    prev = seen.get(X)
                    if prev is not None:
                        return _relation(a, b, prev[0], prev[1], n)
                    seen[X] = (a, b)
                    steps, limit, anchor = 0, window, None
                    if fresh:
                        new_trail = True
                        continue
                elif anchor is not None and X == anchor[0]:
                    return _relation(a, b, anchor[1], anchor[2], n)
                if steps == limit:
                    anchor = (X, a, b)
                    limit <<= 1
                j = ((x * GOLDEN) & MASK64) * r >> 64
                X = add(X, R[j])
                a += A[j]
                if a >= n:
                    a -= n
                b += B[j]
                if b >= n:
                    b -= n
                steps += 1
        except _Degenerate:
            continue
    raise RuntimeError("rho failed")


def pollard_rho(E, P, Q, n, rng, r=20, max_walks=32):
    return _rho(E, P, Q, n, rng, r, False, max_walks)


def pollard_rho_fresh(E, P, Q, n, rng, r=20, max_walks=32):
    return _rho(E, P, Q, n, rng, r, True, max_walks)


def bsgs(E, P, Q, n, rng):
    m = math.isqrt(n - 1) + 1
    add = E.add
    table = {None: 0}
    J = P
    for j in range(1, m):
        table[J] = j
        J = add(J, P)
    with E.setup_phase():
        G = E.neg(E.mul(m, P))
    Y = Q
    for i in range(m + 1):
        j = table.get(Y)
        if j is not None:
            return (i * m + j) % n
        Y = add(Y, G)
    raise RuntimeError("bsgs failed")


SOLVERS = {
    "rho": pollard_rho,
    "rho_fresh": pollard_rho_fresh,
    "bsgs": bsgs,
}
