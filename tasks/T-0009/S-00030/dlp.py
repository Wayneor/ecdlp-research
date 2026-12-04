"""
dlp.py -- Pollard rho (Teske r-adding walk, Floyd cycle finding) for the
ECDLP in a prime-order-r subgroup, and a dense-mod-r linear solver for the
end-to-end Semaev index-calculus pipeline.
"""
import random
from eccore import Curve, _gcd


def pollard_rho_dlp(C: Curve, G, P, r: int, rng: random.Random, L: int = 20,
                    max_restarts: int = 20):
    def make_walk():
        cs = [rng.randrange(1, r) for _ in range(L)]
        ds = [rng.randrange(1, r) for _ in range(L)]
        Rs = [C.add(C.mul(cs[i], G), C.mul(ds[i], P)) for i in range(L)]
        return cs, ds, Rs

    def branch(X):
        if X is None:
            return 0
        return X[0] % L

    total_iters = 0
    for _ in range(max_restarts):
        cs, ds, Rs = make_walk()
        a0 = rng.randrange(1, r); b0 = rng.randrange(1, r)
        start = C.add(C.mul(a0, G), C.mul(b0, P))

        def step(X, a, b):
            i = branch(X)
            return C.add(X, Rs[i]), (a + cs[i]) % r, (b + ds[i]) % r

        Xt, at, bt = start, a0, b0
        Xh, ah, bh = start, a0, b0
        iters = 0
        ok = True
        while True:
            iters += 1
            total_iters += 1
            Xt, at, bt = step(Xt, at, bt)
            Xh, ah, bh = step(*step(Xh, ah, bh))
            if Xt == Xh:
                num = (at - ah) % r
                den = (bh - bt) % r
                if den % r == 0:
                    ok = False
                break
            if iters > 50 * int(r ** 0.5) + 1000:
                ok = False
                break
        if ok:
            k = num * pow(den, r - 2, r) % r
            if C.mul(k, G) == P:
                return k, total_iters
    return None, total_iters


def solve_mod_r(A, y, r, want_rank=False):
    m = len(A)
    if m == 0:
        return (None, 0) if want_rank else None
    n = len(A[0])
    M = [row[:] + [y[i] % r] for i, row in enumerate(A)]
    for row in M:
        for j in range(len(row)):
            row[j] %= r
    piv_cols = []
    row = 0
    for col in range(n):
        sel = None
        for rr in range(row, m):
            if M[rr][col] % r != 0:
                sel = rr
                break
        if sel is None:
            continue
        M[row], M[sel] = M[sel], M[row]
        inv = pow(M[row][col], r - 2, r)
        M[row] = [(v * inv) % r for v in M[row]]
        for rr in range(m):
            if rr != row and M[rr][col] % r != 0:
                f = M[rr][col]
                M[rr] = [(M[rr][j] - f * M[row][j]) % r for j in range(n + 1)]
        piv_cols.append(col)
        row += 1
        if row == m:
            break
    for rr in range(row, m):
        if all(M[rr][j] % r == 0 for j in range(n)) and M[rr][n] % r != 0:
            return (None, len(piv_cols)) if want_rank else None
    x = [0] * n
    for i, col in enumerate(piv_cols):
        x[col] = M[i][n] % r
    return (x, len(piv_cols)) if want_rank else x
