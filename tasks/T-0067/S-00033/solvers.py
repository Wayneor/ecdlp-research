"""Plain DP Pollard rho (T-0056) and Negation-map DP Pollard rho (T-0003 + T-0056)."""

GOLDEN = 0x9E3779B97F4A7C15
MASK64 = (1 << 64) - 1


class _Degenerate(Exception):
    pass


def _relation(a1: int, b1: int, a2: int, b2: int, n: int) -> int:
    db = (b2 - b1) % n
    if db == 0:
        raise _Degenerate
    return ((a1 - a2) * pow(db, -1, n)) % n


def plain_dp_rho(E, P, Q, n: int, rng, r: int = 20, max_walks: int = 32):
    """Serial single-walk distinguished-point r-adding Pollard rho (T-0056 reference).

    Returns (k, stats). Setup precomputation (r multipliers + initial start point)
    is wrapped in E.setup_phase(); all walk ops and any degenerate walk restarts
    are counted in E.ops["main"].
    """
    dbits = n.bit_length() // 4
    dmask = (1 << dbits) - 1
    window = 4 << dbits
    add = E.add

    stats = {
        "walk_steps": 0,
        "dp_stored": 0,
        "restarts": 0,
        "solve_via": None,
        "theta": dbits,
        "r": r,
        "fruitless_escapes": 0,
        "lookahead_retries": 0,
        "rewalk_ops": 0,
        "escape_doublings": 0,
    }

    for walk in range(max_walks):
        if walk == 0:
            with E.setup_phase():
                A = [rng.randrange(n) for _ in range(r)]
                B = [rng.randrange(n) for _ in range(r)]
                R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
                a = rng.randrange(n)
                b = rng.randrange(n)
                X = E.mul2(a, P, b, Q)
        else:
            stats["restarts"] += 1
            A = [rng.randrange(n) for _ in range(r)]
            B = [rng.randrange(n) for _ in range(r)]
            R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
            a = rng.randrange(n)
            b = rng.randrange(n)
            X = E.mul2(a, P, b, Q)

        seen = {}
        steps_since_dp = 0
        brent_limit = window
        brent_anchor = None

        try:
            while True:
                if X is None:
                    raise _Degenerate
                x = X[0]
                if (x & dmask) == 0:
                    prev = seen.get(X)
                    if prev is not None:
                        k = _relation(a, b, prev[0], prev[1], n)
                        stats["solve_via"] = "dp"
                        return k, stats
                    seen[X] = (a, b)
                    stats["dp_stored"] += 1
                    steps_since_dp = 0
                    brent_limit = window
                    brent_anchor = None
                elif brent_anchor is not None and X == brent_anchor[0]:
                    k = _relation(a, b, brent_anchor[1], brent_anchor[2], n)
                    stats["solve_via"] = "brent"
                    return k, stats

                if steps_since_dp == brent_limit:
                    brent_anchor = (X, a, b)
                    brent_limit <<= 1

                j = (((x * GOLDEN) & MASK64) * r) >> 64
                X = add(X, R[j])
                a += A[j]
                if a >= n:
                    a -= n
                b += B[j]
                if b >= n:
                    b -= n
                steps_since_dp += 1
                stats["walk_steps"] += 1
        except _Degenerate:
            continue

    raise RuntimeError("plain_dp_rho exceeded max_walks")


def negmap_dp_rho(E, P, Q, n: int, rng, r: int = 20, check_interval: int = 64, max_walks: int = 32):
    """Negation-map DP Pollard rho combining T-0003 (S-00012) fruitless-cycle handling
    with T-0056 serial distinguished-point collision storage.

    Canonical representative: ~R is whichever of R, -R has y <= (p-1)//2.
    Partition: h(x) = (((x * GOLDEN) mod 2^64) * r) >> 64 (depends on x only).
    Fruitless-cycle handling:
      1. Look-ahead against 2-cycles: try jj = (j + t) mod r until h(x') != jj.
      2. Checkpoint cycle detection every `check_interval` (64) walk steps for
         longer fruitless cycles (4-, 6-, ... cycles), plus DP-cycle check if a
         fruitless cycle contains a distinguished point.
      3. Deterministic escape: re-walk the cycle once, pick minimal-x point W_min,
         and continue from ~(2 * W_min). Preserves collisions across paths.
      4. Brent anchor fallback for DP-free cycles longer than check_interval.

    Returns (k, stats).
    """
    p = E.p
    half_p = E.half_p
    dbits = n.bit_length() // 4
    dmask = (1 << dbits) - 1
    window = 4 << dbits
    add = E.add

    stats = {
        "walk_steps": 0,
        "base_steps": 0,
        "dp_stored": 0,
        "restarts": 0,
        "solve_via": None,
        "theta": dbits,
        "r": r,
        "check_interval": check_interval,
        "lookahead_retries": 0,
        "fruitless_escapes": 0,
        "dp_fruitless_escapes": 0,
        "rewalk_ops": 0,
        "escape_doublings": 0,
        "escaped_cycle_lengths": {},
    }

    for walk in range(max_walks):
        if walk == 0:
            with E.setup_phase():
                A = [rng.randrange(n) for _ in range(r)]
                B = [rng.randrange(n) for _ in range(r)]
                R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
                a = rng.randrange(n)
                b = rng.randrange(n)
                X = E.mul2(a, P, b, Q)
        else:
            stats["restarts"] += 1
            A = [rng.randrange(n) for _ in range(r)]
            B = [rng.randrange(n) for _ in range(r)]
            R = [E.mul2(A[j], P, B[j], Q) for j in range(r)]
            a = rng.randrange(n)
            b = rng.randrange(n)
            X = E.mul2(a, P, b, Q)

        def neg_step(pt, u, v):
            """One negation-map r-adding step with look-ahead against 2-cycles."""
            x0 = pt[0]
            j = (((x0 * GOLDEN) & MASK64) * r) >> 64
            ops = 0
            for t in range(r):
                jj = (j + t) % r
                nxt = add(pt, R[jj])
                ops += 1
                if nxt is None:
                    raise _Degenerate
                u3 = u + A[jj]
                if u3 >= n:
                    u3 -= n
                v3 = v + B[jj]
                if v3 >= n:
                    v3 -= n
                x3, y3 = nxt
                if y3 > half_p:
                    y3 = p - y3
                    u3 = (n - u3) if u3 else 0
                    v3 = (n - v3) if v3 else 0
                    nxt = (x3, y3)
                if ((((x3 * GOLDEN) & MASK64) * r) >> 64) != jj:
                    return nxt, u3, v3, ops
            return nxt, u3, v3, ops

        def escape_cycle(pt, u, v, dlen):
            """Re-walk cycle of length dlen, find minimal-x point, return ~(2 * W_min)."""
            best_pt, best_u, best_v = pt, u, v
            cur_pt, cur_u, cur_v = pt, u, v
            rw_ops = 0
            for _ in range(dlen - 1):
                cur_pt, cur_u, cur_v, o = neg_step(cur_pt, cur_u, cur_v)
                rw_ops += o
                if cur_pt[0] < best_pt[0]:
                    best_pt, best_u, best_v = cur_pt, cur_u, cur_v
            D = add(best_pt, best_pt)
            if D is None:
                raise _Degenerate
            du = (best_u << 1) % n
            dv = (best_v << 1) % n
            dx, dy = D
            if dy > half_p:
                dy = p - dy
                du = (n - du) if du else 0
                dv = (n - dv) if dv else 0
                D = (dx, dy)
            stats["fruitless_escapes"] += 1
            stats["rewalk_ops"] += rw_ops
            stats["escape_doublings"] += 1
            stats["escaped_cycle_lengths"][dlen] = stats["escaped_cycle_lengths"].get(dlen, 0) + 1
            return D, du, dv

        try:
            if X is None:
                raise _Degenerate
            if X[1] > half_p:
                X = (X[0], p - X[1])
                a = (n - a) if a else 0
                b = (n - b) if b else 0

            seen = {}
            wstep = 0
            steps_since_dp = 0
            brent_limit = window
            brent_anchor = None
            chk_pt, chk_a, chk_b, chk_step = X, a, b, 0
            escapes_since_dp = 0

            # Handle initial point if it happens to be a DP
            if (X[0] & dmask) == 0:
                seen[X[0]] = (a, b, 0)
                stats["dp_stored"] += 1

            while True:
                # Take one look-ahead negation-map walk step
                X, a, b, o = neg_step(X, a, b)
                wstep += 1
                steps_since_dp += 1
                stats["walk_steps"] += 1
                stats["base_steps"] += 1
                if o > 1:
                    stats["lookahead_retries"] += o - 1

                # 1. Check DP collision / storage
                if (X[0] & dmask) == 0:
                    prev = seen.get(X[0])
                    if prev is not None:
                        a1, b1, s1 = prev
                        if (b - b1) % n != 0:
                            k = _relation(a, b, a1, b1, n)
                            stats["solve_via"] = "dp"
                            return k, stats
                        dlen = wstep - s1
                        if (a - a1) % n == 0 and 0 < dlen <= check_interval:
                            # Fruitless cycle containing this DP: escape deterministically
                            stats["dp_fruitless_escapes"] += 1
                            X, a, b = escape_cycle(X, a, b, dlen)
                            wstep += 1
                            steps_since_dp += 1
                            stats["walk_steps"] += 1
                            chk_pt, chk_a, chk_b, chk_step = X, a, b, wstep
                            escapes_since_dp += 1
                            if escapes_since_dp > 64:
                                raise _Degenerate
                            if (X[0] & dmask) == 0:
                                prev2 = seen.get(X[0])
                                if prev2 is not None:
                                    k = _relation(a, b, prev2[0], prev2[1], n)
                                    stats["solve_via"] = "dp"
                                    return k, stats
                                seen[X[0]] = (a, b, wstep)
                                stats["dp_stored"] += 1
                                steps_since_dp = 0
                                brent_limit = window
                                brent_anchor = None
                                escapes_since_dp = 0
                            continue
                        raise _Degenerate
                    seen[X[0]] = (a, b, wstep)
                    stats["dp_stored"] += 1
                    steps_since_dp = 0
                    brent_limit = window
                    brent_anchor = None
                    escapes_since_dp = 0

                # 2. Check periodic checkpoint for cycles of length <= check_interval
                if X == chk_pt and wstep > chk_step:
                    if (b - chk_b) % n != 0:
                        k = _relation(a, b, chk_a, chk_b, n)
                        stats["solve_via"] = "checkpoint"
                        return k, stats
                    dlen = wstep - chk_step
                    X, a, b = escape_cycle(X, a, b, dlen)
                    wstep += 1
                    steps_since_dp += 1
                    stats["walk_steps"] += 1
                    chk_pt, chk_a, chk_b, chk_step = X, a, b, wstep
                    escapes_since_dp += 1
                    if escapes_since_dp > 64:
                        raise _Degenerate
                    if (X[0] & dmask) == 0:
                        prev2 = seen.get(X[0])
                        if prev2 is not None:
                            k = _relation(a, b, prev2[0], prev2[1], n)
                            stats["solve_via"] = "dp"
                            return k, stats
                        seen[X[0]] = (a, b, wstep)
                        stats["dp_stored"] += 1
                        steps_since_dp = 0
                        brent_limit = window
                        brent_anchor = None
                        escapes_since_dp = 0
                    continue

                # Refresh checkpoint every check_interval walk steps
                if wstep - chk_step >= check_interval:
                    chk_pt, chk_a, chk_b, chk_step = X, a, b, wstep

                # 3. Brent anchor fallback for DP-free cycles > check_interval
                if brent_anchor is not None and X == brent_anchor[0]:
                    ba_pt, ba_a, ba_b, ba_step = brent_anchor
                    if (b - ba_b) % n != 0:
                        k = _relation(a, b, ba_a, ba_b, n)
                        stats["solve_via"] = "brent"
                        return k, stats
                    dlen = wstep - ba_step
                    if (a - ba_a) % n == 0 and 0 < dlen <= check_interval:
                        # Fruitless cycle caught by Brent anchor before checkpoint refresh
                        X, a, b = escape_cycle(X, a, b, dlen)
                        wstep += 1
                        steps_since_dp += 1
                        stats["walk_steps"] += 1
                        chk_pt, chk_a, chk_b, chk_step = X, a, b, wstep
                        brent_anchor = None
                        escapes_since_dp += 1
                        if escapes_since_dp > 64:
                            raise _Degenerate
                        if (X[0] & dmask) == 0:
                            prev2 = seen.get(X[0])
                            if prev2 is not None:
                                k = _relation(a, b, prev2[0], prev2[1], n)
                                stats["solve_via"] = "dp"
                                return k, stats
                            seen[X[0]] = (a, b, wstep)
                            stats["dp_stored"] += 1
                            steps_since_dp = 0
                            brent_limit = window
                            brent_anchor = None
                            escapes_since_dp = 0
                        continue
                    raise _Degenerate
                if steps_since_dp == brent_limit:
                    brent_anchor = (X, a, b, wstep)
                    brent_limit <<= 1
        except _Degenerate:
            continue

    raise RuntimeError("negmap_dp_rho exceeded max_walks")
