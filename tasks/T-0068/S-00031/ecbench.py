import argparse
import json
import random
import sys
import time

CURVES = {
    "I-016": dict(p=11224163, a=7375863, b=12814, Px=2182593, Py=2348868, Qx=7038031, Qy=5721909, n=2244733, h=5),
    "I-017": dict(p=3316158457, a=1275934064, b=252488590, Px=228833488, Py=1811752284, Qx=2860998, Qy=2904892746, n=663240191, h=5),
    "I-018": dict(p=581363915983, a=25163456569, b=479294004506, Px=338638323508, Py=229223904263, Qx=287874007860, Qy=539447133651, n=116272591763, h=5),
    "I-019": dict(p=255776970728263, a=210286312787348, b=246382428107628, Px=233036269947022, Py=221530870114828, Qx=40352067675593, Qy=2778945271077, n=51155397129493, h=5),
    "I-020": dict(p=50619328949074099, a=19065596259609190, b=8029069685340286, Px=47182341714522323, Py=25890075783262639, Qx=3013722317147127, Qy=29563825500896974, n=10123865826799481, h=5),
    "I-021": dict(p=12803334342619808609, a=9632078996249711984, b=12217767918764143640, Px=7134114634047622125, Py=8898154951787672197, Qx=8533634677473354413, Qy=12039711195273033301, n=2560666869161913697, h=5),
}


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def aff_add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def aff_dbl(self, P):
        return self.aff_add(P, P)

    def aff_mul(self, k, P):
        R = None
        A = P
        while k > 0:
            if k & 1:
                R = self.aff_add(R, A)
            A = self.aff_add(A, A)
            k >>= 1
        return R

    def to_jac(self, P):
        if P is None:
            return (1, 1, 0)
        return (P[0], P[1], 1)

    def from_jac(self, J):
        X, Y, Z = J
        if Z % self.p == 0:
            return None
        p = self.p
        zi = pow(Z, -1, p)
        zi2 = zi * zi % p
        return (X * zi2 % p, Y * zi2 * zi % p)

    def jac_dbl(self, J):
        X, Y, Z = J
        p = self.p
        if Z == 0 or Y == 0:
            return (1, 1, 0)
        YY = Y * Y % p
        S = 4 * X * YY % p
        ZZ = Z * Z % p
        M = (3 * X * X + self.a * ZZ * ZZ) % p
        X3 = (M * M - 2 * S) % p
        Y3 = (M * (S - X3) - 8 * YY * YY) % p
        Z3 = 2 * Y * Z % p
        return (X3, Y3, Z3)

    def jac_madd(self, J, Q):
        if Q is None:
            return J
        X1, Y1, Z1 = J
        if Z1 == 0:
            return (Q[0], Q[1], 1)
        p = self.p
        x2, y2 = Q
        Z1Z1 = Z1 * Z1 % p
        U2 = x2 * Z1Z1 % p
        S2 = y2 * Z1 * Z1Z1 % p
        H = (U2 - X1) % p
        r = (S2 - Y1) % p
        if H == 0:
            if r == 0:
                return self.jac_dbl(J)
            return (1, 1, 0)
        HH = H * H % p
        HHH = H * HH % p
        V = X1 * HH % p
        X3 = (r * r - HHH - 2 * V) % p
        Y3 = (r * (V - X3) - Y1 * HHH) % p
        Z3 = Z1 * H % p
        return (X3, Y3, Z3)

    def jac_add(self, J1, J2):
        X1, Y1, Z1 = J1
        X2, Y2, Z2 = J2
        if Z1 == 0:
            return J2
        if Z2 == 0:
            return J1
        p = self.p
        Z1Z1 = Z1 * Z1 % p
        Z2Z2 = Z2 * Z2 % p
        U1 = X1 * Z2Z2 % p
        U2 = X2 * Z1Z1 % p
        S1 = Y1 * Z2 * Z2Z2 % p
        S2 = Y2 * Z1 * Z1Z1 % p
        H = (U2 - U1) % p
        r = (S2 - S1) % p
        if H == 0:
            if r == 0:
                return self.jac_dbl(J1)
            return (1, 1, 0)
        HH = H * H % p
        HHH = H * HH % p
        V = U1 * HH % p
        X3 = (r * r - HHH - 2 * V) % p
        Y3 = (r * (V - X3) - S1 * HHH) % p
        Z3 = Z1 * Z2 * H % p
        return (X3, Y3, Z3)

    def jac_mul(self, k, P):
        R = (1, 1, 0)
        for bit in bin(k)[2:] if k > 0 else "":
            R = self.jac_dbl(R)
            if bit == "1":
                R = self.jac_madd(R, P)
        return R

    def batch_add(self, Ps, Qs):
        p = self.p
        m = len(Ps)
        out = [None] * m
        idx = []
        dens = []
        for i in range(m):
            P, Q = Ps[i], Qs[i]
            if P is None or Q is None or P[0] == Q[0]:
                out[i] = self.aff_add(P, Q)
            else:
                idx.append(i)
                dens.append(Q[0] - P[0])
        k = len(dens)
        if k == 0:
            return out
        pref = [0] * k
        acc = 1
        for j in range(k):
            acc = acc * dens[j] % p
            pref[j] = acc
        inv = pow(acc, -1, p)
        for j in range(k - 1, -1, -1):
            dj = inv * pref[j - 1] % p if j > 0 else inv
            inv = inv * dens[j] % p
            i = idx[j]
            x1, y1 = Ps[i]
            x2, y2 = Qs[i]
            lam = (y2 - y1) * dj % p
            x3 = (lam * lam - x1 - x2) % p
            out[i] = (x3, (lam * (x1 - x3) - y1) % p)
        return out


def validate_curves():
    res = {}
    for cid, c in CURVES.items():
        E = Curve(c["p"], c["a"], c["b"])
        P = (c["Px"], c["Py"])
        Q = (c["Qx"], c["Qy"])
        ok_p = E.on_curve(P)
        ok_q = E.on_curve(Q)
        nP = E.from_jac(E.jac_mul(c["n"], P))
        nQ = E.from_jac(E.jac_mul(c["n"], Q))
        nP_aff = E.aff_mul(c["n"], P)
        disc = (4 * c["a"] ** 3 + 27 * c["b"] ** 2) % c["p"]
        res[cid] = dict(P_on=ok_p, Q_on=ok_q, nP_is_O=nP is None, nQ_is_O=nQ is None,
                        aff_jac_agree=nP_aff == nP, nonsingular=disc != 0,
                        ok=ok_p and ok_q and nP is None and nQ is None and nP_aff is None and disc != 0)
    return res


def random_point(E, base, n, rng):
    return E.aff_mul(rng.randrange(1, n), base)


def equivalence_tests(ops_per_curve, seed):
    rng = random.Random(seed)
    counts = dict(jac_madd=0, jac_add=0, jac_dbl=0, jac_mul=0, batch_lanes=0, edge=0)
    fails = []
    for cid, c in CURVES.items():
        E = Curve(c["p"], c["a"], c["b"])
        G = (c["Px"], c["Py"])
        n = c["n"]
        pool = [random_point(E, G, n, rng) for _ in range(24)]
        for t in range(ops_per_curve):
            A = rng.choice(pool)
            mode = rng.randrange(6)
            if mode == 0:
                B = A
            elif mode == 1:
                B = E.neg(A)
            else:
                B = rng.choice(pool)
            ref = E.aff_add(A, B)
            if not E.on_curve(ref):
                fails.append((cid, "aff_off_curve", t))
            z = rng.randrange(1, E.p)
            JA = (A[0] * z * z % E.p, A[1] * z * z * z % E.p, z)
            z2 = rng.randrange(1, E.p)
            JB = (B[0] * z2 * z2 % E.p, B[1] * z2 * z2 * z2 % E.p, z2)
            if E.from_jac(E.jac_madd(JA, B)) != ref:
                fails.append((cid, "jac_madd", t))
            counts["jac_madd"] += 1
            if E.from_jac(E.jac_add(JA, JB)) != ref:
                fails.append((cid, "jac_add", t))
            counts["jac_add"] += 1
            if E.from_jac(E.jac_dbl(JA)) != E.aff_dbl(A):
                fails.append((cid, "jac_dbl", t))
            counts["jac_dbl"] += 1
            if mode <= 1:
                counts["edge"] += 1
            pool[rng.randrange(len(pool))] = ref if ref is not None else random_point(E, G, n, rng)
        for t in range(max(1, ops_per_curve // 20)):
            k = rng.randrange(1, n)
            if E.from_jac(E.jac_mul(k, G)) != E.aff_mul(k, G):
                fails.append((cid, "jac_mul", t))
            counts["jac_mul"] += 1
        for t in range(max(1, ops_per_curve // 16)):
            m = rng.choice([1, 2, 8, 32])
            Ps, Qs = [], []
            for _ in range(m):
                A = rng.choice(pool)
                r = rng.randrange(8)
                if r == 0:
                    B = A
                elif r == 1:
                    B = E.neg(A)
                elif r == 2:
                    B = None
                else:
                    B = rng.choice(pool)
                Ps.append(A)
                Qs.append(B)
            got = E.batch_add(Ps, Qs)
            for i in range(m):
                if got[i] != E.aff_add(Ps[i], Qs[i]):
                    fails.append((cid, "batch", t, i))
                counts["batch_lanes"] += 1
        if E.from_jac(E.jac_madd((1, 1, 0), G)) != G or E.aff_add(None, G) != G:
            fails.append((cid, "identity"))
        counts["edge"] += 1
    total = counts["jac_madd"] + counts["jac_add"] + counts["jac_dbl"] + counts["jac_mul"] + counts["batch_lanes"]
    return dict(counts=counts, total_ops=total, failures=len(fails), fail_samples=fails[:5])


def make_walk(E, G, n, M, rng, r=16):
    table = [random_point(E, G, n, rng) for _ in range(r)]
    starts = [random_point(E, G, n, rng) for _ in range(M)]
    return table, starts


def bench_affine(E, table, starts, steps):
    R = list(starts)
    mask = len(table) - 1
    add = E.aff_add
    t0 = time.perf_counter()
    for _ in range(steps):
        for i in range(len(R)):
            P = R[i]
            R[i] = add(P, table[P[0] & mask])
    dt = time.perf_counter() - t0
    return len(R) * steps / dt, R


def bench_jacobian(E, table, starts, steps, normalize):
    R = [E.to_jac(P) for P in starts]
    mask = len(table) - 1
    madd = E.jac_madd
    p = E.p
    t0 = time.perf_counter()
    if normalize:
        for _ in range(steps):
            for i in range(len(R)):
                X, Y, Z = R[i]
                zi = pow(Z, -1, p)
                zi2 = zi * zi % p
                x = X * zi2 % p
                R[i] = madd((x, Y * zi2 * zi % p, 1), table[x & mask])
    else:
        for _ in range(steps):
            for i in range(len(R)):
                J = R[i]
                R[i] = madd(J, table[J[0] & mask])
    dt = time.perf_counter() - t0
    return len(R) * steps / dt, [E.from_jac(J) for J in R]


def bench_batch(E, table, starts, steps):
    R = list(starts)
    mask = len(table) - 1
    badd = E.batch_add
    t0 = time.perf_counter()
    for _ in range(steps):
        R = badd(R, [table[P[0] & mask] for P in R])
    dt = time.perf_counter() - t0
    return len(R) * steps / dt, R


def benchmarks(ops_target, seed, Ms, curve_ids):
    rng = random.Random(seed + 1)
    out = {}
    for cid in curve_ids:
        c = CURVES[cid]
        E = Curve(c["p"], c["a"], c["b"])
        G = (c["Px"], c["Py"])
        out[cid] = {}
        for M in Ms:
            steps = max(2, ops_target // M)
            table, starts = make_walk(E, G, c["n"], M, rng)
            a_rate, a_end = bench_affine(E, table, starts, steps)
            j_rate, _ = bench_jacobian(E, table, starts, steps, normalize=False)
            jn_rate, jn_end = bench_jacobian(E, table, starts, steps, normalize=True)
            b_rate, b_end = bench_batch(E, table, starts, steps)
            out[cid][M] = dict(affine=round(a_rate), jacobian_mixed=round(j_rate),
                               jacobian_normalized=round(jn_rate), batch_affine=round(b_rate),
                               walks_agree=(a_end == b_end == jn_end))
    return out


def summarize(bench, Ms):
    crossover = {}
    crossover_canonical = {}
    best = {}
    for cid, rows in bench.items():
        cm = None
        cc = None
        for M in Ms:
            r = rows[M]
            if cm is None and r["batch_affine"] > max(r["affine"], r["jacobian_mixed"], r["jacobian_normalized"]):
                cm = M
            if cc is None and r["batch_affine"] > max(r["affine"], r["jacobian_normalized"]):
                cc = M
        crossover[cid] = cm
        crossover_canonical[cid] = cc
        bM, bName, bRate = None, None, -1
        for M in Ms:
            for name in ("affine", "jacobian_mixed", "jacobian_normalized", "batch_affine"):
                if rows[M][name] > bRate:
                    bM, bName, bRate = M, name, rows[M][name]
        best[cid] = dict(backend=bName, M=bM, ops_per_sec=bRate)
    return crossover, crossover_canonical, best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20261204)
    ap.add_argument("--ops-per-curve", type=int, default=120)
    ap.add_argument("--bench-ops", type=int, default=20000)
    ap.add_argument("--ms", default="1,8,32,128")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    Ms = [int(x) for x in args.ms.split(",")]
    if args.quick:
        args.bench_ops = 3000

    val = validate_curves()
    eq = equivalence_tests(args.ops_per_curve, args.seed)
    bench = benchmarks(args.bench_ops, args.seed, Ms, list(CURVES))
    crossover, crossover_canonical, best = summarize(bench, Ms)

    print("curve  M     affine   jac_mixed  jac_norm  batch_aff  agree", file=sys.stderr)
    for cid, rows in bench.items():
        for M in Ms:
            r = rows[M]
            print(f"{cid} {M:4d} {r['affine']:9d} {r['jacobian_mixed']:10d} {r['jacobian_normalized']:9d} "
                  f"{r['batch_affine']:10d}  {r['walks_agree']}", file=sys.stderr)

    walks_agree = all(r["walks_agree"] for rows in bench.values() for r in rows.values())
    result = dict(
        curves_valid=all(v["ok"] for v in val.values()),
        equivalence_ops=eq["total_ops"],
        equivalence_failures=eq["failures"],
        equivalence_pass=eq["failures"] == 0 and eq["total_ops"] >= 500,
        bench_walks_agree=walks_agree,
        batch_sizes=Ms,
        crossover_M=crossover,
        crossover_M_canonical=crossover_canonical,
        best=best,
        bench={cid: {str(M): r for M, r in rows.items()} for cid, rows in bench.items()},
        counts=eq["counts"],
    )
    print(json.dumps(result))


if __name__ == "__main__":
    main()
