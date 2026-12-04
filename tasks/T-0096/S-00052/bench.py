"""Reproduce the planted sparse matrix right-kernel benchmark using only stdlib."""
import gc
import hashlib
import json
import math
import platform
import random
import statistics
import time
import tracemalloc

from sparse import berlekamp_massey, normalise, structured_ge, valid_kernel, wiedemann


P = 2**61-1
SEED = 960096
SIZES = (50,100,200,400)
WEIGHTS = (3,4)
REPEATS = 3


def planted(n,weight,seed,p=P):
    rng = random.Random(seed)
    planted_v = [rng.randrange(1,p) for _ in range(n)]
    rows = []
    for i in range(n):
        support = [i] + [j+(j>=i) for j in rng.sample(range(n-1),weight-1)]
        while True:
            c = [rng.randrange(1,p) for _ in range(weight-1)]
            final = (-sum(a*planted_v[j] for j,a in zip(support,c))
                     *pow(planted_v[support[-1]],-1,p)) % p
            if final:
                break
        rows.append(tuple(zip(support,c+[final])))
    if not valid_kernel(rows,planted_v,p):
        raise ArithmeticError("invalid planted vector")
    return tuple(rows),normalise(planted_v,p)


def dense_rank(rows,p):
    n = len(rows)
    mat = [[0]*n for _ in rows]
    for i,row in enumerate(rows):
        for j,c in row:
            mat[i][j] = c
    r = 0
    for j in range(n):
        i = next((i for i in range(r,n) if mat[i][j]),None)
        if i is None:
            continue
        mat[r],mat[i] = mat[i],mat[r]
        pivot = mat[r]
        inv = pow(pivot[j],-1,p)
        for i in range(r+1,n):
            ratio = mat[i][j]*inv % p
            if ratio:
                for k in range(j,n):
                    mat[i][k] = (mat[i][k] - pivot[k]*ratio) % p
        r += 1
    return r


def unit_tests():
    # Lucas–Lehmer verifies the Mersenne modulus; 61 itself is prime.
    residue = 4
    for _ in range(61-2):
        residue = (residue*residue-2) % P
    if residue:
        raise ArithmeticError("modulus primality")
    p = 101
    fib = [0,1]
    for _ in range(10):
        fib.append((fib[-1]+fib[-2])%p)
    if berlekamp_massey(fib,p) != [1,p-1,p-1]:
        raise ArithmeticError("known Fibonacci recurrence")
    fixtures = [
        ((),(),()),                                       # nullity 3
        (((1,1),),((2,1),),()),                          # nilpotent shift
        (((0,1),),((0,1),(1,2)),((0,2),(1,4))),        # singleton row + dependence
        (((0,1),(1,1)),((1,1),(2,1)),()),               # singleton column
        (((0,1),),((1,1),),((2,1),)),                   # invertible control
    ]
    for i,rows in enumerate(fixtures):
        ge,stats = structured_ge(rows,p)
        r = dense_rank(rows,p)
        if r != stats["rank"]:
            raise ArithmeticError("dense rank mismatch")
        if r < len(rows):
            wd,_ = wiedemann(rows,p,200+i)
            if not all(valid_kernel(rows,v,p) for v in (ge,wd)):
                raise ArithmeticError("fixture kernel")
        else:
            if ge is not None:
                raise ArithmeticError("full rank GE")
            try:
                wiedemann(rows,p,201,max_attempts=2)
            except ArithmeticError:
                continue
            raise ArithmeticError("full rank Wiedemann returned vector")
    return len(fixtures)


def digest(v):
    return hashlib.sha256(b"".join(x.to_bytes(8,"big") for x in v)).hexdigest()


def exponent(points):
    xs = [math.log(n) for n,_ in points]
    ys = [math.log(v) for _,v in points]
    x0,y0 = statistics.mean(xs),statistics.mean(ys)
    s = sum((x-x0)*(y-y0) for x,y in zip(xs,ys))/sum((x-x0)**2 for x in xs)
    res = sum((y-y0-s*(x-x0))**2 for x,y in zip(xs,ys))
    var = sum((y-y0)**2 for y in ys)
    return dict(exponent=s,r2=1-res/var)


def main():
    unit_count = unit_tests()
    rng = random.Random(SEED)
    tasks, timings, checks, samples = {},{},{},{}
    for n in SIZES:
        for w in WEIGHTS:
            rows,plant = planted(n,w,SEED+10*n+w)
            samples[n,w] = rows,plant
            tasks[n,w,"GE"] = lambda rows=rows: structured_ge(rows,P)
            tasks[n,w,"W"] = lambda rows=rows,n=n,w=w: wiedemann(rows,P,SEED+20*n+w)
    keys = list(tasks)
    rng.shuffle(keys)
    for n,w,solver in keys:
        run = tasks[n,w,solver]
        rows,plant = samples[n,w]
        v,stats = run()
        if not valid_kernel(rows,v,P):
            raise ArithmeticError("residual check")
        if solver == "GE" and n <= 100 and dense_rank(rows,P) != stats["rank"]:
            raise ArithmeticError("dense benchmark rank")
        stats.update(vector_sha256=digest(v),agrees_with_plant=(v == plant))
        checks[n,w,solver] = stats
        timings[n,w,solver] = []
    # Interleave sizes, row weights and solvers anew each repeat after warm-up.
    for _ in range(REPEATS):
        rng.shuffle(keys)
        for key in keys:
            start = time.perf_counter_ns()
            v,_ = tasks[key]()
            timings[key].append(time.perf_counter_ns()-start)
            if digest(v) != checks[key]["vector_sha256"]:
                raise ArithmeticError("nondeterministic repeated output")
    measured = []
    for n in SIZES:
        for w in WEIGHTS:
            row = {"B":n,"weight":w,"input_nnz":n*w,"seed":SEED+10*n+w}
            for solver in ("GE","W"):
                key = n,w,solver
                # Separate memory pass. Immutable input and planted vector already exist.
                gc.collect()
                tracemalloc.start()
                v,_ = tasks[key]()
                _,peak = tracemalloc.get_traced_memory()
                tracemalloc.stop()
                if digest(v) != checks[key]["vector_sha256"]:
                    raise ArithmeticError("memory pass output changed")
                row[solver] = dict(checks[key],median_ns=statistics.median(timings[key]),
                                   round_ns=timings[key],extra_peak_bytes=peak)
            if row["GE"]["nullity"] == 1 and not all(row[s]["agrees_with_plant"] for s in ("GE","W")):
                raise ArithmeticError("unique projective kernel mismatch")
            measured.append(row)
    scales = {}
    for solver in ("GE","W"):
        scales[solver] = {}
        for w in WEIGHTS:
            scales[solver][str(w)] = exponent([(row["B"],row[solver]["median_ns"])
                                               for row in measured if row["weight"] == w])
        points = [(n,statistics.geometric_mean(row[solver]["median_ns"] for row in measured
                                               if row["B"] == n)) for n in SIZES]
        scales[solver]["combined"] = exponent(points)
    print(json.dumps({"ok":True,"modulus":P,"unit_matrices":unit_count,"seed":SEED,
                      "field":"2^61-1, Lucas-Lehmer verified","repeats":REPEATS,
                      "python":platform.python_implementation()+" "+platform.python_version(),
                      "platform":platform.system()+" "+platform.machine(),
                      "cases":measured,"runtime_fits":scales},separators=(",",":")))


if __name__ == "__main__":
    main()
