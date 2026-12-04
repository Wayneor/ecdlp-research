"""Right kernels of square sparse matrices over a prime field.

Each input row is an iterable of distinct (column, nonzero coefficient) pairs,
with columns numbered 0..n-1 and coefficients represented by 1..p-1.
"""
import random


def matvec(rows, v, p):
    return [sum(c*v[j] for j,c in row) % p for row in rows]


def valid_kernel(rows, v, p):
    return (len(v) == len(rows) and any(x % p for x in v)
            and all(x == 0 for x in matvec(rows,v,p)))


def normalise(v, p):
    scale = pow(next(x for x in v if x), -1, p)
    return [x*scale % p for x in v]


def structured_ge(rows, p):
    """Eliminate a square sparse matrix. Return one vector, or None at full rank."""
    n = len(rows)
    work = [dict(row) for row in rows]
    cols = [set() for _ in range(n)]
    for i, row in enumerate(work):
        for j in row:
            cols[j].add(i)
    active_nnz = sum(map(len,work))
    initial = peak_active = peak_total = active_nnz
    singleton_rows = singleton_cols = fill = history_nnz = 0
    steps = []
    while active_nnz:
        single = next((i for i,row in enumerate(work) if len(row) == 1),None)
        if single is not None:
            i = single
            k = next(iter(work[i]))
            singleton_rows += 1
        else:
            k = min((j for j in range(n) if cols[j]),key=lambda j:(len(cols[j]),j))
            i = min(cols[k],key=lambda t:(len(work[t]),t))
            if len(cols[k]) == 1:
                singleton_cols += 1
        pivot = work[i]
        inv = pow(pivot[k],-1,p)
        # x_k equals the following linear combination of the other unknowns.
        expression = [(j,(-v*inv)%p) for j,v in pivot.items() if j != k]
        steps.append((k,expression))
        history_nnz += len(expression)
        for j in pivot:
            cols[j].remove(i)
        active_nnz -= len(pivot)
        work[i] = {}
        for other in tuple(cols[k]):
            row = work[other]
            weight = row.pop(k)
            cols[k].remove(other)
            active_nnz -= 1
            for j,c in expression:
                old = row.get(j,0)
                new = (old + weight*c) % p
                if new:
                    row[j] = new
                    if not old:
                        cols[j].add(other)
                        active_nnz += 1
                        fill += 1
                elif old:
                    del row[j]
                    cols[j].remove(other)
                    active_nnz -= 1
            peak_active = max(peak_active,active_nnz)
            peak_total = max(peak_total,active_nnz+history_nnz)
    pivots = {j for j,_ in steps}
    nullity = n-len(pivots)
    stats = dict(rank=len(pivots), nullity=nullity, input_nnz=initial,
                 singleton_rows=singleton_rows, singleton_columns=singleton_cols,
                 fill_insertions=fill, peak_active_nnz=peak_active,
                 history_nnz=history_nnz, peak_active_plus_history_nnz=peak_total)
    if not nullity:
        return None, stats
    v = [0]*n
    v[next(j for j in range(n) if j not in pivots)] = 1
    for k,expr in reversed(steps):
        v[k] = sum(c*v[j] for j,c in expr) % p
    if not valid_kernel(rows,v,p):
        raise ArithmeticError("elimination back-substitution failed")
    return normalise(v,p), stats


def berlekamp_massey(sequence,p):
    """Monic minimal recurrence [1,c1,...,cL] in descending degree order."""
    current, previous = [1], [1]
    length, shift, previous_discrepancy = 0,1,1
    for i,x in enumerate(sequence):
        delta = (x + sum(current[j]*sequence[i-j] for j in range(1,length+1))) % p
        if not delta:
            shift += 1
            continue
        old = current[:]
        factor = delta*pow(previous_discrepancy,-1,p) % p
        if len(current) < len(previous)+shift:
            current.extend([0]*(len(previous)+shift-len(current)))
        for j,c in enumerate(previous):
            current[j+shift] = (current[j+shift] - factor*c) % p
        if 2*length <= i:
            length = i+1-length
            previous, previous_discrepancy, shift = old,delta,1
        else:
            shift += 1
    return current[:length+1]


def wiedemann(rows,p,seed,max_attempts=6):
    """Try independent scalar projections, returning only an exactly checked kernel."""
    n = len(rows)
    rng = random.Random(seed)
    total_matvecs = 0
    for attempt in range(1,max_attempts+1):
        diagonal = [rng.randrange(1,p) for _ in rows]
        left = [rng.randrange(p) for _ in rows]
        b = [rng.randrange(p) for _ in rows]
        # A = D*M has the same right kernel. Scale output without copying M.
        def apply_A(x):
            return [z*d % p for z,d in zip(matvec(rows,x,p),diagonal)]
        x = b
        sequence = []
        for k in range(2*n):
            sequence.append(sum(u*v for u,v in zip(left,x)) % p)
            if k+1 < 2*n:
                x = apply_A(x)
                total_matvecs += 1
        recurrence = berlekamp_massey(sequence,p)
        degree = len(recurrence)-1
        if not degree or recurrence[-1]:
            continue
        # f(T)=T*q(T). Rebuild q(A)b by Horner, retaining no Krylov matrix.
        x = b
        for c in recurrence[1:-1]:
            x = [(u+c*v)%p for u,v in zip(apply_A(x),b)]
            total_matvecs += 1
        total_matvecs += 1
        if valid_kernel(rows,x,p):
            return normalise(x,p), dict(attempts=attempt,minpoly_degree=degree,
                                        matvecs_including_validation=total_matvecs,
                                        sequence_length=len(sequence),fill_insertions=0)
    raise ArithmeticError("Wiedemann projections did not certify a nonzero kernel")
