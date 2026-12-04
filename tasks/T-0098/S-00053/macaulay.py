"""Sparse Macaulay matrices and exact modular elimination for small polynomial systems."""

from itertools import product
from math import comb


def exact_degree_exponents(n, degree):
    if degree < 0:
        return
    if n == 1:
        yield (degree,)
        return
    for k in range(degree+1):
        for tail in exact_degree_exponents(n-1,degree-k):
            yield (k,)+tail


def degree(f):
    return max(map(sum,f))


class PolynomialRing:
    def __init__(self,n,p):
        self.n, self.p = n,p
        self.one = {(0,)*n:1}

    def constant(self,c):
        return {key:c % self.p for key in self.one if c % self.p}

    def var(self,k):
        return {tuple(int(i==k) for i in range(self.n)):1}

    def add(self,f,g,scale=1):
        z = f.copy()
        for k,c in g.items():
            a = (z.get(k,0) + scale*c) % self.p
            if a:
                z[k] = a
            else:
                z.pop(k,None)
        return z

    def mul(self,f,g):
        z = {}
        for a,v in f.items():
            for b,w in g.items():
                k = tuple(i+j for i,j in zip(a,b))
                z[k] = z.get(k,0)+v*w
        return {k:v%self.p for k,v in z.items() if v%self.p}

    def scale(self,f,c):
        return {k:(c*v)%self.p for k,v in f.items() if c*v%self.p}

    def square(self,f):
        return self.mul(f,f)

    def s3(self,x,y,a,b):
        """Three coefficients in the last variable of the trivariate polynomial."""
        xy, s = self.mul(x,y),self.add(x,y)
        top = self.square(self.add(x,y,-1))
        mid = self.scale(self.add(self.mul(s,self.add(xy,self.constant(a))),self.constant(2*b)),-2)
        low = self.add(self.square(self.add(xy,self.constant(a),-1)),s,-4*b)
        return top,mid,low


def equations(n,p,a,b,r,roots):
    S = PolynomialRing(n,p)
    xs = [S.var(i) for i in range(n)]
    A,B,C = S.s3(xs[0],xs[1],a,b)
    if n == 2:
        f = S.add(S.add(C,B,r),A,r*r)
    else:
        D,E,F = S.s3(xs[2],S.constant(r),a,b)
        af_cd = S.add(S.mul(A,F),S.mul(C,D),-1)
        ae_bd = S.add(S.mul(A,E),S.mul(B,D),-1)
        bf_ce = S.add(S.mul(B,F),S.mul(C,E),-1)
        f = S.add(S.square(af_cd),S.mul(ae_bd,bf_ce),-1)
    forms = []
    for x in xs:
        poly = S.one
        for root in roots:
            poly = S.mul(poly,S.add(x,S.constant(root),-1))
        forms.append(poly)
    return forms + [f]


def column_index(n,D):
    return {e:i for i,e in enumerate(e for k in range(D+1) for e in exact_degree_exponents(n,k))}


def rows_at_degree(generators,n,D,index):
    """All new rows at D; keeping the streams for 0..D constructs M_{<=D}."""
    for g in generators:
        for e in exact_degree_exponents(n,D-degree(g)):
            yield {index[tuple(i+j for i,j in zip(e,key))]:c for key,c in g.items()}


def macaulay_matrix(generators,n,D):
    """Materialize one standalone sparse matrix and its exponent-to-column map."""
    index = column_index(n,D)
    return index,[row for k in range(D+1) for row in rows_at_degree(generators,n,k,index)]


class RowBasis:
    """Exact echelon basis over F_p. Greatest nonzero column is the pivot."""
    def __init__(self,p):
        self.p = p
        self.pivots = {}

    def append(self,row):
        p = self.p
        row = dict(row)
        while row:
            lead = max(row)
            c = row[lead]
            old = self.pivots.get(lead)
            if old is None:
                inv = pow(c,-1,p)
                self.pivots[lead] = {i:x*inv % p for i,x in row.items()}
                return
            for i,x in old.items():
                v = (row.get(i,0)-c*x) % p
                if v:
                    row[i] = v
                else:
                    row.pop(i,None)

    def __len__(self):
        return len(self.pivots)


def dense_rank(vectors,p):
    """Independent left-to-right pivoting, using dense arrays."""
    m = [r[:] for r in vectors]
    if not m:
        return 0
    r = 0
    for j in range(len(m[0])):
        pivot = next((i for i in range(r,len(m)) if m[i][j]),None)
        if pivot is None:
            continue
        m[r],m[pivot] = m[pivot],m[r]
        inv = pow(m[r][j],-1,p)
        for i in range(r+1,len(m)):
            if m[i][j]:
                factor = inv*m[i][j] % p
                m[i][j:] = [(a-factor*b)%p for a,b in zip(m[i][j:],m[r][j:])]
        r += 1
        if r == len(m):
            break
    return r


def profile(gens,n,p,roots):
    """Direct raw elimination plus an independent evaluation-space computation."""
    d, s = len(roots),degree(gens[-1])
    Dmax = s+n*(d-1)+1
    index = column_index(n,Dmax)
    full, previous, total_rows = RowBasis(p),0,0
    grid = list(product(roots,repeat=n))
    values = [evaluate(gens[-1],z,p) for z in grid]
    standard = list(product(range(d),repeat=n))
    grid_vectors = []
    grid_rank = 0
    rows = []
    for D in range(Dmax+1):
        columns = comb(D+n,n)
        # Prefix of the degree-ordered column list that has degree <D.
        first_top = columns-comb(D+n-1,n-1)
        high = RowBasis(p)
        for row in rows_at_degree(gens,n,D,index):
            full.append(row)
            high.append({k:c for k,c in row.items() if k>=first_top})
            total_rows += 1
        stair_at_D = sum(sum(e)<=D for e in standard)
        eligible = sum(sum(e)<=D-s for e in standard)
        if all(values):
            # Multiplication by f is invertible on the grid, and the bounded
            # staircase monomials are independent by tensor-product interpolation.
            grid_rank = eligible
        elif len(grid_vectors)<eligible:
            for e in standard:
                if sum(e) == D-s:
                    v = []
                    for z,fz in zip(grid,values):
                        val = fz
                        for x,k in zip(z,e):
                            val = val*pow(x,k,p) % p
                        v.append(val)
                    grid_vectors.append(v)
            grid_rank = dense_rank(grid_vectors,p)
        rank = len(full)
        assert rank == columns-stair_at_D+grid_rank
        expected_rows = sum(comb(D-degree(g)+n,n) for g in gens if degree(g)<=D)
        assert total_rows == expected_rows
        # proj_D maps to the homogeneous part of degree D.
        fall = rank-previous-len(high)
        assert fall >= 0
        previous = rank
        nullity = columns-rank
        expected = stair_at_D-eligible
        rows.append([D,total_rows,columns,rank,total_rows-rank,nullity,expected,
                     nullity-expected,len(high),fall])
    assert rows[-1][5] == values.count(0)
    return rows,values.count(0)


def evaluate(f,point,p):
    value = 0
    for e,c in f.items():
        term = c
        for x,k in zip(point,e):
            term = term*pow(x,k,p)%p
        value += term
    return value%p
