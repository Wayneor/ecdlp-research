"""Schoof point counting on y^2=x^3+a*x+b over a prime field, p > 3."""

from functools import lru_cache
from itertools import count
from math import isqrt

ZERO, ONE, X = (), (1,), (0, 1)


def trim(coefficients):
    a = list(coefficients)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


class Polynomials:
    """Dense, low-coefficient-first polynomials over F_p."""

    def __init__(self, p):
        self.p = p

    def poly(self, terms):
        return trim(t % self.p for t in terms)

    def add(self, a, b):
        n = min(len(a), len(b))
        return trim([(a[i]+b[i]) % self.p for i in range(n)] + list(a[n:] or b[n:]))

    def sub(self, a, b):
        n = min(len(a), len(b))
        return trim([(a[i]-b[i]) % self.p for i in range(n)] + list(a[n:]) +
                    [(-x) % self.p for x in b[n:]])

    def scale(self, a, k):
        return self.poly(x*k for x in a)

    def mul(self, a, b):
        if not a or not b:
            return ZERO
        if min(len(a), len(b)) <= 3:
            c = [0]*(len(a)+len(b)-1)
            for i, u in enumerate(a):
                for j, v in enumerate(b):
                    c[i+j] += u*v
            return self.poly(c)
        # Kronecker encoding: no base-256^stride digit can carry into its neighbor.
        n = len(a)+len(b)-1
        stride = (2*self.p.bit_length()+min(len(a),len(b)).bit_length()+7)//8
        def pack(poly):
            return int.from_bytes(b"".join(x.to_bytes(stride, "little") for x in poly), "little")
        A = pack(a)
        B = A if a is b else pack(b)
        raw = (A*B).to_bytes(n*stride, "little")
        return trim(int.from_bytes(raw[i:i+stride], "little") % self.p for i in range(0,len(raw),stride))

    def divide(self, a, b):
        if not b:
            raise ZeroDivisionError("zero polynomial")
        rem = list(a)
        q = [0]*max(0,len(a)-len(b)+1)
        inv = pow(b[-1], -1, self.p)
        for offset in range(len(q)-1, -1, -1):
            c = rem[offset+len(b)-1] % self.p * inv % self.p
            q[offset] = c
            if c:
                for j, bj in enumerate(b):
                    rem[offset+j] -= c*bj
        return trim(q), self.poly(rem[:len(b)-1])

    def monic(self, a):
        return self.scale(a, pow(a[-1], -1, self.p))

    def gcd(self, a, b):
        while b:
            a, b = b, self.divide(a,b)[1]
        return self.monic(a) if a else ZERO


class SmallerModulus(Exception):
    """A proper gcd exposes components on which affine formulas differ."""


class Quotient:
    def __init__(self, field, modulus):
        self.F = field
        self.mod = field.monic(modulus)
        self.d = len(modulus)-1
        rev = self.mod[::-1]
        # Inverse of reversed monic modulus modulo x^d (constant term one).
        self.recip = [1]
        for n in range(1, self.d):
            c = sum(rev[j]*self.recip[n-j] for j in range(1,n+1))
            self.recip.append((-c) % field.p)
        self.recip = tuple(self.recip)

    def reduce(self, a):
        k = len(a)-self.d
        if k <= 0:
            return a
        if k > self.d or self.d < 12:
            return self.F.divide(a,self.mod)[1]
        top = self.F.mul(a[::-1][:k],self.recip[:k])[:k]
        q = ((top + (0,)*(k-len(top)))[::-1])
        return self.F.sub(a[:self.d], self.F.mul(q,self.mod)[:self.d])

    def mul(self, a, b):
        return self.reduce(self.F.mul(a,b))

    def power(self, a, k):
        y = ONE
        for bit in bin(k)[2:]:
            y = self.mul(y,y)
            if bit == "1":
                y = self.mul(y,a)
        return y

    def invert(self, a):
        if not a:
            raise ZeroDivisionError("zero residue")
        r, s = self.mod, a
        u, v = ZERO, ONE
        while s:
            q, nxt = self.F.divide(r,s)
            r, s = s, nxt
            u, v = v, self.F.sub(u,self.F.mul(q,v))
        if len(r) == 1:
            return self.F.scale(u,pow(r[0],-1,self.F.p))
        g = self.F.monic(r)
        other, rem = self.F.divide(self.mod,g)
        assert not rem and len(g) < len(self.mod) and len(other)>1
        raise SmallerModulus(min((g,other),key=len))


def division_polynomials(F, a, b):
    """f_n=psi_n for odd n, and psi_n/(2y) for even n."""
    h = F.poly((b,a,0,1))
    y4 = F.scale(F.mul(h,h),16)
    initial = (ZERO, ONE, ONE, F.poly((-a*a,12*b,6*a,0,3)),
               F.scale(F.poly((-8*b*b-a**3,-4*a*b,-5*a*a,20*b,5*a,0,1)),2))
    @lru_cache(maxsize=None)
    def f(n):
        if n < len(initial):
            return initial[n]
        m = n//2
        if n % 2:
            def cube(x):
                return F.mul(F.mul(x,x),x)
            left = F.mul(f(m+2),cube(f(m)))
            right = F.mul(f(m-1),cube(f(m+1)))
            if m % 2:
                right = F.mul(y4,right)
            else:
                left = F.mul(y4,left)
            return F.sub(left,right)
        left = F.mul(f(m+2), F.mul(f(m-1),f(m-1)))
        right = F.mul(f(m-2), F.mul(f(m+1),f(m+1)))
        return F.mul(f(m),F.sub(left,right))
    return f


class Torsion:
    """Represent a point (u, y*v) by (u,v), with y^2=h at the generic point."""

    def __init__(self, ring, h, a):
        self.R, self.h, self.a = ring, ring.reduce(h), a

    def add(self, P, Q):
        if P is None or Q is None:
            return Q if P is None else P
        R, h, F = self.R, self.h, self.R.F
        x,y = P
        u,v = Q
        if x == u:
            if not F.add(y,v):
                return None
            if y != v:
                # On different components these points agree or are inverses.
                R.invert(F.sub(y,v))
                raise ArithmeticError("inconsistent points at the same x")
            num = F.add(F.scale(R.mul(x,x),3),F.poly((self.a,)))
            den = F.scale(R.mul(h,y),2)
        else:
            num, den = F.sub(v,y), F.sub(u,x)
        slope = R.mul(num,R.invert(den))
        rx = F.sub(F.sub(R.mul(h,R.mul(slope,slope)),x),u)
        return rx, F.sub(R.mul(slope,F.sub(x,rx)),y)

    def mult(self, n, P):
        result = None
        for bit in bin(n)[2:]:
            result = self.add(result,result)
            if bit == "1":
                result = self.add(result,P)
        return result


def odd_trace(F, a, h, psi, ell):
    modulus, splits = psi, 0
    while True:
        R = Quotient(F,modulus)
        E = Torsion(R,h,a)
        x, y = R.reduce(X), R.reduce(ONE)
        xp = R.power(x,F.p)
        yp = R.power(E.h,(F.p-1)//2)
        frob = xp, yp
        frob2 = R.power(xp,F.p), R.mul(yp,R.power(yp,F.p))
        try:
            target = E.add(frob2,E.mult(F.p % ell,(x,y)))
            multiple = None
            for t in range(ell):
                if multiple == target:
                    return t, splits
                multiple = E.add(multiple,frob)
            raise ArithmeticError("Frobenius characteristic equation has no solution")
        except SmallerModulus as exc:
            modulus, = exc.args
            splits += 1


def trace_residues(p, a, b):
    """Yield (ell, trace mod ell, proper quotient splits), sufficient for Hasse CRT."""
    if p <= 3 or p % 2 == 0:
        raise ValueError("expected prime field of characteristic greater than 3")
    a, b = a % p, b % p
    if (4*a**3 + 27*b*b) % p == 0:
        raise ValueError("singular curve")
    F = Polynomials(p)
    h = F.poly((b,a,0,1))
    R = Quotient(F,h)
    g = F.gcd(h,F.sub(R.power(X,p),X))
    yield 2, int(len(g)==1), 0
    product = 2
    f = division_polynomials(F,a,b)
    for ell in count(3,2):
        if ell == p or any(ell % d == 0 for d in range(3,isqrt(ell)+1,2)):
            continue
        residue, splits = odd_trace(F,a,h,f(ell),ell)
        yield ell, residue, splits
        product *= ell
        if product*product > 16*p:
            break


def count_points(p, a, b):
    """Return (cardinality, per-ell trace records); input p is prime."""
    t, M, records = 0, 1, []
    for ell, residue, splits in trace_residues(p,a,b):
        t += M*((residue-t)*pow(M,-1,ell) % ell)
        M *= ell
        records.append((ell,residue,splits))
    if t > M//2:
        t -= M
    if t*t > 4*p:
        raise ArithmeticError("CRT trace outside Hasse interval")
    return p+1-t, records
