"""Normalized small-prime isogenies on short Weierstrass curves, p > 5.

Curves are (p,a,b), ordinary affine points are (x,y) and infinity is None.
Polynomials are coefficient lists in ascending order, with [] representing 0.
"""

from functools import lru_cache
from math import isqrt


def on_curve(curve, point):
    p, a, b = curve
    return point is None or (point[1] ** 2 - point[0] ** 3 - a*point[0] - b) % p == 0


def add(curve, left, right):
    if left is None or right is None:
        return right if left is None else left
    p, a, _ = curve
    x, y = left
    u, v = right
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = (3*x*x + a)*pow(2*y, -1, p) % p
    else:
        slope = (v-y)*pow(u-x, -1, p) % p
    rx = (slope*slope - x - u) % p
    return rx, (slope*(x-rx) - y) % p


def mul(curve, n, point):
    if n < 0:
        raise ValueError("use a nonnegative multiplier")
    acc = None
    for bit in bin(n)[2:]:
        acc = add(curve, acc, acc)
        if bit == "1":
            acc = add(curve, acc, point)
    return acc


def j_invariant(curve):
    p,a,b = curve
    return 1728 * 4*a**3 * pow((4*a**3 + 27*b*b) % p, -1, p) % p


@lru_cache(maxsize=3)
def square_lookup(p):
    sq = [-1] * p
    for y in range((p+1)//2):
        sq[y*y % p] = y
    return sq


def square_root(n,p):
    """Direct lookup for the small validation fields; return None for nonresidues."""
    root = square_lookup(p)[n % p]
    return None if root < 0 else root


def order(curve):
    p,a,b = curve
    sq = square_lookup(p)
    total = 1
    for x in range(p):
        y = sq[((x*x+a)*x+b) % p]
        total += 0 if y < 0 else (1 if y == 0 else 2)
    return total


class Polynomials:
    def __init__(self, p):
        self.p = p

    def clean(self, values):
        result = [c % self.p for c in values]
        while result and not result[-1]:
            result.pop()
        return result

    def add(self, f, g):
        h = f[:] + [0]*max(0,len(g)-len(f))
        for i, c in enumerate(g):
            h[i] += c
        return self.clean(h)

    def scale(self, f, c):
        return self.clean(x*c for x in f)

    def sub(self, f, g):
        return self.add(f, self.scale(g, -1))

    def mul(self, f, g):
        h = [0]*(len(f)+len(g)-1)
        for i,x in enumerate(f):
            for j,y in enumerate(g):
                h[i+j] += x*y
        return self.clean(h)

    def div(self, f, g):
        if not g:
            raise ZeroDivisionError("zero polynomial divisor")
        r = self.clean(f)
        q = [0]*max(0,len(r)-len(g)+1)
        inv = pow(g[-1], -1, self.p)
        while len(r) >= len(g):
            k = len(r)-len(g)
            c = q[k] = r[-1]*inv % self.p
            for j, v in enumerate(g):
                r[k+j] = (r[k+j] - c*v) % self.p
            while r and not r[-1]:
                r.pop()
        return q, r

    def rem(self, f, g):
        return self.div(f, g)[1]

    def invert(self, f, mod):
        a, b, u, v = mod, self.rem(f, mod), [], [1]
        while b:
            quotient, rest = self.div(a, b)
            a, b = b, rest
            u, v = v, self.sub(u, self.mul(quotient, v))
        if len(a) != 1:
            raise ValueError("noninvertible polynomial")
        return self.rem(self.scale(u, pow(a[0], -1, self.p)), mod)

    def derivative(self, f):
        return self.clean(i*f[i] for i in range(1,len(f)))

    def eval(self, f, x):
        value = 0
        for c in reversed(f):
            value = (value*x+c) % self.p
        return value

    def trace(self, f, h):
        """Sum f(root) over the roots of h using Newton's identities."""
        f = self.rem(f, h)
        h = self.scale(h, pow(h[-1], -1, self.p))
        n = len(h)-1
        sums = [n]
        for k in range(1,len(f)):
            s = k*h[n-k] + sum(h[n-j]*sums[k-j] for j in range(1,k))
            sums.append(-s % self.p)
        return sum(c*s for c,s in zip(f,sums)) % self.p


def torsion_x(curve, ell):
    """Polynomial with the distinct x-coordinates of nonzero ell-torsion as roots."""
    p, a, b = curve
    pol = Polynomials(p)
    f = [b,a,0,1]
    psi3 = pol.clean([-a*a,12*b,6*a,0,3])
    if ell == 2:
        return f
    if ell == 3:
        return psi3
    if ell == 5:
        c = pol.clean([-8*b*b-a**3, -4*a*b, -5*a*a, 20*b, 5*a, 0, 1])
        return pol.sub(pol.scale(pol.mul(pol.mul(f,f),c),32),
                       pol.mul(pol.mul(psi3,psi3),psi3))
    raise ValueError("supported degrees are 2, 3 and 5")


def is_prime(p):
    return p >= 2 and all(p%d for d in range(2,isqrt(p)+1))


class Velu:
    """The normalized quotient by a rational generator or stable kernel polynomial."""

    def __init__(self, curve, generator, ell):
        if ell not in (2,3,5) or generator is None or not on_curve(curve, generator):
            raise ValueError("invalid point or unsupported prime degree")
        p,_,_ = curve
        if any(c < 0 or c >= p for c in generator) or mul(curve,ell,generator) is not None:
            raise ValueError("generator must be canonical and have order ell")
        self.kernel = tuple(mul(curve,k,generator) for k in range(ell))
        ring = Polynomials(p)
        h = [1]
        for x in sorted({q[0] for q in self.kernel if q is not None}):
            h = ring.mul(h,[-x,1])
        self._construct(curve,h,ell)

    @classmethod
    def from_kernel_poly(cls, curve, h, ell):
        """h has one root per +/- pair, in increasing coefficient order."""
        obj = cls.__new__(cls)
        obj.kernel = None  # The geometric points need not have F_p coordinates.
        obj._construct(curve,h,ell)
        return obj

    def _construct(self,curve,h,ell):
        p,a,b = curve
        if p <= 5 or not is_prime(p) or (4*a**3+27*b*b)%p == 0 or ell not in (2,3,5):
            raise ValueError("expected a nonsingular short model in prime characteristic > 5")
        ring = Polynomials(p)
        h = ring.clean(h)
        if len(h) != 1+max(1,(ell-1)//2) or h[-1] != 1:
            raise ValueError("invalid monic kernel polynomial degree")
        self.source, self.ell, self.h, self.ring = curve, ell, h, ring
        self.complement, remainder = ring.div(torsion_x(curve,ell),h)
        if remainder:
            raise ValueError("kernel polynomial does not divide the division polynomial")
        f = ring.clean([b,a,0,1])
        slope = ring.clean([a,0,3])
        if ell == 5:
            # A quadratic factor made of two unrelated 5-torsion pairs is invalid.
            denom = ring.invert(ring.scale(f,4),h)
            x2 = ring.rem(ring.sub(ring.mul(ring.mul(slope,slope),denom),[0,2]),h)
            if ring.rem(ring.add(ring.add(ring.mul(x2,x2),ring.scale(x2,h[1])),[h[0]]),h):
                raise ValueError("kernel roots are not closed under doubling")
        t = ring.scale(slope, 1 if ell == 2 else 2)
        u = [] if ell == 2 else ring.scale(f,4)
        w = ring.add(u,ring.mul([0,1],t))
        self.target = (p,(a-5*ring.trace(t,h))%p,(b-7*ring.trace(w,h))%p)
        # Sum over kernel x-roots z of t(z)/(x-z) + u(z)/(x-z)^2.
        hp = ring.derivative(h)
        nt, nu = ring.rem(ring.mul(t,hp),h), ring.rem(ring.mul(u,hp),h)
        self.den = h if ell == 2 else ring.mul(h,h)
        if ell == 2:
            self.num = ring.add(ring.mul([0,1],h),nt)
        else:
            self.num = ring.add(ring.mul([0,1],self.den),ring.mul(nt,h))
            self.num = ring.add(self.num,ring.sub(ring.mul(nu,hp),ring.mul(ring.derivative(nu),h)))
        self.dnum, self.dden = ring.derivative(self.num), ring.derivative(self.den)

    def __call__(self, point):
        if point is None:
            return None
        if not on_curve(self.source, point):
            raise ValueError("point lies outside the source curve")
        x,y = point
        p = self.source[0]
        r = self.ring
        d = r.eval(self.den,x)
        if d == 0:
            return None
        inv = pow(d,-1,p)
        xx = r.eval(self.num,x)*inv % p
        derivative = (r.eval(self.dnum,x)-xx*r.eval(self.dden,x))*inv % p
        return xx, y*derivative % p

    def dual(self):
        """Kernel = phi(E[ell]); power sums of its x-coordinates descend to F_p."""
        r, g, ell = self.ring, self.complement, self.ell
        p,a,b = self.source
        image = r.rem(r.mul(self.num,r.invert(self.den,g)),g)
        inv = pow(ell,-1,p)
        s1 = r.trace(image,g)*inv % p
        if ell == 5:
            s2 = r.trace(r.mul(image,image),g)*inv % p
            h = [(s1*s1-s2)*pow(2,-1,p)%p, -s1%p, 1]
        else:
            h = [-s1%p,1]
        back = Velu.from_kernel_poly(self.target,h,ell)
        if back.target != (p,ell**4*a%p,ell**6*b%p):
            raise ArithmeticError("second quotient has incorrect normalization")
        return Dual(self,back)


class Dual:
    def __init__(self,forward,back):
        self.source, self.target = forward.target, forward.source
        self.back = back
        self.p = self.source[0]
        u = pow(forward.ell,-1,self.p)
        self.xscale, self.yscale = u*u%self.p, u**3%self.p

    def __call__(self,point):
        image = self.back(point)
        if image is None:
            return None
        return image[0]*self.xscale%self.p, image[1]*self.yscale%self.p
