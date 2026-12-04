"""Verify elliptic zeta coefficients against direct point and closed-orbit counts."""
import hashlib
import itertools
import json
import math
from collections import Counter


CASES = ((5,0,1),(5,1,1),(5,4,3),(7,1,0),(7,2,3),(11,1,6),(13,1,1),(13,2,3))
DEGREE = 12


def divisors(n):
    return [d for d in range(1,n+1) if n%d == 0]


def moebius(n):
    sign = 1
    for q in range(2, n+1):
        if n%q == 0:
            n //= q
            sign = -sign
            if n%q == 0:
                return 0
    return sign


def small_modulus(p, degree):
    """For degrees 2 and 3, absence of base-field roots proves irreducibility."""
    for cs in itertools.product(range(p),repeat=degree):
        if cs[0] and all((x**degree+sum(c*x**i for i,c in enumerate(cs)))%p
                         for x in range(p)):
            return cs
    raise ArithmeticError("no irreducible polynomial")


class Extension:
    def __init__(self,p,degree):
        self.p, self.degree, self.q = p, degree, p**degree
        self.mod = small_modulus(p,degree)
        self.basis = [p**i for i in range(degree)]
        self.digits = [tuple((a//b)%p for b in self.basis) for a in range(self.q)]
        self.square_roots = [[] for _ in range(self.q)]
        self.frob = []
        for u in range(self.q):
            self.square_roots[self.mul(u,u)].append(u)
            self.frob.append(self.power(u,p))
        if sorted(self.frob) != list(range(self.q)) or sum(u==v for u,v in enumerate(self.frob))!=p:
            raise ArithmeticError("Frobenius permutation or fixed field")

    def add(self,a,b):
        return sum(((c+d)%self.p)*k for c,d,k in zip(self.digits[a],self.digits[b],self.basis))

    def mul(self,a,b):
        buf = [0]*(2*self.degree-1)
        for i,x in enumerate(self.digits[a]):
            for j,y in enumerate(self.digits[b]):
                buf[i+j] += x*y
        for i in range(len(buf)-1,self.degree-1,-1):
            for j,c in enumerate(self.mod):
                buf[i-self.degree+j] -= buf[i]*c
        return sum((c%self.p)*k for c,k in zip(buf,self.basis))

    def power(self,a,n):
        val=1
        while n:
            if n&1:
                val=self.mul(val,a)
            a=self.mul(a,a)
            n//=2
        return val

    def direct_orbits(self,a,b):
        unseen = set()
        for x in range(self.q):
            rhs = self.add(self.mul(self.add(self.mul(x,x),a),x),b)
            unseen.update((x,y) for y in self.square_roots[rhs])
        size = len(unseen)+1
        orbits = Counter({1:1})  # point at infinity
        while unseen:
            start = next(iter(unseen))
            point = start
            length = 0
            while point in unseen:
                unseen.remove(point)
                length += 1
                point = (self.frob[point[0]],self.frob[point[1]])
            if point != start or self.degree%length:
                raise ArithmeticError("bad Frobenius orbit")
            orbits[length]+=1
        return size, dict(sorted(orbits.items()))


def euler_coefficients(closed,D):
    coeff = [1]+[0]*D
    for n in range(1,D+1):
        count = closed[n]
        if not count:
            continue
        new = [0]*(D+1)
        for k in range(D//n+1):
            factor = math.comb(count+k-1,k)
            for j in range(D-k*n+1):
                new[j+k*n] += coeff[j]*factor
        coeff = new
    return coeff


def direct_base(p,a,b):
    return 1+sum((y*y-x**3-a*x-b)%p == 0 for x in range(p) for y in range(p))


def audit(p,a,b,fields):
    if (4*a**3+27*b*b)%p == 0:
        raise ArithmeticError("singular model")
    N1 = direct_base(p,a,b)
    trace = p+1-N1
    sums = [2,trace]
    for _ in range(2,DEGREE+1):
        sums.append(trace*sums[-1]-p*sums[-2])
    counts = [0]+[p**i+1-sums[i] for i in range(1,DEGREE+1)]
    closed = [0]
    for n in range(1,DEGREE+1):
        numerator = sum(moebius(n//d)*counts[d] for d in divisors(n))
        c,rem = divmod(numerator,n)
        if rem or c<0 or abs(sums[n])**2 > 4*p**n:
            raise ArithmeticError("closed point integrality or Hasse bound")
        closed.append(c)
        if sum(d*closed[d] for d in divisors(n)) != counts[n]:
            raise ArithmeticError("closed point reconstruction")
    observed={}
    for d,field in fields.items():
        number, direct = field.direct_orbits(a,b)
        predicted_orbits = {r:closed[r] for r in divisors(d) if closed[r]}
        if number != counts[d] or direct != predicted_orbits:
            raise ArithmeticError("direct enumeration disagrees with zeta recurrence")
        observed[d] = dict(N=number,orbits=direct)
    euler = euler_coefficients(closed,DEGREE)
    # Multiply the power series by (1-T)(1-pT) and compare the numerator.
    actual_numerator = [v-(p+1)*(euler[i-1] if i>=1 else 0)+p*(euler[i-2] if i>=2 else 0)
                        for i,v in enumerate(euler)]
    if actual_numerator != [1,-trace,p]+[0]*(DEGREE-2):
        raise ArithmeticError("Euler-product coefficient mismatch")
    return dict(p=p,a=a,b=b,t=trace,N1=N1,extensions=observed,
                extension_counts=counts[1:],closed_counts=closed[1:],
                euler_coeffs_sha256=hashlib.sha256(",".join(map(str,euler)).encode("ascii")).hexdigest())


def run():
    fields = {p:{d:Extension(p,d) for d in (2,3)} for p in set(p for p,a,b in CASES)}
    data = [audit(p,a,b,fields[p]) for p,a,b in CASES]
    if not any(r["t"]==0 for r in data) or {r["t"] for r in data if r["p"]==5} != {-3,0,3}:
        raise ArithmeticError("trace zero or opposite twist coverage lost")
    return {"ok":True,"max_degree":DEGREE,"curves":data,
            "irreducibles":{p:{d:list(f.mod)+[1] for d,f in fs.items()} for p,fs in fields.items()}}


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,separators=(",",":")))
