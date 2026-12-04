"""Check two prespecified affine x-class count predictions from public curve coefficients."""

import json
from math import isqrt, lcm, prod
from pathlib import Path

from schoof import count_points


def prime_factors(n):
    remaining = n
    result = {}
    divisor = 2
    while divisor*divisor <= remaining:
        while remaining % divisor == 0:
            result[divisor] = result.get(divisor,0)+1
            remaining //= divisor
        divisor += 1 if divisor == 2 else 2
    if remaining>1:
        result[remaining] = 1
    assert prod(q**e for q,e in result.items()) == n
    return result


def sqrt_mod(rhs,p):
    """Tonelli-Shanks, with None for a nonsquare."""
    if rhs == 0:
        return 0
    if pow(rhs,(p-1)//2,p) != 1:
        return None
    q, s = p-1, 0
    while q%2 == 0:
        q//=2
        s+=1
    z=2
    while pow(z,(p-1)//2,p)==1:
        z+=1
    c,t,r = pow(z,q,p),pow(rhs,q,p),pow(rhs,(q+1)//2,p)
    while t!=1:
        i,v = 1,t*t%p
        while v!=1:
            i+=1
            v=v*v%p
        g=pow(c,1<<(s-i-1),p)
        c,r,s=g*g%p,r*g%p,i
        t=t*c%p
    assert r*r%p==rhs
    return r


def add(P,Q,p,a):
    if P is None or Q is None:
        return P if Q is None else Q
    x,y=P
    u,v=Q
    if x==u:
        if (y+v)%p==0:
            return None
        slope=(3*x*x+a)*pow(2*y,-1,p)%p
    else:
        slope=(v-y)*pow(u-x,-1,p)%p
    z=(slope*slope-x-u)%p
    return z,(slope*(x-z)-y)%p


def mult(k,P,p,a):
    Q=None
    while k:
        if k&1:
            Q=add(Q,P,p,a)
        P=add(P,P,p,a)
        k//=2
    return Q


def certify_size(p,a,b,order):
    """Point orders and Hasse's bound certify the proposed cardinality."""
    divisors=prime_factors(order)
    width=isqrt(4*p)
    lo,hi=p+1-width,p+1+width
    period=1
    witnesses=[]
    for x in range(min(p,256)):
        y=sqrt_mod(((x*x+a)*x+b)%p,p)
        if y is None:
            continue
        point=(x,y)
        assert mult(order,point,p,a) is None
        exact=order
        for q in divisors:
            while exact%q==0 and mult(exact//q,point,p,a) is None:
                exact//=q
        assert mult(exact,point,p,a) is None
        assert all(mult(exact//q,point,p,a) is not None for q in divisors if exact%q==0)
        if period%exact:
            witnesses.append(dict(x=x,y=y,point_order=exact))
            period=lcm(period,exact)
        if (lo+period-1)//period==hi//period and order==hi//period*period:
            return dict(size=order,divisor_lcm=period,hasse_bounds=[lo,hi],witnesses=witnesses)
    raise ArithmeticError("Could not isolate one group cardinality using rational-point orders")


def direct_fibres(p,a,b):
    """Enumerate every x, counting its affine fibre via a table of nonzero squares."""
    squares=bytearray(p)
    for y in range(1,(p+1)//2):
        squares[y*y%p]=1
    square=nonsquare=0
    for x in range(1,p):
        rhs=((x*x+a)*x+b)%p
        fibre=1 if rhs==0 else 2*squares[rhs]
        if squares[x]:
            square+=fibre
        else:
            nonsquare+=fibre
    return square,nonsquare,2*squares[b]


def check(row):
    label=row["id"]
    p,a,b=(int(row[key]) for key in ("p","a","b"))
    assert p>3 and b and (4*a**3+27*b*b)%p
    assert list(prime_factors(p).items())==[(p,1)]
    # U=b*u, V=b*v gives V^2=U^3+a*U^2+b^2. Then X=U+a/3
    # gives a short companion with coefficients -a^2/3 and b^2+2*a^3/27.
    A= -a*a*pow(3,-1,p)%p
    B= (b*b+2*a**3*pow(27,-1,p))%p
    E,e_residues=count_points(p,a,b)
    C,c_residues=count_points(p,A,B)
    te,tc=p+1-E,p+1-C
    D=-tc-1
    cb=1 if pow(b,(p-1)//2,p)==1 else -1
    sq2=p-te-tc-cb-2
    ns2=p-te+tc-cb
    assert sq2%2==ns2%2==0
    sq,ns,zero=sq2//2,ns2//2,1+cb
    assert sq-ns==D and sq+ns+zero+1==E and (D+1)**2<=4*p
    direct=None
    if label=="I-016":
        direct=list(direct_fibres(p,a,b))
        assert direct==[sq,ns,zero]
    return dict(id=label,p=p,a=a,b=b,companion_short=[A,B],E_order=E,C_order=C,t_E=te,t_C=tc,
                square=sq,nonsquare=ns,zero=zero,D=D,chi_b=cb,cutoff_lhs=4*(D+1)**2,
                cutoff_rhs=9*p,passes=4*(D+1)**2<=9*p,direct_fibres=direct,
                E_residues=e_residues,C_residues=c_residues,
                E_certificate=certify_size(p,a,b,E),C_certificate=certify_size(p,A,B,C))


def main():
    inputs=json.loads(Path(__file__).with_name("scale_inputs.json").read_text(encoding="utf-8-sig"))
    assert [r["id"] for r in inputs]==["I-016","I-017"]
    rows=[check(r) for r in inputs]
    return dict(ok=True,rows=rows,both_pass=all(r["passes"] for r in rows))


if __name__=="__main__":
    print(json.dumps(main(),separators=(",",":")))
