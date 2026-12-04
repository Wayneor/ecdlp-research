"""Exact model/class sampling laws on smooth short Weierstrass curves over F_p."""
from fractions import Fraction
from math import gcd, isqrt
import json


EXTRA_PRIMES = (397,401,409,419,431,433,467,503)
PUBLIC = {
    "id":"I-001",
    "source":"https://ecdlpai.dereklabs.dev/api/v1/instances/I-001",
    "p":"92031864238688105485400538143121826382268912998421731683072033206257804487869",
    "a":"66780434313013275323552928748270304481793221171615836760742707201070562072251",
    "b":"49926646401131159709065076432340744650532242327390476058390067276099410301761",
}


def prime(n):
    return n >= 2 and all(n%d for d in range(2,isqrt(n)+1))


def smooth(a,b,p):
    return (4*a**3+27*b*b)%p != 0


def count_points(a,b,p,square_fibres):
    return 1+sum(square_fibres[((x*x+a)*x+b)%p] for x in range(p))


def symmetry_type(a,b):
    if not a:
        return "j0"
    if not b:
        return "j1728"
    return "generic"


def describe(orbits,p):
    count = len(orbits)
    models = sum(w for _,w,_ in orbits)
    report = {"classes":count,"models":models,"per_draw_model_mass":str(Fraction(models,p*p))}
    if not count:
        return dict(report,tv_classes=None,tv_orders=None,by_type={})
    # The class law gives each orbit mass 1/count. Uniform accepted coefficient
    # pairs give each orbit its cardinality divided by models.
    by_n, by_type = {}, {}
    class_numer = 0
    for kind,w,n in orbits:
        class_numer += abs(w*count-models)
        for histogram,key in ((by_n,n),(by_type,kind)):
            tally = histogram.setdefault(key,[0,0])
            tally[0] += 1
            tally[1] += w
    order_numer = sum(abs(weights*count-copies*models) for copies,weights in by_n.values())
    report.update(tv_classes=str(Fraction(class_numer,2*count*models)),
                  tv_orders=str(Fraction(order_numer,2*count*models)),
                  by_type={kind:{"classes":v[0],"models":v[1]} for kind,v in sorted(by_type.items())})
    return report


def scan(p):
    if not p>3 or not prime(p):
        raise ValueError("expected prime characteristic > 3")
    cubes = [x**3 % p for x in range(p)]
    sq = [0]*p
    for y in range(p):
        sq[y*y%p]+=1
    powers = [(pow(u,4,p),pow(u,6,p)) for u in range(1,p)]
    visited = bytearray(p*p)
    by_orbit = []
    singular = 0
    exhaust_all_point_counts = p<=101
    for a in range(p):
        for b in range(p):
            slot = p*a+b
            if visited[slot]:
                continue
            if not (4*cubes[a]+27*b*b)%p:
                singular += 1
                continue
            group = {(p*((a*m)%p)+(b*n)%p) for m,n in powers}
            kind = symmetry_type(a,b)
            stabilizer = {"generic":2,"j0":gcd(6,p-1),"j1728":gcd(4,p-1)}[kind]
            if len(group)*stabilizer != p-1 or sum(a*m%p==a and b*n%p==b for m,n in powers)!=stabilizer:
                raise ArithmeticError("orbit-stabilizer mismatch")
            size = count_points(a,b,p,sq)
            if (size-(p+1))**2>4*p:
                raise ArithmeticError("Hasse bound")
            for idx in group:
                if visited[idx]:
                    raise ArithmeticError("overlapping orbits")
                visited[idx] = 1
                if exhaust_all_point_counts and idx!=slot:
                    u,v = divmod(idx,p)
                    if count_points(u,v,p,sq) != size:
                        raise ArithmeticError("inconsistent point counts within an orbit")
            by_orbit.append((kind,len(group),size))
    if singular != p or sum(visited) != p*(p-1):
        raise ArithmeticError("singular model count")
    expected = 2*(p-2)+gcd(6,p-1)+gcd(4,p-1)
    if len(by_orbit) != expected:
        raise ArithmeticError("class count")
    info = {}
    for name,predicate in [
        ("all", lambda n:True),
        ("cofactor5_prime_except_5",lambda n:n%5==0 and n//5!=5 and prime(n//5)),
        ("production_numeric",lambda n:n%5==0 and n//5>5 and (n//5)**2>16*p and prime(n//5)),
    ]:
        accepted=[r for r in by_orbit if predicate(r[2])]
        record=describe(accepted,p)
        record["generic_only"]=describe([r for r in accepted if r[0]=="generic"],p)
        if record["generic_only"]["tv_classes"] not in (None,"0"):
            raise ArithmeticError("unexpected generic weighting bias")
        if name=="production_numeric" and set(record["by_type"])-{"generic"}:
            raise ArithmeticError("exceptional model passed the prime-cofactor filter")
        # Compare independently using stabilizer-only weighting 1/Aut(E).
        if accepted:
            wsum=sum(Fraction(w,p-1) for _,w,_ in accepted)
            tv=sum(abs(Fraction(w,p-1)/wsum-Fraction(1,len(accepted))) for _,w,_ in accepted)/2
            if str(tv)!=record["tv_classes"]:
                raise ArithmeticError("stabilizer weight check")
        info[name]=record
    return {"p":p,"singular":singular,"direct_point_counts":sum(visited) if exhaust_all_point_counts else expected,
            "populations":info}


def main():
    fields = [p for p in range(5,102) if prime(p)]+list(EXTRA_PRIMES)
    rows = [scan(p) for p in fields]
    P,A,B = (int(PUBLIC[k]) for k in ("p","a","b"))
    if not (0<A<P and 0<B<P and smooth(A,B,P) and P%2):
        raise ArithmeticError("public geometry is not in the generic stratum")
    # With a,b nonzero the stabilizer conditions are u^4=u^6=1, equivalent
    # to u^2=1. The two roots are distinct in odd characteristic.
    public = dict(PUBLIC,stabilizer=2,orbit_size=str((P-1)//2))
    print(json.dumps({"ok":True,"public":public,"field_count":len(fields),
                      "scope":"Uniform coefficient draws and an exact order oracle at each fixed p.",
                      "production_rule":"N=5r, r prime, r>5, r^2>16p",
                      "rows":rows},
                     sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
