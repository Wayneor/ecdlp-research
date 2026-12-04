"""Verify ordinary 2-isogeny examples and a rational order-three automorphism."""
from collections import Counter, deque
import json


def phi2(x, y, p):
    # Classical modular polynomial from Sutherland's MIT table, level 2.
    return (x**3 + y**3 - (x*y)**2 + 1488*x*y*(x+y)
            - 162000*(x*x+y*y) + 40773375*x*y
            + 8748000000*(x+y) - 157464000000000) % p


def j_two(a, b, p):
    # y^2 = x(x^2 + ax + b), b(a^2 - 4b) nonzero.
    return 256 * (a*a-3*b)**3 * pow(b*b*(a*a-4*b), -1, p) % p


def model(j, p):
    k = j * pow(1728-j, -1, p) % p
    return 3*k % p, 2*k % p


def trace(a, b, p):
    def chi(value):
        symbol = pow(value % p, (p-1)//2, p)
        return -1 if symbol == p-1 else symbol
    return -sum(chi(x**3+a*x+b) for x in range(p))


def quotient_js(j, p):
    a, b = model(j, p)
    roots = [r for r in range(p) if (r**3 + a*r + b) % p == 0]
    neighbors = []
    for r in roots:
        # Translate the rational kernel point (r,0) to (0,0).
        A, B = 3*r % p, (3*r*r+a) % p
        assert j_two(A, B, p) == j
        neighbors.append(j_two(-2*A, A*A-4*B, p))
    return sorted(neighbors)


def component(start, p):
    graph, todo = {}, deque([start])
    while todo:
        j = todo.popleft()
        if j in graph:
            continue
        roots = [v for v in range(p) if phi2(j, v, p) == 0]
        graph[j] = roots
        todo.extend(roots)
    return graph


def distances(graph, starts):
    distance = {s: 0 for s in starts}
    todo = deque(starts)
    while todo:
        u = todo.popleft()
        for v in graph[u]:
            if v not in distance:
                distance[v] = distance[u]+1
                todo.append(v)
    return distance


def small_volcano(p, start):
    graph = component(start, p)
    assert 0 not in graph and 1728 % p not in graph
    traces = {abs(trace(*model(j, p), p)) for j in graph}
    assert len(traces) == 1
    t = traces.pop()
    assert t and t*t < 4*p
    for j in graph:
        assert graph[j] == quotient_js(j, p)
    floor = [j for j, vs in graph.items() if len(vs) == 1]
    dists = distances(graph, floor)
    depth = max(dists.values())
    # Delta=-368=(-23)*4^2. The maximal-order surface splits at 2.
    assert t*t-4*p == -23*16 and depth == 2
    for j, vs in graph.items():
        height = dists[j]
        predicted = {0: {1: 1}, 1: {0: 2, 2: 1}, 2: {1: 1, 2: 2}}
        assert Counter(dists[v] for v in vs) == predicted[height]
    return dict(p=p, abs_trace=t, discriminant=t*t-4*p, depth=depth,
                levels=[sorted(j for j in graph if depth-dists[j] == i)
                        for i in range(depth+1)])


def add(P, Q, A, B, p):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if (y+v) % p == 0:
            return None
        top, bottom = 3*x*x + 2*A*x + B, 2*y
    else:
        top, bottom = v-y, u-x
    m = top * pow(bottom, -1, p) % p
    z = (m*m - A - x - u) % p
    return z, (m*(x-z)-y) % p


def multiple(k, P, A, B, p):
    R = None
    while k:
        if k & 1:
            R = add(R, P, A, B, p)
        P = add(P, P, A, B, p)
        k >>= 1
    return R


def scale_quotients():
    # Six published prime moduli, fresh curve coefficients in each field.
    primes = [11224163, 3316158457, 581363915983, 255776970728263,
              50619328949074099, 12803334342619808609]
    count = 0
    for p in primes:
        for A, B, y in [(1, 2, 2), (3, 5, 3), (5, 10, 4), (7, 17, 5)]:
            assert y*y == 1 + A + B
            # Supersingular over a prime field p>3 forces trace zero.
            assert multiple(p+1, (1, y), A, B, p) is not None
            j = j_two(A, B, p)
            other = j_two(-2*A, A*A-4*B, p)
            assert j != other and phi2(j, other, p) == 0
            # The quotient's distinguished order-two point gives the dual.
            twice = j_two(4*A, 16*B, p)
            assert twice == j
            count += 1
    return count


def order_three_fixture():
    p = 31
    z = next(i for i in range(2, p) if (i*i+i+1) % p == 0)
    pts = {(x, y) for x in range(p) for y in range(p) if (y*y-x**3-3) % p == 0}
    images = {(z*x % p, y) for x, y in pts}
    assert pts == images
    assert pow(z, 3, p) == 1 and any(z*x % p != x for x, _ in pts)
    # The three images lie on a horizontal line and hence sum to O for x != 0.
    # A point at x=0 on the curve would be an inflection with 3P=O.
    assert all(len({x, z*x % p, z*z*x % p}) == 3 for x, _ in pts if x)
    assert (p+1 - (len(pts)+1)) % p != 0
    return dict(p=p, cube_root=z, affine_points=len(pts))


if __name__ == "__main__":
    print(json.dumps(dict(ok=True, volcano=small_volcano(101, 22),
                          scale_quotients=scale_quotients(), cm=order_three_fixture())))
