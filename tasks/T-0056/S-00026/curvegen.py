import math
import random
from dataclasses import dataclass, field

from ec import Curve, is_prime


@dataclass
class Target:
    curve: Curve
    P: tuple
    Q: tuple
    n: int
    k: int
    h: int = 5
    label: str = ""
    meta: dict = field(default_factory=dict)

    @property
    def p(self):
        return self.curve.p

    def as_dict(self):
        c = self.curve
        return {
            "label": self.label, "p": c.p, "a": c.a, "b": c.b,
            "Px": self.P[0], "Py": self.P[1], "Qx": self.Q[0], "Qy": self.Q[1],
            "n": self.n, "h": self.h,
        }


def random_prime(bits, rng):
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if p > 3 and is_prime(p):
            return p


def planted_curve(bits, rng, cofactor=5, max_tries=100000):
    if bits < 8:
        raise ValueError("bits must be >= 8")
    p = random_prime(bits, rng)
    for attempt in range(max_tries):
        if attempt and attempt % 400 == 0:
            p = random_prime(bits, rng)
        a, b = rng.randrange(p), rng.randrange(p)
        try:
            E = Curve(p, a, b)
        except ValueError:
            continue
        N = E.group_order(rng)
        if N is None or N % cofactor:
            continue
        n = N // cofactor
        if n <= cofactor or n * n <= 16 * p or not is_prime(n):
            continue
        with E.uncounted():
            for _ in range(16):
                P = E.mul(cofactor, E.random_point(rng))
                if P is not None:
                    break
            else:
                continue
            if E.mul(n, P) is not None:
                raise AssertionError("order check failed")
        return E, P, n
    raise RuntimeError("no curve found")


def plant(E, P, n, rng, label=""):
    k = rng.randrange(1, n)
    with E.uncounted():
        Q = E.mul(k, P)
    return Target(E, P, Q, n, k, label=label)


def validate_structure(E, P, n, h, rng, full_order=True):
    with E.uncounted():
        ok = {
            "p_prime": is_prime(E.p),
            "n_prime": is_prime(n),
            "P_on_curve": E.on_curve(P),
            "P_nonzero": P is not None,
            "nP_is_O": E.mul(n, P) is None,
            "hn_in_hasse": abs(E.p + 1 - h * n) <= 2 * math.isqrt(E.p) + 1,
        }
        if full_order:
            N = E.group_order(rng)
            ok["order_is_hn"] = N == h * n
    return ok


def load_instance(d):
    c = d["curve"]
    E = Curve(int(c["p"]), int(c["a"]), int(c["b"]))
    P = (int(d["P"]["x"]), int(d["P"]["y"]))
    Q = (int(d["Q"]["x"]), int(d["Q"]["y"]))
    t = Target(E, P, Q, int(d["n"]), None, h=int(d["h"]), label=d["id"])
    t.meta["bits"] = d["bits"]
    return t
