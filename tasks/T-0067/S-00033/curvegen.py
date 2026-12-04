"""Cofactor-5 prime-field curve and planted ECDLP target generator (T-0056 methodology)."""

from dataclasses import dataclass, field
import math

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
    def p(self) -> int:
        return self.curve.p


def random_prime(bits: int, rng) -> int:
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if p > 3 and is_prime(p):
            return p


def planted_curve(bits: int, rng, cofactor: int = 5, max_tries: int = 100000):
    """Generate a prime-field curve E/F_p with exact bitlen(p) == bits and #E = cofactor * n, n prime."""
    if bits < 8:
        raise ValueError("bits must be >= 8")
    p = random_prime(bits, rng)
    for attempt in range(max_tries):
        if attempt and attempt % 400 == 0:
            p = random_prime(bits, rng)
        a = rng.randrange(p)
        b = rng.randrange(p)
        try:
            E = Curve(p, a, b)
        except ValueError:
            continue
        N = E.group_order(rng)
        if N is None or N % cofactor != 0:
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
                raise AssertionError("exact-order check failed")
        return E, P, n
    raise RuntimeError(f"no cofactor-{cofactor} curve found for {bits} bits")


def plant(E: Curve, P, n: int, rng, label: str = "") -> Target:
    k = rng.randrange(1, n)
    with E.uncounted():
        Q = E.mul(k, P)
    return Target(E, P, Q, n, k, label=label)


def validate_structure(E: Curve, P, n: int, h: int, rng, full_order: bool = True) -> dict:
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
            ok["order_is_hn"] = E.group_order(rng) == h * n
    return ok
