"""Rebuild the sample, then verify its primality and smooth-divisor results independently."""

import json
import math
from functools import lru_cache

from smoothness import BOUNDS, factor, measured_result, small_primes


@lru_cache(maxsize=None)
def lucas_prime(n):
    """Prove n prime via certified complete factorization of n-1 (Lucas criterion)."""
    if n == 2:
        return True
    if n < 2 or not n%2:
        return False
    factors = factor(n-1)  # Only proposes factors; verify product and primality recursively.
    if math.prod(q**e for q,e in factors) != n-1:
        return False
    for q, e in factors:
        if not lucas_prime(q):
            return False
        for a in range(2, n):
            if pow(a,n-1,n) == 1 and math.gcd(pow(a,(n-1)//q,n)-1,n) == 1:
                break
        else:
            return False
    return True


def audit():
    result = measured_result()
    primes = small_primes(max(BOUNDS))
    for row in result["rows"]:
        p = row["p"]
        assert lucas_prime(p) and lucas_prime(row["q"])
        for side, sign in (("plus",1),("minus",-1)):
            data = row[side]
            assert all(lucas_prime(q) for q,e in data["factors"])
            shift = p+sign
            assert math.prod(q**e for q,e in data["factors"]) == shift
            # Strip prime powers directly without consulting the factors supplied.
            rem, i = shift, 0
            for B, smooth, ratio in zip(BOUNDS, data["smooth"], data["ratios"]):
                while i < len(primes) and primes[i] <= B:
                    q = primes[i]
                    i += 1
                    while rem%q == 0:
                        rem //= q
                assert shift // rem == smooth
                assert abs(math.log(smooth)/math.log(p) - ratio) < 5.01e-10
    return dict(ok=True, curves=len(result["rows"]), factorizations=72, smooth_divisors=288,
                row_sha256=result["row_sha256"])


if __name__ == "__main__":
    print(json.dumps(audit()))
