"""Cycle lengths of invertible fractional-linear maps over prime fields."""

from math import isqrt


def _prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p) + 1))


def _matrix(p, coefficients):
    if type(p) is not int or not _prime(p):
        raise ValueError("p must be prime")
    m = tuple(coefficients)
    if len(m) != 4 or any(type(z) is not int for z in m):
        raise ValueError("provide four integer coefficients a, b, c, d")
    a, b, c, d = (z % p for z in m)
    if (a*d - b*c) % p == 0:
        raise ValueError("singular matrix")
    return a, b, c, d


def _factors(n):
    q = 2
    while q*q <= n:
        if n % q == 0:
            yield q
            while n % q == 0:
                n //= q
        q += 1
    if n > 1:
        yield n


def _scalar_power(p, trace, det, n):
    # Store xI+yM as (x,y), replacing M^2 with trace*M-det*I.
    def product(pair, other):
        x, y = pair
        z, w = other
        return (x*z-det*y*w) % p, (x*w+y*z+trace*y*w) % p
    acc, power = (1, 0), (0, 1)
    while n:
        if n & 1:
            acc = product(acc, power)
        power = product(power, power)
        n >>= 1
    return not acc[1]


def cycle_inventory(p, coefficients):
    """Return {period: number_of_cycles} on F_p union {infinity}."""
    a, b, c, d = _matrix(p, coefficients)
    if not b and not c and a == d:
        return {1: p+1}
    trace, det = (a+d) % p, (a*d-b*c) % p
    delta = (trace*trace-4*det) % p
    if not delta:
        return {1: 1, p: 1}
    split = (p != 2 and pow(delta, (p-1)//2, p) == 1)
    fixed = 2 if split else 0
    available = p+1-fixed
    period = available
    for q in _factors(available):
        while period % q == 0 and _scalar_power(p, trace, det, period//q):
            period //= q
    counts = {period: available//period}
    if fixed:
        counts[1] = fixed
    return counts


def period_at(p, coefficients, point):
    """Period of a point, using None for infinity; integers reduce mod p."""
    m = _matrix(p, coefficients)
    a, b, c, d = m
    if point is None:
        fixed = c == 0
    elif type(point) is int:
        x = point % p
        fixed = (a*x+b-x*(c*x+d)) % p == 0
    else:
        raise ValueError("point must be an integer or None")
    return 1 if fixed else max(cycle_inventory(p, m))
