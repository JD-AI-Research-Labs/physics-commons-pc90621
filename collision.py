"""Exact hard-sphere collision entries in the Laguerre convention of gap.md."""

from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial


@lru_cache(None)
def rising(x, n):
    """Rising factorial (x)_n."""
    return rising(x, n - 1) * (x + n - 1) if n else F(1)


def weight2(l, i):
    """Squared row weight w_i^2 in angular degree l."""
    return rising(l + F(3, 2), i) / factorial(i)


@lru_cache(None)
def _factor(l, n, m):
    degree = 2 * n + l
    result = F(0)
    for p in range(1, degree // 2 + 1):
        coeff = comb(degree, 2 * p)
        if p <= n:
            coeff -= (4**p * rising(n - p + 1, p)
                      * rising(n + l + F(3, 2) - p, p) / factorial(2 * p + 1))
        result += coeff * factorial(2 * p + 1) / rising(F(3, 2), m + 2 * p)
    return result * rising(F(-1, 2), m) / weight2(l, n)


@lru_cache(None)
def coll(l, i, j):
    """Return <p_i,(-L)p_j> / (sqrt(pi) w_i w_j) as a Fraction."""
    if l < 1 or min(i, j) < 0:
        raise ValueError("use angular degree >= 1 and radial indices >= 0")
    total = sum(comb(i, n) * comb(j, n) * _factor(l, n, i + j - 2*n)
                for n in range(min(i, j) + 1))
    return total * F(16, 2**(i + j + l))
