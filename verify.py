"""Rational upper certificate for the hard-sphere shear resolvent."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path
import runpy

# Local import also works with python -I.
matrix = runpy.run_path(str(Path(__file__).with_name("collision.py")))
coll, w2 = matrix["coll"], matrix["weight2"]
K, S, GAP, I = 7, 4, 8, 44
LO = F(17724538509055, 10**13)
HI = LO + F(1, 10**13)


def check_constants():
    def atan(n, m):
        return sum(F((-1)**i, (2*i+1)*n**(2*i+1)) for i in range(m))
    assert LO**2 < 16*atan(5, 14)-4*atan(239, 5)
    assert HI**2 > 16*atan(5, 15)-4*atan(239, 6)
    assert 4*F(4, 5)*LO*F(14142, 10000) > GAP
    assert 2*10000**2 > 14142**2


def norm(l, i):
    leading = F(l*comb(2*l, l), 2**l)
    return F(prod(range(1, 2*l+1, 2))*l*(l+1), 2) * w2(l, i)/leading**2


def read_vector():
    vec = {}
    for line in Path(__file__).with_name("witness.txt").read_text().splitlines():
        l, i, a = map(int, line.split())
        assert l >= 1 and i >= 0 and 2 <= l+2*i <= 15 and (l, i) not in vec
        vec[l, i] = F(a, 10**16)
    return vec


def streaming(vec):
    out = defaultdict(F)
    for (l, j), a in vec.items():
        out[l+1, j] += a
        if j:
            out[l+1, j-1] -= a
        if l > 1:
            c = F(l*l-1, 4*l*l-1)
            out[l-1, j] += (2*j+2*l+1)*c*a
            out[l-1, j+1] -= 2*(j+1)*c*a
    out.pop((1, 0), None)
    return out


def tail(l, row):
    # Bound squared norm for radial indices >= I via a geometric series.
    jmax = max(row)
    assert I >= jmax + 2
    ratio = (w2(l, I+1)/w2(l, I))*F(I+1, 2*(I+1-jmax))**2
    assert ratio < 1
    bound = F(0)
    for j, a in row.items():
        c = sum(F(comb(I, n)*comb(j, n), 2**(I+j-2*n))/w2(l, n)
                for n in range(j+1))
        bound += 2*HI*w2(l, j)*abs(a)*c
    return norm(l, I)*bound**2/(1-ratio)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_constants()
    x = read_vector()
    z = streaming(x)
    cost = x[2, 0]
    error = remainder = F(0)
    for l in range(1, 17):
        row = {j: a for (r, j), a in x.items() if r == l}
        even = l % 2 == 0
        if even and row:
            remainder += tail(l, row)
        for i in (range(I) if even else row):
            a = row.get(i, F(0))
            c = sum(w2(l, j)*v*coll(l, i, j) for j, v in row.items())
            rhs = int((l, i) == (2, 0)) + S*a + (K if even else -K)*z[l, i]
            rs = [rhs - root*c for root in (LO, HI)]
            cost += norm(l, i)*max((a if even else -a)*r for r in rs)
            if even:
                error += norm(l, i)*max(r*r for r in rs)
    bound = K**2*(cost+(error+remainder)/(GAP-S))
    assert bound < F(399, 100) < S
    print("Witness coordinates:", len(x))
    print("Upper bound for 49 m(4,7) in millionths:", -(-bound*10**6 // 1))
    print("Squared residual tail in trillionths, upper bound:", -(-remainder*10**12 // 1))
    print("PASS: 49 m(4,7) < 3.99 < 4")


if __name__ == "__main__":
    main()
