"""Exact-rational certificate for the uniform large-rank Weng estimate.

No floating point or transcendental library is used. Positive intervals are
dyadic, rounded outward after every arithmetic operation. Pi is enclosed by
Machin's formula and alternating rational arctangent series. Integer zeta
values use a positive Dirichlet sum with the elementary integral tail.
"""

from fractions import Fraction
from math import factorial

BITS = 160
SCALE = 1 << BITS
C = 1 << 37


def floor_fraction(x):
    return x.numerator // x.denominator


def ceil_fraction(x):
    return -((-x.numerator) // x.denominator)


class I:
    def __init__(self, lower, upper=None, *, raw=False):
        if upper is None:
            upper = lower
        if raw:
            self.lo, self.hi = lower, upper
        else:
            self.lo = floor_fraction(Fraction(lower) * SCALE)
            self.hi = ceil_fraction(Fraction(upper) * SCALE)
        assert 0 <= self.lo <= self.hi

    def __add__(self, other):
        if not isinstance(other, I):
            other = I(other)
        return I(self.lo + other.lo, self.hi + other.hi, raw=True)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, I):
            other = I(other)
        return I(self.lo * other.lo // SCALE,
                 (self.hi * other.hi + SCALE-1) // SCALE, raw=True)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, I):
            other = I(other)
        assert other.lo > 0
        return I(self.lo * SCALE // other.hi,
                 (self.hi * SCALE + other.lo-1) // other.lo, raw=True)

    def __pow__(self, exponent):
        assert exponent >= 0
        result = I(1)
        for _ in range(exponent):
            result = result * self
        return result


def atan_bounds(q, terms=40):
    assert terms % 2 == 0
    lower = sum((Fraction((-1)**k, (2*k+1)*q**(2*k+1))
                 for k in range(terms)), Fraction(0))
    return lower, lower + Fraction(1, (2*terms+1)*q**(2*terms+1))


a, b = atan_bounds(5)
c, d = atan_bounds(239)
pi = I(16*a - 4*d, 16*b - 4*c)


def lambda_integer(j):
    if j == 2:
        return pi / 6
    cutoff = 64
    lower = sum((Fraction(1, k**j) for k in range(1, cutoff+1)), Fraction(0))
    upper = lower + Fraction(1, (j-1)*cutoff**(j-1))
    zeta = I(lower, upper)
    r = j // 2
    gamma_factor = (Fraction(factorial(r-1)) if j % 2 == 0 else
                    Fraction(factorial(2*r), 4**r * factorial(r)))
    return I(gamma_factor) * zeta / pi**r


v = [I(1)] * 32
rows = [{} for _ in range(32)]
max_row_upper = 0
max_row_index = None
for j in range(1, 32):
    if j > 1:
        v[j] = v[j-1] * lambda_integer(j)
    rows[j][j] = I(1)
    for q in range(1, j):
        rows[j][q] = v[q] * v[j-q] / v[j] * sum(
            (rows[j-q][b] / (q+b) for b in range(1, j-q+1)), I(0))
    total = sum(rows[j].values(), I(0))
    assert total.hi < C * SCALE, j
    if total.hi > max_row_upper:
        max_row_upper, max_row_index = total.hi, j

print('Exact rational certificate: M_j < 2^37 for all 1 <= j <= 31.')
print('Largest certified upper bound occurs at j =', max_row_index)
print('That upper bound is <', (max_row_upper + SCALE-1)//SCALE)

# Elementary rational inequalities used in the induction.
assert factorial(7)*Fraction(7, 22)**8 > Fraction(11, 21)
assert factorial(15)*Fraction(7, 22)**16 > 64
assert Fraction(64**2 * 217, 67**2 * 44) > 4

n = 128
B = (n-1) * ((2*n+1)*C + 2*(2*n+1)**3 * C*C)
lambda_lower = Fraction(factorial(126), 4**63 * factorial(63)) * Fraction(7, 22)**63
assert Fraction(B, 1) / lambda_lower < Fraction(1, 10**22)
print('Exact rational certificate: uniform error at rank 128 is < 10^-22.')
