"""Exact rational verification of the uniform weights-9-through-511 bound.

No floating-point arithmetic is used to establish either inequality.
"""

from fractions import Fraction
from math import factorial

N0 = 2**15  # minimum message length
A = 3*N0   # denominator in (5/3)*w/N0 = 5*w/A


def numerator(w, m):
    """Return A**m * Q_m(5*w/A), by an integer recurrence."""
    z0, z1 = 1, 5*w
    if m == 0:
        return z0
    for _ in range(2, m + 1):
        z0, z1 = z1, 5*w * (z1 + A * z0)
    return z1


def bound(r):
    return sum(
        (Fraction(N0**w * numerator(w, r*w), factorial(w) * A**(r*w))
         for w in range(9, 512)),
        Fraction(0),
    )


for repetitions, bits in ((3, 34), (4, 83)):
    total = bound(repetitions)
    threshold = Fraction(1, 2**bits)
    assert total < threshold
    print(f"r={repetitions}: exact sum < 2^(-{bits})")
