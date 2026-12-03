"""Verify the stored large-weight entropy certificate.

This is a replay verifier: it neither optimizes nor changes the rectangles.
Every JSON binary64 value is interpreted as its exact rational value.
Coverage uses fractions.Fraction; logarithmic bounds use mpmath.iv at 65 dps.
Run: python verify_entropy.py
"""

from fractions import Fraction
from pathlib import Path
import hashlib
import json
import platform

import mpmath
from mpmath import iv


ROOT = Path(__file__).resolve().parent
PRECISION = 65


def exact_interval(value):
    """An interval containing the exact rational value of a stored float."""
    value = Fraction(value)
    return iv.mpf(value.numerator) / iv.mpf(value.denominator)


def entropy2(x):
    if x == 0 or x == 1:
        return iv.mpf(0)
    return -x * iv.ln(x) - (1-x) * iv.ln(1-x)


def tangent(x, t, z):
    """Entropy and its three derivatives at a strictly interior point."""
    c = [z, z, x-2*z, t-x+z, 1-t-z]
    assert all(v.a > 0 for v in c), "A base point is not interior"
    h = -sum(v * iv.ln(v) for v in c)
    hx = iv.ln(c[3] / c[2])
    ht = iv.ln(c[4] / c[3])
    hz = 2*iv.ln(c[2]) + iv.ln(c[4]) - 2*iv.ln(c[0]) - iv.ln(c[3])
    return h, hx, ht, hz


def audit_coverage(data):
    """Check every open grid cell that intersects the required domain."""
    xmin, d = Fraction(data['xmin']), Fraction(data['d'])
    assert xmin == Fraction(512, 2**23)
    assert Fraction(3, 40) < d < Fraction(1, 2)
    rectangles = [tuple(Fraction(v) for v in item[0])
                  for item in data['leaves']]
    for a, b, c, e in rectangles:
        assert xmin <= a < b <= 4*d
        assert xmin/2 <= c < e <= 2*d
    xs = sorted({xmin, 4*d} | {v for a,b,c,e in rectangles for v in (a,b)})
    ys = sorted({xmin/2, 2*d} | {v for a,b,c,e in rectangles for v in (c,e)})
    cells = 0
    for a, b in zip(xs, xs[1:]):
        x = (a+b)/2
        active = [(c, e) for aa,bb,c,e in rectangles if aa <= x <= bb]
        for c, e in zip(ys, ys[1:]):
            if a >= 2*e:
                continue
            y = (c+e)/2
            # All rectangle boundaries are grid lines. A midpoint inclusion
            # consequently proves inclusion of the entire open cell.
            assert any(cc <= y <= ee for cc,ee in active), (a,b,c,e)
            cells += 1
    return cells


def verify(path=ROOT / 'entropy_leaves.json'):
    data = json.loads(Path(path).read_text())
    cells = audit_coverage(data)
    iv.dps = PRECISION
    d = exact_interval(data['d'])
    margin = iv.mpf(7) / 50
    max_endpoint = None
    checked_corners = 0
    for box, base, _unused_float_estimate in data['leaves']:
        a,b,c,e = map(exact_interval, box)
        x0,y0,z1,z2 = map(exact_interval, base)
        h1,hx1,hy1,hz1 = tangent(x0,y0,z1)
        h2,hy2,_hd2,hz2 = tangent(y0,d,z2)
        rem1 = abs(hz1) * (b/2 + z1)
        rem2 = abs(hz2) * (e/2 + z2)
        for x in (a,b):
            for y in (c,e):
                upper = (h1+h2 + hx1*(x-x0) + (hy1+hy2)*(y-y0)
                         + rem1+rem2 - (iv.mpf(2)/3)*entropy2(x)
                         - 2*entropy2(y) - entropy2(d) + margin*x)
                # Compare interval endpoints directly; no binary64 rounding
                # participates in accepting a rectangle.
                assert upper.b < 0, (box, str(upper))
                if max_endpoint is None or upper.b > max_endpoint:
                    max_endpoint = upper.b
                checked_corners += 1
    result = {
        'status': 'passed',
        'rectangles': len(data['leaves']),
        'checked_corners': checked_corners,
        'covered_cells': cells,
        'maximum_upper_endpoint': str(max_endpoint),
        'precision_decimal_digits': PRECISION,
        'python': platform.python_version(),
        'mpmath': mpmath.__version__,
        'stored_rectangles_sha256': hashlib.sha256(Path(path).read_bytes()).hexdigest(),
    }
    print(json.dumps(result, indent=2))
    return result


if __name__ == '__main__':
    verify()
