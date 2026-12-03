"""Check the repetition-two lower bounds and the displayed noise weights."""

from fractions import Fraction as F
from math import comb, ceil
from pathlib import Path
import json

from mpmath import iv


ROOT = Path(__file__).resolve().parent
iv.dps = 65


def r2_lower(n):
    N = 2*n
    L = N//20
    first = (F(comb(n,2), (N-1)*(N-3))
             - F(3*comb(n,4), (N-1)*(N-3)*(N-5)*(N-7)))
    return first * F(L*(2*N-L-1), N*(N-1))


def noise_weight(r, n, delta):
    delta = F(delta)
    d = iv.mpf(delta.numerator) / iv.mpf(delta.denominator)
    # This is exactly (lambda-log_2(r*n))*ln(2)/delta for lambda=100.
    value = (100*iv.ln(2) - iv.ln(r*n)) / d
    proposal = ceil(float(value.b))
    # The proposal is accepted only after a certified interval comparison.
    assert value.a > proposal-1 and value.b <= proposal
    return proposal, str(value)


def main():
    rows = []
    for exponent in range(15,24):
        n = 2**exponent
        lower = r2_lower(n)
        assert lower > F(114,10000)
        if exponent == 15:
            assert lower > F(1142347,100000000)
        delta = F(27,500) if exponent == 15 else F(29,400) if exponent == 16 else F(3,40)
        t4, interval4 = noise_weight(4,n,F(1,20))
        t3, interval3 = noise_weight(3,n,delta)
        assert t3 < t4
        rows.append({'exponent': exponent, 'n': n,
                     'r2_lower_numerator': lower.numerator,
                     'r2_lower_denominator': lower.denominator,
                     'r2_above_0.0114': True,
                     'lambda': 100, 'delta3': str(delta),
                     't4': t4, 't3': t3,
                     'unrounded_t4_interval': interval4,
                     'unrounded_t3_interval': interval3})
    expected = {15:(1151,1071),16:(1137,788),17:(1123,753),
                20:(1082,725),23:(1040,697)}
    for row in rows:
        if row['exponent'] in expected:
            assert (row['t4'],row['t3']) == expected[row['exponent']]
    output = {'status':'passed', 'interval_precision_decimal_digits':65,
              'r2_comparison':'exact fractions', 'noise_ceiling':'certified interval comparisons',
              'results':rows}
    (ROOT/'r2_noise_results.json').write_text(json.dumps(output,indent=2)+'\n')
    print('All nine repetition-two bounds exceed 0.0114 by exact comparison.')
    print('All nine noise-weight comparisons and all five displayed table rows passed.')


if __name__ == '__main__':
    main()
