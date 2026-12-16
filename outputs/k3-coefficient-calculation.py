"""Exact SU(2) calibration and Sp(2) deformation dimensions, not Sp(2) VW counts.

Run with Python 3, no external packages. Output is written next to this file.
Conventions: k=c2 of the fundamental bundle; q-shift removed; SU(2)
normalization is the positive series in Tanaka--Thomas, Theorem 1.7.
"""
from fractions import Fraction
from math import comb
from pathlib import Path
import json

N = 30
h = [1] + [0] * N
for m in range(1, N + 1):
    h = [sum(h[n - m*j] * comb(23+j, 23)
             for j in range(n//m + 1)) for n in range(N + 1)]

# Independent logarithmic-derivative recurrence checks the product expansion.
sigma = [0] + [sum(d for d in range(1, n+1) if n % d == 0)
               for n in range(1, N+1)]
rec = [1]
for n in range(1, N+1):
    numerator = 24 * sum(sigma[j] * rec[n-j] for j in range(1, n+1))
    assert numerator % n == 0
    rec.append(numerator // n)
assert h == rec

def su2(k):
    primitive_term = h[2*k-3] if 2*k-3 >= 0 else 0
    multiple_cover = Fraction(h[k//2], 4) if k % 2 == 0 else Fraction(0)
    return Fraction(primitive_term) + multiple_cover

assert [su2(k) for k in range(6)] == [Fraction(1,4), 0, 30, 3200, 176337, 5930496]
data = {
    'status': 'No Sp(2) Vafa-Witten coefficient has been computed by this script.',
    'conventions': 'K3, k=c2(fundamental), q-shift removed; positive SU(2) normalization.',
    'hilbert_scheme_euler': h,
    'su2_vw': {str(k): str(su2(k)) for k in range(13)},
    'sp2_smooth_reducible_deformations': [
        {'k': k, 'bundle': 'F direct-sum O^2',
         'h1_F': k-4, 'su2_tangent_complex_dimension': 4*k-6,
         'additional_tangent_complex_dimension': 2*(k-4),
         'stabilizer_complex_dimension': 3,
         'h2_adjoint': 3,
         'h1_adjoint': 6*k-14}
        for k in range(4,8)
    ],
    'checks': {'product_equals_divisor_sum_recurrence_through_degree': N,
               'su2_first_six_reference_values_match': True}
}
dest = Path(__file__).with_suffix('.json')
dest.write_text(json.dumps(data, indent=2) + '\n')
print(json.dumps(data, indent=2))
