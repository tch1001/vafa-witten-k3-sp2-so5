#!/usr/bin/env python3
"""A lower bound on the shift from the growth of the rule's own counts (audit item 5).

Input from charge6-count.md (research/2026-12-18-charge6): a slope-stable symplectic bundle
with point defects is always stable, and a defect of length l at a point contributes the Euler
number of the punctual Quot scheme of rank 4 (4, 14, 40, ...).  Summed over K3 (Euler number 24)
the defects on one bundle give  prod (1 - q^m)^-96.  So, if no contribution is negative,

    odd(n) >= 48,552 * p96(n - 5),         p96(n) = coefficient of prod (1 - q^m)^-96,

48,552 being the number of slope-stable bundles in the odd class at charge 5.  At tau = i y:

    Z_odd(iy) >= 48,552 * exp(-2 pi y (5 - s)) * prod (1 - exp(-2 pi y m))^-96  ~  y^48 exp(8 pi / y).

The bridge (A1) gives, with tau' = i/(2y),

    Z_odd(iy) = 2^-11 (sqrt2 y)^12 [Z_zero - 1025 Z_even + 1024 Z_odd](tau')  <=  C y^12 exp(pi s / y),

because every series on the right starts no lower than q'^(-s), q' = exp(-pi / y).
As y -> 0 the two are compatible only if  s >= 8.

Part 1: the factor 96 in the count tables.
Part 2: p96 and the lower bound at the charges already counted.
Part 3: numerical check of  prod (1 - e^(-2 pi y m))^-96 ~ y^48 e^(8 pi/y) e^(-8 pi y).
Part 4: for each shift below 8, the value of y and the rough charge beyond which the bound is
        violated if the constant C is of order 1 (an illustration; the statement is asymptotic).
Part 5: the series left after dividing the counts by the defect factor.
"""
import math
from fractions import Fraction as Fr

fails = 0


def check(msg, ok):
    global fails
    print(("ok   " if ok else "FAIL ") + msg)
    if not ok:
        fails += 1


N = 40
sigma = [0] + [sum(d for d in range(1, k + 1) if k % d == 0) for k in range(1, N)]
p96 = [1]
for n in range(1, N):
    p96.append(96 * sum(sigma[k] * p96[n - k] for k in range(1, n + 1)) // n)

# part 1
check("p96 starts 1, 96, 4752, 161408 (4 per point: 24*4 = 96)", p96[:4] == [1, 96, 4752, 161408])
check("odd class, charge 6 row 'stable bundle of charge 5, one defect': 48,552 * 96 = 4,660,992", 48552 * 96 == 4660992)
check("even class, same row: 48,576 * 96 = 4,663,296", 48576 * 96 == 4663296)
check("one point of length 2 or two points: 24*14 + 276*16 = 4752", 24 * 14 + 276 * 16 == 4752)

# part 2
odd = {5: 129561, 6: 19087936}
for n in (5, 6):
    lb = 48552 * p96[n - 5] + (4842352 * p96[n - 6] if n >= 6 else 0)
    check("charge %d: bundles with defects alone give %d <= count %d" % (n, lb, odd[n]), lb <= odd[n])

# part 3
def gas(y, terms=200000):
    s = 0.0
    m = 1
    while True:
        x = math.exp(-2 * math.pi * y * m)
        if x < 1e-18 or m > terms:
            break
        s -= 96 * math.log1p(-x)
        m += 1
    return s          # log of prod (1 - e^(-2 pi y m))^-96


for y in (0.2, 0.05, 0.01):
    exact = gas(y)
    asym = 48 * math.log(y) + 8 * math.pi / y - 8 * math.pi * y
    check("log of the defect factor at y = %.2f: %.4f, asymptotic form %.4f" % (y, exact, asym), abs(exact - asym) < 1e-3 * abs(exact) + 1e-6)

# part 4
print()
print("shift   exponent of bridge   exponent of defect gas   bound violated below y ~   i.e. beyond charge ~")
for s2 in range(9, 17):
    s = s2 / 2
    # log lower - log upper = pi (8 - s)/y - 36 log(1/y) + log(48552 * 2^11 / 2^6) - 2 pi y (5 - s) - 8 pi y  (C = 1)
    f = lambda y: math.pi * (8 - s) / y + 36 * math.log(y) + math.log(48552 * 2 ** 5) - 2 * math.pi * y * (5 - s) - 8 * math.pi * y
    if s >= 8:
        print(" %-5s  4 pi sqrt(%.2f n)      4 pi sqrt(4 n)           never (allowed)" % (s, s / 2))
        continue
    lo, hi = 1e-6, 1.0
    # largest y with f(y) > 0 for all smaller y: scan down from 1
    y = 1.0
    ystar = None
    while y > 1e-6:
        if f(y) > 0 and all(f(y * 0.9 ** k) > 0 for k in range(1, 60)):
            ystar = y
            break
        y *= 0.98
    nstar = s / (2 * ystar ** 2)
    print(" %-5s  4 pi sqrt(%.2f n)      4 pi sqrt(4 n)           %.4f                    %.0f" % (s, s / 2, ystar, nstar))

# part 5
print()
inv = [1]
for n in range(1, 8):
    inv.append(-sum(p96[k] * inv[n - k] for k in range(1, n + 1)))
check("prod (1 - q^m)^96 starts 1, -96, 4464, -133760", inv[:4] == [1, -96, 4464, -133760])
ODD = [0, 0, 0, Fr(1, 4), 348, 129561, 19087936]
EVEN = [0, 0, 0, 0, 306, 128256, 19032160]
quo = lambda a: [sum(a[k] * inv[n - k] for k in range(n + 1)) for n in range(7)]
bo, be = quo(ODD), quo(EVEN)
print("counts divided by the defect factor, charges 3..6:")
print("   odd :", [str(x) for x in bo[3:]])
print("   even:", [str(x) for x in be[3:]])
print("   odd - even:", [str(x - y) for x, y in zip(bo[3:], be[3:])])
print("   (only a diagnostic: strictly semistable objects do not carry the free defect factor)")
print()
print("failures: %d" % fails)
