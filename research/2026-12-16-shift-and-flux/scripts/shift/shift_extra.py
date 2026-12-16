#!/usr/bin/env python3
"""shift_extra.py -- follow-up numbers for shift-derivation.md.  Run: python3 -I shift_extra.py
Reuses shift_scan.py (same folder) for the exact solver."""
import io, contextlib, importlib.util, os
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("shift_scan", os.path.join(here, "shift_scan.py"))
ss = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    spec.loader.exec_module(ss)
Bridge, RULE, KAPPA, show, unit = ss.Bridge, ss.RULE, ss.KAPPA, ss.show, ss.unit


def setup(s, xs, kappa=KAPPA):
    B = Bridge(s)
    S = B.sys.copy()
    for n in range(3):
        S.add(B.coef(2, n), 0)
    S.add(B.coef(2, 3), kappa)
    for n in range(4):
        S.add(B.coef(1, n), 0)
    for n, x in enumerate(xs):
        S.add(B.coef(0, n), x)
    return B, S


print("A. flux predictions at charges 4, 5 (per class), with the repo inputs")
for s, xs in ((Fr(9, 2), RULE[:3]), (Fr(5), RULE[:4])):
    B, S = setup(s, xs)
    print(f"  s = {s}: inputs X = {[str(x) for x in xs]}, free parameters left {S.dim()}")
    for n in (4, 5):
        print(f"     charge {n}: even class {show(S.value(B.coef(1, n)))}, odd class {show(S.value(B.coef(2, n)))},"
              f" odd - even {show(S.value(B.diff(n)))}, zero flux {show(S.value(B.coef(0, n)))}")
    print("     D = f_odd - f_even on h^p..h^-p:",
          [show(S.value([a - b for a, b in zip(unit(B, 2, j), unit(B, 1, j))])) for j in range(B.J + 1)])

print("B. s = 5: is X_4 sensitive to X_3?  X_4 = a * X_3 + b")
vals = []
for x3 in (Fr(0), Fr(1)):
    B, S = setup(Fr(5), RULE[:3] + [x3])
    vals.append(S.value(B.coef(0, 4))[1])
a, b = vals[1] - vals[0], vals[0]
print(f"     X_4 = {a} * X_3 + ({b});  at X_3 = 2400: {a * 2400 + b};  at X_3 = 119/4: {a * Fr(119, 4) + b}")

print("C. s = 11/2: which further numbers are the free inputs?")
B, S = setup(Fr(11, 2), RULE[:4])
print("     free parameters:", S.dim())
for label, f in (("odd class at charge 4", B.coef(2, 4)), ("even class at charge 4", B.coef(1, 4)), ("X_4", B.coef(0, 4))):
    kind, val = S.value(f)
    print(f"     {label}: {show((kind, val))}")
S2 = S.copy(); S2.add(B.coef(2, 4), 0); S2.add(B.coef(1, 4), 0)
print("     after fixing both flux counts at charge 4 (to 0, as a test): X_4 is", show(S2.value(B.coef(0, 4))), "| free left", S2.dim())

print("D. first six zero-flux coefficients of each consistent scenario")
for s, xs in ((Fr(9, 2), RULE[:3]), (Fr(5), RULE[:4])):
    B, S = setup(s, xs)
    print(f"  s = {s}:", [show(S.value(B.coef(0, n))) for n in range(8)])
    print("        as floats:", ["%.6g" % float(S.value(B.coef(0, n))[1]) for n in range(8)])

print("E. shift read off from first principles, SU(2) and SP2 side by side")
print("     SU(2): s = 1 + (2/3) * k_first + zeros/3, k_first = 3/2  ->", 1 + Fr(2, 3) * Fr(3, 2))
print("     SP2 : s = 3/2 + k_first + zeros,          k_first = 3    ->", Fr(3, 2) + 3)

print("F. cross-check against the earlier table (so5-sanity-check.md): s = 5 with the odd-flux bundle dropped (kappa = 0)")
B, S = setup(Fr(5), RULE[:4], kappa=Fr(0))
print("     X_4 =", show(S.value(B.coef(0, 4))), " (earlier table: 208155/32);  with kappa = 1/4 it is 732187/32")

print("G. two zero-flux inputs that would be needed at s = 9/2 to reach 2400 by changing X_2 or X_0 instead of kappa")
print("     X_3 = 1024 kappa + 1025 eps - 872 X_0 + 222 X_1 - 12 X_2")
print("     with X_0 = 5/32, X_1 = 0, kappa = 1/4: X_2 would have to be", (Fr(256) - 872 * Fr(5, 32) - 2400) / 12)
