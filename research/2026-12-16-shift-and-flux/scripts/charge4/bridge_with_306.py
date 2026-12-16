#!/usr/bin/env python3
"""What the duality bridge says once the charge-4 even-class number 306 is imposed.

Reuses (read only) the Bridge / System classes of collab/scratch/shift/shift_scan.py:
the definitions are executed from that file's source up to its first report section.
Nothing in that file is changed.
"""
import io, contextlib, pathlib
from fractions import Fraction as Fr

src = pathlib.Path("/mnt/project-files/collab/scratch/shift/shift_scan.py").read_text()
cut = src.index('print("=" * 78)')
ns = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "shift_scan_defs", "exec"), ns)
Bridge, RULE, KAPPA = ns["Bridge"], ns["RULE"], ns["KAPPA"]


def show(x):
    return "inconsistent" if x[0] == "inconsistent" else ("free" if x[0] == "free" else str(x[1]))


def base(s):
    B = Bridge(s)
    S = B.sys.copy()
    for n in range(3):
        S.add(B.coef(2, n), 0)
    S.add(B.coef(2, 3), KAPPA)
    for n in range(4):
        S.add(B.coef(1, n), 0)
    for n in range(3):
        S.add(B.coef(0, n), RULE[n])
    return B, S


EVEN4 = Fr(306)
for s in [Fr(9, 2), Fr(5), Fr(11, 2), Fr(6)]:
    B, S = base(s)
    print("=" * 70)
    print(f"shift s = {s}: free parameters after repo data through charge 3 (X_3 not imposed): {S.dim()}")
    print("   X_3      :", show(S.value(B.coef(0, 3))))
    print("   even(4)  :", show(S.value(B.coef(1, 4))))
    print("   odd(4)   :", show(S.value(B.coef(2, 4))))
    print("   odd-even :", show(S.value(B.diff(4))))
    T = S.copy()
    T.add(B.coef(1, 4), EVEN4)
    if not T.consistent():
        print("   imposing even(4) = 306: INCONSISTENT")
    else:
        print(f"   imposing even(4) = 306: consistent, free parameters left {T.dim()}")
        print("      X_3      :", show(T.value(B.coef(0, 3))))
        print("      odd(4)   :", show(T.value(B.coef(2, 4))))
        print("      odd-even :", show(T.value(B.diff(4))))
        U = T.copy()
        U.add(B.coef(0, 3), RULE[3])
        if not U.consistent():
            print("      adding X_3 = 2400: INCONSISTENT")
        else:
            print(f"      adding X_3 = 2400: consistent, free parameters left {U.dim()}")
            print("         odd(4)   :", show(U.value(B.coef(2, 4))))
            print("         odd-even :", show(U.value(B.diff(4))))
            print("         X_4      :", show(U.value(B.coef(0, 4))))
            for name, val in [("bundles only, odd(4) = 276", Fr(276)), ("strict rule, odd(4) = -5838", Fr(-5838))]:
                V = U.copy()
                V.add(B.coef(2, 4), val)
                print(f"         with {name}: {'consistent' if V.consistent() else 'INCONSISTENT'}"
                      + (f", free {V.dim()}, X_4 = {show(V.value(B.coef(0, 4)))}, odd-even(5) = {show(V.value(B.diff(5)))}" if V.consistent() else ""))
