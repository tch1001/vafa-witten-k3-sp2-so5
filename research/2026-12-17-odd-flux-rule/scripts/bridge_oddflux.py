#!/usr/bin/env python3
"""What the duality bridge says with the corrected odd-class charge-4 numbers.

Reuses (read only) the Bridge / System classes of collab/scratch/shift/shift_scan.py,
exactly as collab/scratch/charge4/bridge_with_306.py does.  Nothing in that file is changed.
In the repo the same file sits at research/2026-12-16-shift-and-flux/scripts/shift/shift_scan.py.

Run: python3 -I bridge_oddflux.py [path/to/shift_scan.py]
"""
import io, contextlib, pathlib, sys
from fractions import Fraction as Fr

cands = [pathlib.Path(a) for a in sys.argv[1:]] + [
    pathlib.Path(__file__).resolve().parent.parent.parent / "2026-12-16-shift-and-flux" / "scripts" / "shift" / "shift_scan.py",
    pathlib.Path("/mnt/project-files/collab/scratch/shift/shift_scan.py"),
]
path = next(p for p in cands if p.exists())
src = path.read_text()
cut = src.index('print("=" * 78)')
ns = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], "shift_scan_defs", "exec"), ns)
Bridge, RULE, KAPPA = ns["Bridge"], ns["RULE"], ns["KAPPA"]


def show(x):
    return "inconsistent" if x[0] == "inconsistent" else ("free" if x[0] == "free" else str(x[1]))


def base(s):
    """repo data through charge 3 except X_3: odd 0,0,0,1/4; even 0,0,0,0; X_0, X_1, X_2."""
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
ODD4 = [("spinor rule, repo weights", Fr(396)), ("spinor rule, weight 1 at Delta", Fr(348)),
        ("spinor rule, limits of bundles only", Fr(324))]

for s in [Fr(9, 2), Fr(5), Fr(11, 2), Fr(6)]:
    B, S = base(s)
    print("=" * 72)
    print(f"shift s = {s}: free parameters after repo data through charge 3 (X_3 not imposed): {S.dim()}")
    print("   bridge value of odd-even at charge 4:", show(S.value(B.diff(4))))
    for name, odd in ODD4:
        T = S.copy()
        T.add(B.coef(1, 4), EVEN4)
        ok_even = T.consistent()
        if ok_even:
            T.add(B.coef(2, 4), odd)
        if not ok_even:
            print(f"   even(4) = 306: INCONSISTENT (so odd(4) = {odd} is not reached)")
            continue
        if not T.consistent():
            print(f"   even(4) = 306, odd(4) = {odd} [{name}]: INCONSISTENT")
            continue
        print(f"   even(4) = 306, odd(4) = {odd} [{name}]: consistent, free parameters left {T.dim()}")
        print("        X_3 :", show(T.value(B.coef(0, 3))))
        U = T.copy()
        U.add(B.coef(0, 3), RULE[3])
        if not U.consistent():
            print("        adding X_3 = 2400: INCONSISTENT")
        else:
            print(f"        adding X_3 = 2400: consistent, free parameters left {U.dim()};"
                  f" X_4 = {show(U.value(B.coef(0, 4)))}, even(5) = {show(U.value(B.coef(1, 5)))},"
                  f" odd(5) = {show(U.value(B.coef(2, 5)))}, odd-even(5) = {show(U.value(B.diff(5)))}")

print("=" * 72)
print("Summary: below s = 11/2 the bridge fixes odd-even at charge 4 (3 at s = 9/2, 16 at s = 5),")
print("and none of 90, 42, 18 matches.  From s = 11/2 up the charge-4 difference is a free input.")
