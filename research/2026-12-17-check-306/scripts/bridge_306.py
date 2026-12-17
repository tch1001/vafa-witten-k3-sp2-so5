#!/usr/bin/env python3
"""What the confirmed even-class number 306 means for the shift, through the duality bridge.

Run:  python3 -I bridge_306.py             (standard library only, exact arithmetic, a few seconds)

Reuses, read only, the Bridge / System classes of shift_scan.py (the Dec 16 shift derivation): its definitions are
executed from the file's source up to its first report section.  The file is looked for next to this folder, in
the shared collab layout or in the repo layout.

Inputs are the repo's rule counts: zero flux X_0, X_1, X_2 = 5/32, 0, 15/2 (and X_3 = 2400 where stated),
odd flux 0, 0, 0, 1/4 through charge 3, even flux 0 through charge 3.
"""
import contextlib
import io
import pathlib
import sys
from fractions import Fraction as Fr

HERE = pathlib.Path(__file__).resolve().parent
CANDIDATES = [
    HERE.parent / "shift" / "shift_scan.py",                                              # collab/scratch layout
    HERE.parent.parent / "2026-12-16-shift-and-flux" / "scripts" / "shift" / "shift_scan.py",   # repo layout
    pathlib.Path("/mnt/project-files/collab/scratch/shift/shift_scan.py"),
]
src_path = next((p for p in CANDIDATES if p.is_file()), None)
if src_path is None:
    sys.exit("shift_scan.py not found; looked in:\n  " + "\n  ".join(str(p) for p in CANDIDATES))
src = src_path.read_text()
ns = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:src.index('print("=" * 78)')], "shift_scan_defs", "exec"), ns)
Bridge, RULE, KAPPA = ns["Bridge"], ns["RULE"], ns["KAPPA"]
OK = []


def check(label, cond):
    OK.append(label)
    print("   [%s] %s" % ("ok" if cond else "FAIL", label))
    if not cond:
        sys.exit("STOP: a check failed: " + label)


def system(s, X, kappa=KAPPA, eps=Fr(0)):
    """Bridge at shift s with zero-flux counts X (as many as given), odd 0,0,0,kappa and even 0,0,0,eps."""
    B = Bridge(s)
    S = B.sys.copy()
    for n, x in enumerate(X):
        S.add(B.coef(0, n), x)
    for n, x in enumerate([0, 0, 0, kappa]):
        S.add(B.coef(2, n), x)
    for n, x in enumerate([0, 0, 0, eps]):
        S.add(B.coef(1, n), x)
    return B, S


def val(S, f):
    kind, v = S.value(f)[0], S.value(f)[1] if len(S.value(f)) > 1 else None
    return v if kind == "fixed" else kind


def linear_form(s, nX, target):
    """Coefficients of a charge-4 number as a linear function of (X_0.., kappa, eps), by unit probes."""
    names = ["X_%d" % i for i in range(nX)] + ["kappa", "eps"]
    out = []
    for i in range(nX + 2):
        X = [Fr(int(j == i)) for j in range(nX)]
        B, S = system(s, X, kappa=Fr(int(i == nX)), eps=Fr(int(i == nX + 1)))
        out.append(val(S, B.coef(*target)))
    B, S = system(s, [Fr(0)] * nX, kappa=Fr(0), eps=Fr(0))
    assert val(S, B.coef(*target)) == 0
    return names, out


def fmt(names, coefs):
    return " + ".join("(%s) %s" % (c, n) for n, c in zip(names, coefs) if c != 0).replace("+ (-", "- (")


EVEN = Fr(306)
print("bridge code:", src_path.name, "(Dec 16 shift derivation)")
print("=" * 96)
print("Shift 9/2: every charge-4 number is fixed by the data through charge 2")
B, S = system(Fr(9, 2), RULE[:3])
x3, e4, o4 = val(S, B.coef(0, 3)), val(S, B.coef(1, 4)), val(S, B.coef(2, 4))
print("   X_3 = %s, a_even(4) = %s, a_odd(4) = %s, odd - even = %s" % (x3, e4, o4, o4 - e4))
names, co = linear_form(Fr(9, 2), 3, (1, 4))
print("   a_even(4) = " + fmt(names, co))
check("at 9/2 the bridge needs a_even(4) = 1035/8, and it does not depend on kappa or on X_3",
      e4 == Fr(1035, 8) and co[3] == 0)
T = S.copy()
T.add(B.coef(1, 4), EVEN)
check("a_even(4) = 306 is inconsistent with shift 9/2", not T.consistent())
print("   306 at shift 9/2 would need, changing one input alone:  X_2 = %s (rule: 15/2)  or  X_0 = %s (rule: 5/32)"
      % ((EVEN - co[0] * RULE[0]) / co[2], (EVEN - co[2] * RULE[2]) / co[0]))

print("=" * 96)
print("Shift 5: one free number, a_even(4) and X_3 are tied")
B, S = system(Fr(5), RULE[:3])
names, co = linear_form(Fr(5), 4, (1, 4))
print("   a_even(4) = " + fmt(names, co))
T = S.copy()
T.add(B.coef(1, 4), EVEN)
check("a_even(4) = 306 is consistent with shift 5 on its own", T.consistent())
x3_5, o4_5 = val(T, B.coef(0, 3)), val(T, B.coef(2, 4))
print("   with 306:  X_3 = %s,  a_odd(4) = %s,  odd - even = %s" % (x3_5, o4_5, o4_5 - EVEN))
check("then X_3 = 32 * 306 + 151 = 9943 (not 2400) and a_odd(4) = 322", x3_5 == 32 * EVEN + 151 == 9943 and o4_5 == 322)
U = T.copy()
U.add(B.coef(0, 3), RULE[3])
check("306 together with X_3 = 2400 is inconsistent with shift 5", not U.consistent())
B, S = system(Fr(5), RULE[:4])
check("shift 5 with X_3 = 2400 needs a_even(4) = 2249/32", val(S, B.coef(1, 4)) == Fr(2249, 32))

print("=" * 96)
print("Shift 11/2 and 6: charge 4 is no longer predicted")
for s in (Fr(11, 2), Fr(6)):
    B, S = system(s, RULE[:4])
    free_before = S.dim()
    T = S.copy()
    T.add(B.coef(1, 4), EVEN)
    print("   s = %s: with X_3 = 2400 the bridge leaves %d free numbers; a_even(4) is %s; with 306 imposed: %s, %d left"
          % (s, free_before, val(S, B.coef(1, 4)), "consistent" if T.consistent() else "INCONSISTENT", T.dim()))
    check("s = %s: 306 and 2400 are compatible, as inputs" % s, T.consistent() and val(S, B.coef(1, 4)) == "free")
    for name, v in [("strict rule, a_odd(4) = -5838", Fr(-5838)), ("bundles only, a_odd(4) = 276", Fr(276))]:
        V = T.copy()
        V.add(B.coef(2, 4), v)
        print("      adding %s: %s, %d free left, X_4 = %s"
              % (name, "consistent" if V.consistent() else "INCONSISTENT", V.dim() if V.consistent() else 0,
                 val(V, B.coef(0, 4)) if V.consistent() else "-"))

print("=" * 96)
print("Other ways of counting the even class (none is the repo's rule), and what each would mean")
B9, S9 = system(Fr(9, 2), RULE[:3])
B5, S5 = system(Fr(5), RULE[:3])
for name, v in [("repo rule", Fr(306)), ("stable pairs with weight 1/2", Fr(168)), ("coarse Sym^2", Fr(300)),
                ("Hilb^2", Fr(324)), ("trivial symmetry only", Fr(24))]:
    T9 = S9.copy()
    T9.add(B9.coef(1, 4), v)
    T5 = S5.copy()
    T5.add(B5.coef(1, 4), v)
    print("   %-30s a_even(4) = %-4s  shift 9/2: %-12s  shift 5: X_3 = %s"
          % (name, v, "consistent" if T9.consistent() else "inconsistent", val(T5, B5.coef(0, 3))))
print("=" * 96)
print("ALL %d CHECKS PASSED." % len(OK))
print("306 rules out shift 9/2 on the even class alone; shift 5 would need X_3 = 9943;")
print("the rule's 2400 and 306 can stand together only from shift 11/2 up, where the bridge does not predict them.")
