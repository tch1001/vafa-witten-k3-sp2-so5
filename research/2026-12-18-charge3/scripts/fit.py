from fractions import Fraction as F
import sympy as sp
q = sp.Symbol('q')

def fit_poly(pts, slack=1):
    """minimal-degree polynomial through pts (list of (x, Fraction)), requiring `slack` extra points to agree"""
    pts = [(sp.Integer(x), sp.Rational(v.numerator, v.denominator) if isinstance(v, F) else sp.nsimplify(v)) for x, v in pts]
    for d in range(len(pts) - slack):
        P = sp.interpolate(pts[:d + 1], q)
        if all(sp.simplify(P.subs(q, x) - v) == 0 for x, v in pts[d + 1:]):
            return sp.expand(P), d
    return None, None
