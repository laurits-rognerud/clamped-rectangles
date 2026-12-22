"""Reproduce the numerical constants and algebra in Clamped-Rectangles-v2.

Run with Python 3 and SymPy. The analytic inequalities are proved in the
manuscript and are outside the scope of these calculations.
"""

from fractions import Fraction as F
from math import factorial

import sympy as sp


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def characteristic_interval(x, n=38):
    """Rational enclosure of cos(x) cosh(x) - 1 near the first positive root."""
    require(0 < x < 5, "Taylor range")
    terms = [x ** (2 * j) / factorial(2 * j) for j in range(n + 1)]
    # From term n onward the ratio is below 1/2 for both absolute series.
    require(F(25, (2 * n + 1) * (2 * n + 2)) < F(1, 2), "tail ratio")
    error = 2 * terms[n]
    cosine = sum((-1) ** j * terms[j] for j in range(n))
    hyperbolic = sum(terms[:n])
    require(cosine > error and hyperbolic > error, "positive factors")
    return ((cosine - error) * (hyperbolic - error) - 1,
            (cosine + error) * (hyperbolic + error) - 1)


def atan_partial(x, n):
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(n))


def check_constants():
    # Machin's identity and alternating upper and lower bounds for arctan.
    pi_lo = 16 * atan_partial(F(1, 5), 26) - 4 * atan_partial(F(1, 239), 9)
    pi_hi = 16 * atan_partial(F(1, 5), 27) - 4 * atan_partial(F(1, 239), 10)
    require(3 < pi_lo < pi_hi < F(22, 7), "pi enclosure")
    lo = F("4.73004074486270402602404810")
    hi = F("4.73004074486270402602404811")
    # The paper excludes (0, 3*pi/2]. On (3*pi/2, 2*pi) the product
    # cos(x) cosh(x) increases strictly, so opposite signs isolate k.
    require(3 * pi_hi / 2 < lo < hi < 2 * pi_lo, "root location")
    require(characteristic_interval(lo)[1] < 0 < characteristic_interval(hi)[0],
            "root bracket")
    b_lo, b_hi = lo**4, hi**4
    c_lo = 4 * b_lo + 2 * pi_lo**4 - 1296
    c_hi = 4 * b_hi + 2 * pi_hi**4 - 1296
    require(F("500.5639017404") < b_lo < b_hi < F("500.5639017405"), "b")
    require(F("901.0737890297") < c_lo < c_hi < F("901.0737890298"), "coefficient")
    require(1296 - 2 * b_lo < 8 * pi_lo**4, "antisymmetric comparison (4)")
    require(F(145, 8) * 3**4 > 1296, "analytic comparison (4)")
    print("Rational enclosures passed. Approximate values follow.")
    print(f"k = {float(lo):.13f}, b = {float(b_lo):.10f}")
    print(f"4b + 2*pi^4 - 1296 = {float(c_lo):.10f}")
    print(f"1296 - 2b = {float(1296 - 2*b_lo):.4f} < 8*pi^4 = {float(8*pi_lo**4):.4f}")


def check_identities():
    x, t = sp.symbols("x t", positive=True)
    f = sp.cosh(t*x) - sp.cos(t*x)
    h = sp.sinh(t*x) - sp.sin(t*x)
    matrix = sp.Matrix([[f, h], [f.diff(x)/t, h.diff(x)/t]]).subs(x, 1)
    require(sp.trigsimp(matrix.det() - 2*(1 - sp.cos(t)*sp.cosh(t))) == 0,
            "clamped beam determinant")

    g = x**2 * (1-x)**2
    def norm_sq(order):
        return sp.integrate(g.diff(x, order)**2, (x, 0, 1))

    d1, d2 = (norm_sq(j) / norm_sq(0) for j in (1, 2))
    require((d1, d2) == (12, 504) and 2*d2 + 2*d1**2 == 1296,
            "square trial quotient")

    # A and B are sqrt(F(v)) and sqrt(F(w)). The variable t now denotes |s|.
    c, b, r = sp.symbols("c b r", positive=True)
    A, B, L = sp.symbols("A B L", nonnegative=True)
    mu = 2*b + 2*sp.pi**4 + L
    remainder = c*(A**2 + B**2) - 2*t*A*B - A**2/c
    square = (sp.sqrt(c)*B - t*A/sp.sqrt(c))**2
    require(sp.simplify(sp.expand(remainder - square).subs(t**2, c**2 - 1)) == 0,
            "completion of the square in (3)")
    require(sp.simplify((r**2 + r**-2)/2 - 1 - (r - r**-1)**2/2) == 0,
            "aspect ratio identity")
    require(sp.simplify(2*b*c + 2*sp.pi**4 + L/c - mu - (c-1)*(2*b-L/c)) == 0,
            "sharper estimate in (1)")
    require(sp.simplify((2*b-L/c) - (4*b+2*sp.pi**4-1296)
                        - (1296 - mu + L*(1-1/c))) == 0,
            "explicit estimate in (1)")
    print("Beam determinant, trial quotient and symbolic identities passed.")


if __name__ == "__main__":
    check_constants()
    check_identities()
