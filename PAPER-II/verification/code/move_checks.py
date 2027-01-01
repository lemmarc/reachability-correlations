"""Exact algebra checks for Sections 8 and 9.

Run with Python and SymPy. Here rho denotes survival, not reciprocity.
Only identities are checked. The probability estimates need a proof.
"""

import sympy as sp


def check(name, expression):
    residual = sp.cancel(expression)
    if residual != 0:
        raise ArithmeticError(f"{name} residual {residual}")
    print(f"OK {name}")


c, t, rho, w = sp.symbols("c t rho w")
r = 1 - t
m = 1 / (1 - c * t)
d = c * t**2 * m
A = t**2 * (1 + (c - 1) * m**2) + d

check("distinct marks", t*m + (c-1)*t**2*m**2 - r*t - A)
gains = [j * r**j * c * t * m for j in (2, 3, 4)]
check("add one vertex", gains[0] - 2*gains[1] + gains[2] - 2*r**2*(t-r)*d)

# Formal first order in inverse graph size w, with rho standing for r_n.
pair = rho**2 + w * (A + d)
four = rho**4 + 6*w*rho**2*A
check("ordinary difference", sp.diff(four - pair**2, w).subs(w, 0) - rho**2*(4*A-2*d))

ordinary = r**2 * (4*A - 2*d) + 2*r**2*(t-r)*d
small = r**2 * (d - c*t**4/(1-c*t**2))
cycle = c**2*r*t + c**3*t**3*m - c**3*t**5/(1-c*t**2)
G = 2*m + 4*(c-1)*t*m**2 + (1+t**2)/(1-c*t**2) - c*r**2
check("combined coefficient", ordinary - small - r**2*t*cycle - c*r**2*t**2*G)

# The expansion 1-t = 2(c-1)+O((c-1)^2) suffices for this leading term.
gap = sp.symbols("gap")
leading = (c*r**2*t**2*G).subs({c: 1 + gap, t: 1 - 2*gap})
check("leading slope", sp.limit(leading/gap, gap, 0) - sp.Rational(80, 3))
