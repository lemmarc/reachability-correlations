"""2026-12-23 UTC. Separate replay by positive exponential series and symbolic cancellation."""
from fractions import Fraction as Q
from math import factorial
from sympy import symbols, factor

c,t = symbols('c t')
r,m = 1-t,1/(1-c*t)
d = c*t*t*m
a = t*t*(1+(c-1)*m*m)+d
ordinary = r*r*(4*a-2*d)+2*r*r*(t-r)*d
small = r*r*(d-c*t**4/(1-c*t*t))
large = r*r*t*(c*c*r*t+c**3*t**3*m-c**3*t**5/(1-c*t*t))
limit = c*r*r*t*t*(2*m+4*(c-1)*t*m*m+(1+t*t)/(1-c*t*t)-c*r*r)
if factor(ordinary-small-large-limit)!=0:
    raise ArithmeticError("symbolic simplification")
print("limit equality checked by rational polynomial cancellation")

def compare(c,s):
    # The ratio of successive terms of exp(u) from index 40 is at most u/41.
    left,right = Q(0),Q(1,10)
    for _ in range(52):
        z = (left+right)/2
        u = c*(1-z)
        low = sum(u**j/factorial(j) for j in range(40))
        high = low + u**40/factorial(40)/(1-u/41)
        if high*z<1:
            left=z
        elif low*z>1:
            right=z
        else:
            raise ArithmeticError("insufficient precision")
    if not (0<left<right<Q(1,10) and c*right<1):
        raise ArithmeticError("wrong branch")
    # Every summand of the simplified expression for G increases in t.
    z = left if s>0 else right
    p = 2/(1-c*z)+4*(c-1)*z/(1-c*z)**2+(1+z*z)/(1-c*z*z)-c*(1-z)**2
    if p*s<=Q(1,10**10):
        raise ArithmeticError("endpoint sign")
    print("c =", c, "t between",left,right,"G*sign >",Q(1,10**10),"sign",s)

compare(Q('3.7561189505'),1)
compare(Q('3.7561189507'),-1)
