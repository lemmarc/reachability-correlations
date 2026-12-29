"""Direct symbolic denominator clearing for the first slope, Appendix B."""
from sympy import symbols,Rational,Poly,cancel,fraction,diff
c,v=symbols('c v')
r=c/(1-c)
a=c**3/(1-c)**5
b=(2-c)*c**3/(1-c)**2
U=a*(1+2*r**3/(90*(1-r**3)))
W=b+(r**5/(1-r**3)+r**4/(1-4*r**3))/90
def L(g):return g-((Rational(1,2)+2*r)*c**2*diff(g,c,2)-3*g)/90
q=L(c*diff(a,c)-a)
p=(1-c/90)*q-(2+c/(90-c))*U-2*r*(1+r)*c**2*diff(U,c,2)/90
m=c*diff(W,c)-2*W-L(b)
for expression,size in [(q/a,4),((p-m)/a-Rational(1,100),24)]:
    val=cancel(expression).subs(c,(Rational(1,6)+Rational(23,100)*v)/(1+v))
    A,B=[Poly(z,v) for z in fraction(cancel(val))]
    if B.nth(0)<0:A,B=-A,-B
    for z in (A,B):
        if z.degree()!=size or min(z.all_coeffs())<=0:raise ArithmeticError(z)
    print('All numerator and denominator coefficients strictly positive at degree',size)
