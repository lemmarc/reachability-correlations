"""Exact polynomial comparisons and first 29 coefficients."""
import sympy as s
k=s.Symbol('k')
def pos(r):
    for p in s.fraction(s.cancel(r)):
        assert min(s.Poly(p.subs(k,k+30),k).all_coeffs())>=0
def c(j):return s.Rational(1,24)*(6*j-1)*(6*j-5)/j
def H(k,i):
    return s.prod(c(j)/c(k-j) for j in range(1,i+1))
def U(k):return H(k,1)+H(k,2)+H(k,3)+k*H(k,4)/2
r=(12*k+24)*(6*k-5)*(6*k-1)*(6*k+1)*(6*k+5)/(1728*k*(k-1)*(k+1)*(3*k-1)*(3*k+1))
b=3*k-s.Rational(7,12)
pos(r*b-b.subs(k,k+2))
pos((b-1/k).subs(k,k+2)-r*(b-1/k))
pos((b-1/k)*(1-U(k))-(3*k-1-4/(k+2)))
pos((3*k-1)-b*(1-H(k,1)*(1-U(k-1))))
D=[s.Integer(1)]
C=[s.Integer(0)]
for j in range(2,30):
    d=j-1
    D.append(D[-1]*c(d))
    C.append(D[-1]-sum(i*C[i]*D[d-i] for i in range(1,d))/d)
    h=s.Rational(j,2)
    v=s.simplify(s.sqrt(2*s.pi)*C[d]*24**h*s.gamma(h+1)/(2**(3*h-s.Rational(3,2))*s.gamma(3*h-s.Rational(3,2))))
    assert 3*j-1-s.Rational(4,j+2)<=v.subs(s.pi,s.Rational(314159,100000))
    assert v.subs(s.pi,s.Rational(314160,100000))<=3*j-1
print('Rational comparisons passed')
