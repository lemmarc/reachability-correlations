"""Exact integer and rational certificate for the supercritical profile."""
from fractions import Fraction as Q
from math import perm, factorial

if not __debug__:
    raise ValueError("enable assertions")


class Poly(dict):
    # Sparse integer polynomials in z and X.
    def __init__(self, v):
        if isinstance(v, int):
            v = {(0, 0): v}
        super().__init__((k, a) for k, a in v.items() if a)

    def __add__(self, b):
        d = dict(self)
        for k, u in Poly(b).items():
            d[k] = d.get(k, 0) + u
        return Poly(d)

    __radd__ = __add__

    def __mul__(self, b):
        d = {}
        for (i, j), v in self.items():
            for (a, h), w in Poly(b).items():
                k = (i+a, j+h)
                d[k] = d.get(k, 0) + v*w
        return Poly(d)

    __rmul__ = __mul__

    def __sub__(self, b):
        return self + (-1)*b

    def deriv(self):
        d = Poly(0)
        for (i, j), a in self.items():
            d += Poly({(i, j): j*a})
            if i:
                d += Poly({(i-1, j): i*a})
        return d


z, X = Poly({(1, 0): 1}), Poly({(0, 1): 1})
A, B = X-1-z, X*X-X-z
P = z*(X-1)*(X-1)*(2*X*A*B+4*(z*X-X+1)*B+(X*X+1)*A*A-z*A*A*B)
nums = [P]
for j in range(2):
    C = (4+j)*A*B+(2+2*j)*(X-1)*B+(1+j)*A*(2*X*X-X-1)
    P = (X-1)*(X-1)*(A*B*P.deriv()-C*P)
    nums.append(P)


def variation(P, M=2000):
    d = max(i for i,k in P)
    b = max(k for i,k in P)
    C = sum(abs(w) for (i,k),w in P.items() if k < b)
    assert b >= 2 and d < M
    # Lower frequencies contribute at most C n^d (b-1)^n.
    assert C * M**d * (b-1)**M < b**M
    assert (M+1)**d * (b-1) < M**d*b
    top = {i:w for (i,k),w in P.items() if k == b}
    assert max(top) == 2
    sigma = 1 if top[2] > 0 else -1

    def lead(n):
        return sigma*sum(w*Q(perm(n,i),b**i) for i,w in top.items())

    assert lead(M+1) > lead(M) > 1 and sigma*top[2] > 0
    signs = []
    prev = None
    for n in range(M):
        a = sum(w*perm(n,i)*k**(n-i) for (i,k),w in P.items() if i<=n)
        if a and (a > 0) != prev:
            signs.append((n, '+' if a > 0 else '-'))
            prev = a > 0
    assert prev == (sigma > 0)
    print('b,d,C,leading row', b,d,C, sorted(top.items()), 'sign starts', signs)
    return len(signs)-1


def exp_range(a):
    assert 0 < a < 6
    # Through order 140. Successive tail ratios below 1/2.
    s = sum(a**j / factorial(j) for j in range(141))
    return s, s+2*a**141/factorial(141)


def enclosure(j, l, h):
    # Positive z and X. Round X outwards to simplify denominators.
    D = 10**60
    u = Q((D*exp_range(l)[0])//1, D)
    v = Q(-((-D*exp_range(h)[1])//1), D)
    def den(x,a):
        assert x-1-a>0 and x*x-x-a>0
        return x**(4+j)*(x-1-a)**(2+2*j)*(x*x-x-a)**(1+j)
    dlo, dhi = den(u,h), den(v,l)
    lo=hi=0
    for (i,k),w in nums[j].items():
        terms = (w*l**i*u**k, w*h**i*v**k)
        lo += min(terms)
        hi += max(terms)
    w = (lo/dlo,lo/dhi,hi/dlo,hi/dhi)
    return min(w),max(w)


def bounds(a,b):
    U=10**14
    l,h=(U*a)//1,-((-U*b)//1)
    assert 0 < h-l <= 2
    return (l,h)


starts = [
    (1, '0.37023210803999901498682055791780', +1),
    (2, '0.71209412475600875175538042047511', -1),
    (0, '3.65940726443035298873682492847942', +1),
    (1, '4.19651530110926471636033083021751', -1),
    (2, '4.72525520333801457593889735792194', +1)]
for j,P in enumerate(nums):
    assert variation(P)==sum(e==j for e,a,s in starts)
last = Q(0)
for j,a,s in starts:
    l=Q(a)
    h=l+Q(1,10**32)
    assert last<l<h
    last=h
    assert all(s*x>0 for x in enclosure(j,l,l))
    assert all(s*x<0 for x in enclosure(j,h,h))
    u,v=exp_range(l)[1],exp_range(h)[0]
    print('root of derivative',j,'c and F,F1,F2 in 1e-14',
          bounds(l*u/(u-1),h*v/(v-1)),
          *(bounds(*enclosure(i,l,h)) for i in range(3)))
print('PASS')

