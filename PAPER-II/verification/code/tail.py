"""Uniform real L >= 8 bounds. All non-grid errors are in Appendix B."""
from ordinary import A,Q,I,rt,ball
from math import prod
s=A(1)/32
def gaussian(k):
    return prod(range(1,k,2)) if k%2==0 else 0

def expand(alpha,degree,divide):
    # exact normalized Gaussian integral of Taylor polynomial,
    # excluding powers below 'divide'
    alpha=Q(alpha,2)
    z=0
    for k in range(21,divide-1,-1):
        b=Q(1)
        for j in range(k):
            b*=(alpha-1-Q(k,2)-j)/(j+1)
        z=z*I(0,s)+A(b*gaussian(k+degree))
    return z+ball("0.0001")

def saddle():
    M=expand(6,0,2)-expand(0,0,0)
    D=expand(7,1,3)-expand(1,1,1)
    C=expand(11,1,3)-expand(5,1,1)-2*D
    # Use the leading density for V, R, since A(t)<=t^3/2 on t>=8.
    V=8*expand(8,2,0)
    R=32*(expand(8,2,0)+2*expand(6,2,0)+expand(4,2,0))
    # Errors using the remainder to the density, in |y|<=9.
    e0=e1=e2=A(0)
    for i in range(-900,900):
        y=I(i,i+1)/100
        # p>=1/2, one substitution then a second
        p=1+I(0,s)*y*I(0,A(2).sqrt())
        assert p>0
        p=1+I(0,s)*y/p.sqrt()
        assert p>A(1)/2
        rem=2/(p.lower()**3*(3*p.lower()-1))*(-y*y/2).exp()/rt/100
        e0+=rem
        e1+=abs(y)*p.sqrt()*rem
        e2+=abs(y*(p*p-2))*p.sqrt()*rem
    M+=ball(12*s*s*e0+A("1e-6"))
    D+=ball(12*s*e1+A("1e-6"))
    C+=ball(12*s*e2+A("1e-6"))
    print('central',M,D,C,V,R)
    return M,D,C,V,R
def small():
    X=[A(0)]*5
    J=A(0)
    for i in range(12000):
        w=I(i,i+1)/1000
        p=I(0,s*s)*w*w
        u=w*w*(1-p)
        W=w.upper()
        amp=I((-(W/8)**6/24).exp().lower(),(1+A(63)/100*(W/8)**3+(W/8)**6/2).upper())
        wt=2*amp*(-w*w*(1-p)**2/2).exp()/rt/1000
        for j,mult in enumerate([1,u,u*w**4,u*u,1]):
            X[j]+=mult*wt
        a=1-2*p
        assert a>A(1)/2
        m=4+A(3)/64
        V=9+A(20)/512
        N=V.sqrt()+(160+A(100)/512+8*(A(41)/5+A(3)/8)).sqrt()
        E=(-4*w*w*a*a).exp()
        sec=(1-E)/(4*a.lower()**2)
        J+=wt*(E*(7*a-u*m)-N*(V+u*u*m/512).sqrt()*sec)
    print('small',X,J.lower())
    return [x+I(0,A('0.01')) for x in X],J.lower()-A('0.01')

def check():
    M,D,C,V,R=saddle()
    (x,h,y,v,r),J=small()
    m=2*M+x
    d=2*D-h
    ordinary=8*C-16*m+8*h-4*s**4*y-4*I(0,s*s)*m*d
    print('m, d, V, R, O, small J',m,d,V+v/512**2,R+16*r,ordinary.lower(),J)
    assert m<0 and abs(d)<4
    assert V+v/512**2<9 and R+16*r<160
    assert ordinary>18 and J>-14
if __name__=='__main__':
    check()
