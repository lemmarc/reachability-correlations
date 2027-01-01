from flint import arb as R, arb_poly, ctx, fmpq as Q
ctx.prec=96
assert __debug__
N=40
rules=[R.legendre_p_root(N,i,weight=True) for i in range(N)]
def nodes(top):
    for i in range(32):
        a=R(i)/8
        if top<=a:
            break
        end=R(i+1)/8
        assert top>a and (top<=end or top>end)
        b=top if top<=end else end
        for x,w in rules:
            yield (a+b+x*(b-a))/2,w*(b-a)/2

# e_d uses D_d instead of the connected count.
C=[Q(0)]
D=[Q(1)]
f=[1/(2*R.pi()).sqrt(),R(1)/4]
for d in range(1,881):
    D.append(D[-1]*Q((6*d-1)*(6*d-5),24*d))
    C.append(D[-1]-sum((j*C[j]*D[d-j] for j in range(1,d)),Q(0))/d)
    f.append(R(C[-1])/(R(2)**(3*d)).sqrt()/(R(3*d)/2).gamma())
X=arb_poly(f)
s=[f[j]*(R(3*j+1)/2).gamma() for j in range(162)]
Y=arb_poly([v/(R(3*i+2)/2).gamma() for i,v in enumerate(arb_poly(s)**2)])
err=R("0 +/- 1e-12")
data=[]
for r,w in nodes(R(4)):
    t=r*r
    data.append((t,t*t,2*w*X(t*r)*(-t*t*t/24).exp()))

def moments(l):
    m=d=e=S=T=R(0)
    for t,v,w in data:
        a=t/2-l
        q=t*a
        p=q*q-t
        b=w*(-a*q/2).exp()
        m+=b
        d+=b*q
        e+=b*p
        S+=b*v*q
        T+=b*v*p
    return (m+err,d+err,e+err,S+err,T+err)

def loss(lo,hi):
    z=R(0)
    for r,w in nodes((2*hi).sqrt()):
        t=r*r
        a=t/2-lo
        z+=2*r*w*t*(hi-t/2)*(-t*(t*t/24+a*a/2)).exp()*Y(t*r)
    return (z+err)*(hi*(hi-lo)**2).exp()

def cell(i,n,step):
    lo,hi=R(i)/n,R(i+1)/n
    b=loss(lo,hi)
    gap=R(10000)
    for j in range(step):
        a=lo+R(2*j+1)/(2*n*step)
        rad=R(1)/(2*n*step)
        m,d,e,S,T=moments(a)
        r,v,w,h,k=moments(a+R(0,rad))
        delta=S-2*m*d+R(0,rad)*(k-2*(v*v+r*w))
        if hi<=2:
            assert delta-hi*hi*v/2>1
        assert delta-b>R("0.3")
        gap=min(gap,(delta-b).lower())
    return gap

for i in range(400):
    margin=cell(i,128,4)
    if i%50==0 or i==399:
        print(i,margin,flush=True)
a=R(13)/4
m,d,e,S,T=moments(a)
assert S-2*m*d-loss(a,a)<-1
print("400 cells passed, failure bound at 13/4",S-2*m*d-loss(a,a))
