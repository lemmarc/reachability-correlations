from flint import arb as R, ctx, fmpq as Q
ctx.prec = 80
assert __debug__
N=40
g=[R.legendre_p_root(N,i,weight=True) for i in reversed(range(N))]
edges=[Q(i,4) for i in range(5)]
while edges[-1]<24:
    edges.append(min(Q(24),edges[-1]*Q(5,4)))
nodes=[]
for a,b in zip(edges,edges[1:]):
    for x,w in g:
        r=(R(a+b)+x*(b-a))/2
        nodes.append((r,r*r,w*(b-a)/2))

# Truncated f through degrees 2j+2 and 2j+3, j=0,...,79
D=[Q(1)]
C=[Q(0)]
coef=[1/(2*R.pi()).sqrt(),R(1)/4]
for i in range(1,161):
    D.append(D[-1]*Q((6*i-1)*(6*i-3)*(6*i-5),72*i*(2*i-1)))
    C.append(D[-1]-sum((j*C[j]*D[i-j] for j in range(1,i)),Q(0))/i)
    coef.append(R(C[i])/(R(2)**(3*i)).sqrt()/(R(3*i)/2).gamma())

def f(z):
    s=R(0)
    for c in reversed(coef):
        s=c+z*s
    return s

def check(i,n):
    a,A=R(i)/n,R(i+1)/n
    b,B=R(n-i-1)/n,R(n-i)/n
    b3,B3=b*b*b,B*B*B
    rows=[]
    ans=R(0)
    for r,t,w in nodes:
        z,Z=b3*t*r,B3*t*r
        # The small upper remainder below is used only at Z <= 18
        lo=2*w*f(z)*(-(A*A*t+A*B3*t*t+Z*Z/3)/2).exp()
        ans+=lo*t*t*t*(a+b3*t/2)
        ue=-(a*a*t+a*b3*t*t+z*z/3)/2
        if Z<=18:
            hi=2*w*(f(Z)+R('1e-4'))*ue.exp()
        else:
            hi=2*w*(1+Z)**3*(ue+Z*Z/16).exp()
        if hi<R('1e-32'):
            continue
        t2=t*t
        rows.append((t,t2,lo,hi))
        add=sub=R(0)
        for u,u2,l,h in rows:
            v=t*u
            H=t+u
            m=a+b3*H/2
            M=A+B3*H/2
            L=b3*v*m
            F=(-L).exp()
            J=(1-F)/L if i<n-1 else R(1)
            sign=1 if t is u else 2
            add+=sign*l*v*2*(-B3*v*M).exp()
            sub+=sign*h*v*M*((A*H+B3*(t2+u2)/2)*J+H*(A+5*B3*H/4)*F)
        ans+=lo*add-hi*sub
    return ans,len(rows)

# Replay loop
for i in range(300):
    ans,retained=check(i,300)
    assert ans>R("0.4"),(i,ans)
    if i%30==0:
        print(i,ans,retained,flush=True)
print("300 intervals checked")
