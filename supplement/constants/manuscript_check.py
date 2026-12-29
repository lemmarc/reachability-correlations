"""Independent fixed-probability arithmetic for the integrated paper, 2026-12-23 UTC."""
from math import comb
from fractions import Fraction as Q
from pathlib import Path
from csv import DictReader


def verify(test, step):
    if not test:
        raise ArithmeticError(step)


def probabilities(N, R, Y):
    # Integer weights R=all, Y=no single prescribed arc, Q0=absent.
    # Ordinary connected weights J, separation weights F and three separate T.
    Q0 = 2*Y-R
    A = [R**comb(i,2) for i in range(N+1)]
    J, F, T = [0], [0], [0]
    # L[j][i] external labels all reaching a fixed j-core, no arcs directed out
    # of that core. Core-internal pairs excluded. Split off the successful set.
    L = {}
    for j in range(1,N+1):
        L[j] = [1]
        for s in range(1,N+1-j):
            total = Y**(j*s)*A[s]
            failed = sum(comb(s,i)*L[j][i]*Q0**(j*(s-i))*A[s-i]*Y**(i*(s-i))
                         for i in range(s))
            L[j].append(total-failed)
    # C[n][j] count with specified-root SCC of size j in a graph with n labels.
    # Choose i external ancestors of the j-core. The rest cannot send to them
    # or the core, with all their internal and remaining arcs unrestricted.
    C = {}
    for n in range(1,N+1):
        C[n] = {}
        for j in range(1,n):
            s = n-j
            others = sum(comb(s,i)*L[j][i]*A[s-i]*Y**((j+i)*(s-i))
                         for i in range(s+1))
            C[n][j] = comb(n-1,j-1)*C[j][j]*others
        C[n][n] = A[n]-sum(C[n].values())
        verify(min(C[n].values()) >= 0, (n,'SCC counts'))
        J.append(A[n]-sum(comb(n-1,k-1)*J[k]*A[n-k]*Y**(k*(n-k)) for k in range(1,n)))
        F.append(sum(comb(n-2,k-1)*J[k]*A[n-k]*Y**(k*(n-k)) for k in range(1,n)))
        T.append(sum(comb(n-3,k-1)*J[k]*F[n-k]*Y**(k*(n-k)) for k in range(1,n-1)))
        if n < 3:
            continue
        G = T[n]
        for k in range(2,n):
            m = n-k
            support = sum(value*Q0**(k*j)*Y**(k*(m-j)) for j,value in C[m].items())
            G += comb(n-3,k-2)*J[k]*support
        yield n, Q(G*A[n]-F[n]**2,A[n]**2), 4*Y*G*A[n]-3*R*F[n]**2


for n,delta,h in probabilities(7,3,2):
    verify(h<0 and (n!=7 or h==-378771955668536904), ('comparison',n))
    print('b_%d(1)'%n, h)
c = Q(45719457440039,562949953421312)
for n,delta,h in probabilities(90,4,3):
    value = 2**(n-1)*delta
    verify(value<0 if n<6 else value==c if n==6 else value>c, ('half',n))
print('half signs and unique scaled minimum checked, n = 3 to 90 inclusive')

z=Q(19,25)
v=sum(comb(28,k-1)*z**((k-3)*(27-k)) for k in range(3,28))/2
verify(v<400,'Pascal base')
verify(900*z**24<2 and 60*z**25<1,'cut and marginal')
verify(12*z**4/30+9*z**31<1,'square')
verify(Q(31,30)**2*z<1,'cut ratios')
w=Q(91,100)
verify(Q(13,25)/z**2<w,'w bound')
verify(Q(13,50)/Q(37,50)**3<1,'w derivative')
verify(w**89 + 10*90**2*z**84 < Q(1,25),'dense value')
verify(90*w**88+30*90**4*z**84<1,'dense slope')
verify(Q(91,90)**4*z<1 and Q(91,90)*w<1,'dense ratios')
verify(10*90**2*Q(3,4)**261*2**89<Q(7,8),'half tail')
verify(Q(91,90)**2*Q(27,32)<1 and c<Q(1,8),'half ratio and gap')
print('dense inequalities and ratios checked')

source=Path(__file__).resolve().parents[1]/'polynomial'/'certificate.tsv'
count=terms=0
with source.open() as stream:
    for n,row in enumerate(DictReader(stream,delimiter='\t'),3):
        verify(int(row['n'])==n,'sequence')
        left = [int(v) for v in row['root_left_billionths'].split(',') if v]
        verify(len(left)==(0 if n<5 else 1 if n<27 else 3),'root totals')
        count+=len(left)
        if n>=8:
            verify(int(row['H_positive'])==n*(n-1)+2,'comparison coverage')
            terms+=int(row['H_positive'])
        if n>=5:
            verify(3*n*left[0]>10**9,'first lower threshold')
        if n>=27:
            verify((left[0]+1)*50*n<23*10**9 and 3*n*left[1]>2*10**9,'first and second')
            verify(left[2]+1<480000000 if n<=30 else left[2]>480000000,'dense threshold')
verify(n==90 and count==214 and terms==243024,'finite totals')
print('certificate range, 214 brackets and 243024 coefficient counts cross-checked')

# Extra exclusion from c = 8 to 16. Elementary upper bounds on exp(-s).
from math import factorial
def ex(s,terms=24):
    verify(s>0,'domain')
    return 1/sum(s**i/factorial(i) for i in range(terms+1))
def q(s):
    return Q(str(s))
verify(1/ex(Q(1),14) > q('2.718') and 1/ex(Q(1),14)+Q(2,factorial(15)) < q('2.719'),'e')
ep=q('2.719')
verify(1/ex(q('.694'))>2,'log 2')
verify(q('.694')-8*Q(5,36)+Q(16,90)<-q('.23'),'cut exponent')
verify(2*90*ex(90*q('.23')) < q('.008'),'cut cost')
verify(ex(Q(8*89,90))/(1-8*ep*ex(q('6.56')))<q('.0005'),'small root')
verify(1/(1-8*ep*ex(q('6.48')))**2-1<q('.08'),'small pair')
for j,bound in [(2,q('.066')),(4,q('.31'))]:
    expcoef=q('.82')-(j-1)*(Q(1,90)+Q(1,12))
    verify(8*ep*ex(8*expcoef)<bound,(j,'ratio'))
    a=comb(j,2)
    k=Q(50,41)
    penalty=k**a*a/q('2.718')*((1-bound)**(-j-2)-(1-bound)**(-j))
    if j==4:
        penalty+=a*k**(a+1)
    verify(penalty<(q('.08') if j==2 else 1000),(j,'label'))
verify(-1+q('.08')+1000*q('.0005')**2+q('2.16')+q('.001')<q('1.25'),'W')
verify(Q(20,3)-q('1.25')/(1-q('.0005'))**2>q('5.3'),'large penalty')
verify(2*(ex(Q(20,3)-q('.18'))/(1-8*ep*ex(q('3.2')))+(2*ex(q('1.25')))**75)+ex(Q(20,3))<q('.04'),'small multiplier')
verify(q('.24')+q('.003')+q('.04')*q('1.08')/q('.82')**2+24*q('.0005')<q('.34'),'extra penalty')
for i in range(18):
    a,b=Q(i,100),Q(i+1,100)
    for x in (a,b):
        if x:
            verify(q('.999')*(1-ex(q('5.3')*x/(1-a)**2,12))>3*x/(1-x)+q('.34')*x,(a,x,'chord'))
print('extra exclusion arithmetic and 18 endpoint chords checked')

# Remaining finite location and extra dense-displacement bracket tests.
def a(n):
    return Q(3,8)*Q(8,9)**(n-1)
prev = None
with source.open() as stream:
    for row in DictReader(stream,delimiter='\t'):
        n=int(row['n'])
        if n<27:
            continue
        first, second, last = map(int,row['root_left_billionths'].split(','))
        verify(n*(second+1)<16*10**9, ('second cap',n))
        if n<90:
            lower=(Q(1,2)-Q(last+1,10**9))/a(n)
            upper=(Q(1,2)-Q(last,10**9))/a(n)
            verify(lower>1 and (not prev or prev>upper),('ratio',n))
            prev=lower
verify(prev>1+Q(71,100)*90*a(90),'89 to 90')
verify(Q(71,65)*Q(91,90)*Q(8,9)<1,'successive displacement bands')
print('finite second cap and dense displacement arithmetic through seam at 90 checked')
verify(300*a(300)<Q(1,10**10),'dense asymptotic base')
verify(10*300*Q(75002,10**5)**294/a(300)**2<q('.016'),'dense asymptotic loss')
verify(Q(301,300)*Q(75002,10**5)*Q(9,8)**2<1,'dense asymptotic ratios')
verify(2*(Q(2,3)-q('.65'))>q('.016')+Q(20,10**10),'dense endpoint margin')
verify(2*(q('.71')-Q(2,3))>q('.016')+Q(20,10**10),'dense opposite endpoint margin')
print('dense displacement tail base and margins checked')
