"""Exact finite diagnostics for Section 8. Run with Python -ISB."""
from fractions import Fraction as F
from itertools import product
from math import comb,perm,factorial,isqrt
assert __debug__
for i in range(4):
 x=F(6+i,18)
 ans=[0]*3
 for word in product((-1,0,1),repeat=3):
  R=[{v} for v in range(3)]
  mass=1
  for u,d in enumerate(word):
   mass*=x if d else 1-2*x
   v=(u+1)%3
   if d==1:R[u].add(v)
   if d==-1:R[v].add(u)
  for h in range(3):
   for u in range(3):
    if h in R[u]:R[u]|=R[h]
  for j,ok in enumerate((1 in R[0] and 0 in R[1],2 in R[0],1 in R[0] and 2 in R[1])):
   if ok:ans[j]+=mass
 assert ans==[2*x**3,x+x*x-x**3,x*x+x**3]
 print(x,*ans)
for M in [1024,14,2**100]:
 N=M**3
 dN=(2*N-1).bit_length()
 b=20+7*dN
 L=10+dN+8+b+6
 B=L-6
 d=10**14*B
 print('M b* L* B* threshold',M,b,L,B,51**3*B)
 if N>=51**3*B:
  lo,hi=0,N
  while hi-lo>1:
   mid=(lo+hi)//2
   if mid**3>=4096*N*N*B:hi=mid
   else:lo=mid
  K=hi
  H=min(K,isqrt(1024*K*10**5*B))
  print('K H d pairs precision',K,H,d,d*min(N+1,d),40000*d)
  assert 2+5*dN-32*B< -b-2
  if M==1024:assert K==H
 else:print('orders',2*N-5033+1)
n,K=20,7
x=F(1,n)
y,eta=1-x,(1-2*x)/(1-x)
A=[y**(-comb(k,2))/factorial(k) for k in range(K+1)]
u=[0]
R=[[F(0)]*(K+1) for k in range(K+1)]
a=[0]
for k in range(1,K+1):
 u.append(k*A[k]-sum(A[k-j]*u[j] for j in range(1,k)))
 a.append(F(perm(n,k),n)*y**(n*k-k*(k+1)//2))
 for h in range(1,k+1):
  R[k][h]=A[k-h]-sum(A[i]*eta**(h*i)*R[k-i][h] for i in range(1,k-h+1))
for l in [1,2]:
 rows=range(l,K+1)
 cols=range(l,K)
 t=[k-1 if l==2 else 1 for k in range(K+1)]
 v=[0]*(K+1)
 for k in rows:
  v[k]=t[k]*u[k]-sum(R[k][i]*v[i] for i in range(l,k))
 G=[[sum(R[k][i]*R[k][j]/u[k]**2 for k in rows)+F(i==j,2**40) for j in cols]+[sum(t[k]*R[k][i]/u[k] for k in rows)] for i in cols]
 for i in range(len(G)):
  G[i]=[z/G[i][i] for z in G[i]]
  for j in range(len(G)):
   if i!=j:G[j]=[z-G[j][i]*w for z,w in zip(G[j],G[i])]
 fit=[0]*l+[row[-1] for row in G]+[0]
 print('family',l,'negative entries',[i for i in cols if fit[i]<0])
 for j in range(3):
  e={k:sum(R[k][h]*(v[h]-fit[h])*F(perm(h-l,j),perm(n-l,j)) for h in rows) for k in rows}
  norm=max(abs(e[k])/u[k] for k in rows)
  error=abs(sum(a[k]*e[k] for k in rows)/(n-1)**(l-1))
  if j==0:cap=norm
  assert error<=norm<=cap
  print(j,'row, selected (upward in units 1e-12)',*(-(-z*10**12//1) for z in [norm,error]))
u=2**100
S=[]
for i in range(5):
 q,r=divmod((u+1)**(i+1)-1-sum(comb(i+1,j)*S[j] for j in range(i)),i+1)
 assert not r
 S.append(q)
assert S[4]==u*(u+1)*(2*u+1)*(3*u*u+3*u-1)//30
print('fourth power sum bits',S[4].bit_length())
