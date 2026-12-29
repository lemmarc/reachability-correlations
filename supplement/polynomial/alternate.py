"""Alternate exact replay using outer terminal decompositions, 2026-12-23 UTC.

Run with an explicit certificate endpoint N. No imports from generator.
"""
from flint import fmpz_poly as Z, fmpq
from math import comb
from hashlib import sha256
from pathlib import Path
import sys

def check(truth, message):
    if not truth:
        raise ValueError(message)

def pairs(N):
    # Weight t for an arc, 1 for absence. T_n = K^m, Y is a one-way cut.
    K,Y = Z([1,2]), Z([1,1])
    T,B,C = [Z([1])], [Z([1])], [Z([1])]
    J,F,L,U = {},{},{},{}
    for n in range(1,N+1):
        T.append(K**comb(n,2))
        y=[Y**(i*(n-i)) for i in range(n//2+1)]
        y += y[:(n+1)//2][::-1]
        # Unrestricted square and reciprocal in the cut-weighted product.
        C.append(sum(comb(n,i)*T[i]*T[n-i]*y[i] for i in range(n+1)))
        B.append(-sum(comb(n,i)*B[i]*T[n-i]*y[i] for i in range(n)))
        J[n], F[n] = T[n], Z()
        for i in range(1,n):
            a = J[i]*T[n-i]*y[i]
            J[n] -= comb(n-1,i-1)*a
            F[n] += comb(n-2,i-1)*a
        if n<2:
            continue
        L[n] = J[n] + sum(comb(n-2,i-2)*B[n-i]*(J[i]*y[i]-L[i])
                          for i in range(2,n))
        if n<3:
            continue
        U[n] = -sum(comb(n-3,i-2)*L[i]*B[n-i] for i in range(2,n))
        miss = sum(comb(n-3,i-1)*J[i]*F[n-i]*y[i] for i in range(1,n-1))
        hit = sum(comb(n-3,i-3)*U[i]*C[n-i]*y[i] for i in range(3,n+1))
        d = T[n]*(miss+hit)-F[n]**2
        h = 4*Y*d + (Z([1,-2]))*F[n]**2
        yield n,d,h

def sign_changes(p):
    nz = [c<0 for c in p if c]
    return sum(u!=v for u,v in zip(nz,nz[1:]))

def match(p, limit, digest):
    check(p.degree()<=limit,'degree')
    s = sha256()
    for k in range(limit+1):
        s.update((format(int(p[k]),'x')+'\n').encode())
    check(s.hexdigest()==digest,'vector disagrees')

def main(N):
    records = Path(__file__).with_name('certificate.tsv').read_text('ascii').splitlines()
    check(len(records)>=N-1 and N>=3,'input')
    roots=terms=0
    print('n roots positive_H_coefficients_checked',flush=True)
    for n,d,h in pairs(N):
        a,deg,_,b,_,intervals,dd,hh = records[n-2].split('\t')
        m2=n*(n-1)
        check(n==int(a) and d.degree()==int(deg),'size')
        match(d,m2,dd)
        match(h,m2+1,hh)
        check(d[3]==-1 and d.truncate(3)==0,'initial')
        check(d.degree()==m2-int(n==4) and (d.leading_coefficient()>0)==(n>4),'final')
        if n>=8:
            check(h.degree()==m2+1 and all(c>0 for c in h),'H')
            terms += len(h)
        else:
            check(h(1)<0,'boundary')
        count=sign_changes(d)
        if n==26:
            q=Z([1,1])
            check(d(1)!=0 and count==3,'split')
            count=sign_changes(d(q))+sign_changes(Z(d.coeffs()[::-1])(q))
        left = list(map(int,intervals.split(','))) if intervals else []
        check(len(left)==count==int(b)==(0 if n<=4 else 1 if n<=26 else 3),'variation')
        if n>=27:
            check(d(fmpq(1,n-2))>0 and d(fmpq(1,3))<0 and d(fmpq(1,2))>0,'probes')
        prev=0
        for low in left:
            check(prev<low and low+1<10**9,'interval')
            prev=low+1
            x,y = [fmpq(i,2000000000-2*i) for i in (low,low+1)]
            check(d(x)*d(y)<0,'change')
            roots+=1
        print(n,count,len(h) if n>=8 else 0,flush=True)
    print('Verified through',N,'with',roots,'simple roots and',terms,'positive H coefficients.')

if __name__=='__main__':
    main(int(sys.argv[1]))
