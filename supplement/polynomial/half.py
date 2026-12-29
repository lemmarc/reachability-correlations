"""Principal replay of half-density minimum via marked EGF, UTC 2026-12-23."""
from weights import rows, numerators, require
from flint import fmpq as Q
import sys
limit=int(sys.argv[1])
require(limit>=90,"coverage")
C=Q(45719457440039,562949953421312)
for n,f,g in rows(limit):
    d,_=numerators(n,f,g)
    h=d(Q(1,2))*Q(2**(n-1),2**(n*(n-1)))
    require(h<0 if n<6 else h==C if n==6 else h>C,n)
    print(n,'negative' if n<6 else 'equality' if n==6 else 'strict')
require(10*90**2*Q(3,4)**261*2**89<Q(7,8),"tail")
require(Q(91,90)**2*Q(27,32)<1,"ratios")
