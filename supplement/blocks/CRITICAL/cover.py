"""Adaptive cover for central.py; absolute size and c/100000 cells."""
from runpy import run_path
from pathlib import Path
from fractions import Fraction as F
import sys
score=run_path(str(Path(__file__).with_name('central.py')))['score']
cuts=[(1001,220),(1300,190),(1700,160),(2300,135),(3200,115),(5000,90),
      (8000,75),(12000,60),(20000,50),(35000,40),(60000,32),(100000,27),
      (200000,22),(400000,18),(800000,15),(1500000,12),(3000000,10),(6000000,8),
      (10000000,0)]
Q=100000
def cells(N,V,A,B):
    val=score(N,V,F(A,Q),F(B,Q))
    if val>0:
        print(N,V,A,B,val,flush=True)
        return
    if V==N and B==A+1:
        raise ArithmeticError((N,V,A,B,val))
    spread=max(abs(B-Q),abs(A-Q),1000)
    if A+1==B or (N<V and (V-N)*spread>4*N*(B-A)):
        j=(N+V)//2
        cells(N,j,A,B)
        cells(j+1,V,A,B)
    else:
        h=(A+B)//2
        cells(N,V,A,h)
        cells(N,V,h,B)

def block(index):
    if index<0:
        lo,hi=501,1000
        A,B=85000,122000
    else:
        lo,a=cuts[index]
        hi=cuts[index+1][0]-1
        left=1
        while left**3*lo<100*Q**3:
            left+=1
        A,B=max(80000,Q-left),Q+a*100
    cells(lo,hi,A,Q)
    cells(lo,hi,Q,B)

if __name__=='__main__':
    for i in range(int(sys.argv[1]),int(sys.argv[2])):
        block(i)
