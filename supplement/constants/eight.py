"""Independent rational replay of effective exclusion, 2026-12-23 UTC."""
from fractions import Fraction as Q
from math import comb, factorial
from csv import DictReader
from pathlib import Path


def check(title,left,right):
    if not left < right:
        raise ArithmeticError((title,left,right))
    print(title,'positive margin times 10^12 rounded down:', (right-left)*10**12//1)


def exp_minus(v, degree=40):
    # Reciprocal of positive Taylor partial sum, an upper bound.
    return 1 / sum(v**j/factorial(j) for j in range(degree+1))


n,C=90,8
y=Q('.82')
t=Q('.0005')
lo,hi=Q('2.718'),Q('2.719')
e0=sum(Q(1,factorial(j)) for j in range(10))
check('lower e',lo,e0)
check('upper e',e0+Q(11,10*factorial(10)),hi)
check('log 2',2*exp_minus(Q('.7')),1)
check('x upper', Q(16,n),1-y)
check('cut exponent',Q('.7')+Q(16,n)-Q(5,36)*C,-Q('.23'))
check('cut loss',2*n*exp_minus(Q('.23')*n),Q('.001')*C)
check('root exponent',Q('.82'), Q(5,6)-Q(1,n))
check('pair exponent',Q('.81'), Q(5,6)-Q(2,n))
ratio_t=hi*C*exp_minus(Q('.82')*C)
ratio_d=hi*C*exp_minus(Q('.81')*C)
check('root and pair geometric ratios', max(ratio_t,ratio_d),1)
check('root estimate',exp_minus(C*Q(n-1,n))/(1-ratio_t), t)
check('pair estimate',(1-ratio_d)**(-2)-1,Q('.08'))

for j,R in [(2,Q('.066')),(4,Q('.31'))]:
    a=comb(j,2)
    rate=Q('.82')-(j-1)*(Q(1,n)+Q(1,12))
    check('rate decreases for j='+str(j),1,C*rate)
    check('R'+str(j),hi*C*exp_minus(C*rate),R)
    extra=a*y**(-a)*((1-R)**(-j-2)-(1-R)**(-j))/lo
    if j==4:
        extra+=6*y**(-7)
    check('F'+str(j)+' excess',extra,Q('.08') if j==2 else 1000)
check('large-pair surplus',-1+6*t+Q('.08')+1000*t*t+Q('2.16'),Q('1.25'))
check('large-pair absorption',Q('5.3'),Q(5,6)*C-Q('1.25')/(1-t)**2)
check('half-component exponent',Q('.4'),Q(5,12)-Q(1,n))
ratio_small=hi*C*exp_minus(Q('3.2'))
check('small-pair half-tree ratio',ratio_small,1)
small=exp_minus(Q(20,3))+2*(
    exp_minus(Q(20,3)-Q('.18'))/(1-ratio_small)
    +exp_minus((Q('1.25')-Q('.7'))*75))
check('small-pair multiplier',small,Q('.04'))
check('f lower',1/y+Q('.08')+Q('2.16')/y**2,6)
check('f positivity',t*(1+6*(1-y)),2)
check('Delta loss',Q('.24')+Q('.003')+Q('.04')*Q('1.08')/y**2+24*t,Q('.34'))
check('pre-chord factor',Q('.999'),(1-t)**2)
margins=[]
for i in range(18):
    a=Q(i,100)
    for k in (i,i+1):
        x=Q(k,100)
        v=Q('5.3')*x/(1-a)**2
        required=3*x/(1-x)+Q('.34')*x
        gap=Q('.999')*(1-exp_minus(v,12))-required
        if k==0:
            if gap!=0:
                raise ArithmeticError('zero')
        elif gap<=0:
            raise ArithmeticError((i,k,'chord'))
        else:
            margins.append((gap,i,k))
gap,i,k=min(margins)
print('18 chord intervals, equality at 0, positive endpoints',len(margins))
check('least chord at interval %d and x=%d/100'%(i,k),0,gap)
table=Path(__file__).resolve().parents[1]/'polynomial'/'certificate.tsv'
rows=list(DictReader(table.read_text().splitlines(),delimiter='\t'))
bounds=[]
for n,row in zip(range(27,90),rows[24:87],strict=True):
    a,b,d=map(int,row['root_left_billionths'].split(','))
    if (int(row['n'])!=n or int(row['D_bound'])!=3 or
            not 0<a<a+1<b<b+1<d<d+1<10**9):
        raise ArithmeticError(('brackets',n))
    bounds.append((Q((b+1)*n,10**9),n))
upper,n=max(bounds)
print('Second root, all',len(bounds),'brackets from n=27 through 89')
print('largest np upper endpoint',upper,'at n=',n)
check('all finite upper endpoints',upper,16)
