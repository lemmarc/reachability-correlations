"""Recompute arithmetic before checking domain joins."""
from pathlib import Path
from fractions import Fraction as Q
from subprocess import run,PIPE
from math import factorial,ceil
from collections import defaultdict
import re,sys,os,csv,io,resource,time

root=Path(__file__).resolve().parent
def need(ok,key):
    if not ok:raise ValueError(key)
def read(name):return (root/name).read_text(encoding='ascii')
def execute(cmd,plain=False,table=None):
    python=sys.executable if plain else os.environ.get('BALL',sys.executable)
    t=time.monotonic()
    p=run([python,'-E','-s','-B',*cmd.split()],cwd=root,stdout=PIPE,check=True,text=True)
    need(p.stdout.strip(), "silent child "+cmd)
    if table:need(read(table)==p.stdout,'regeneration '+table)
    print(cmd,'OK',round(time.monotonic()-t,2),'s, child peak so far',resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,flush=True)
    return p.stdout.splitlines()

def balls(text,count):
    # Diagnostic only. Arb checks the inequalities before printing.
    pieces=re.findall(r'\[([^\[\]]+)\]',text)
    need(len(pieces)==count and text==' '.join('['+z+']' for z in pieces),'ball fields')
    for z in pieces:
        center,radius=map(Q,z.split(' +/- '))
        need(radius>=0,'radius')
        yield center-radius,center+radius

def dense(lines):
    for n,line in zip(range(90,301),lines,strict=True):
        k,tail=line.split(' ',1)
        pos,neg=balls(tail,2)
        need(int(k)==n and pos[0]>0 and neg[1]<0,'dense signs')

def finite(poly,grid):
    lines=grid.splitlines()
    need(lines[0]=='n left right decreasing_from decreasing_to groups sample_sha256'
         and lines[-1]=='PASS 910 orders 3132 nodes 783551 samples 48844 groups','grid scope')
    rows=list(csv.DictReader(io.StringIO(poly),delimiter='\t'))
    need(len(rows)==88,'length')
    prior=None
    for n,r in enumerate(rows,3):
        k=0 if n<5 else 1 if n<27 else 3
        need(int(r['n'])==n and int(r['D_bound'])==k and int(r['D_degree'])==n*(n-1)-(n==4),'finite')
        a=[int(i) for i in r['root_left_billionths'].split(',') if i]
        D=10**9
        need(len(a)==k and all(0<l<l+1<h for l,h in zip(a,a[1:]+[D])),'brackets')
        if n>=8:need(int(r['H_positive'])==n*(n-1)+2,'comparison')
        if n>=27:
            l,m,h=a
            need(3*n*l>D and 50*n*(l+1)<23*D and 3*n*m>2*D and n*(m+1)<16*D and 2*(h+1)<D,'root rank')
            need((h+1)*25<12*D if n<31 else h*25>12*D,'upper threshold')
            scale=Q(3,8)*Q(8,9)**(n-1)
            if n<90:
                upper=Q(D//2-h,D)/scale
                if prior:need(upper<prior,'ratio')
                prior=upper-1/(D*scale)
            else:need(1+Q(71,100)*n*scale<prior,'dense join')
    def angle(j):
        x=Q(j,8*N)
        low=sum((-1)**h*x**(2*h+1)/factorial(2*h+1) for h in range(10))
        return low**2,(low+x**21/factorial(21))**2
    count=samples=0
    for n,row in zip(range(91,1001),grid.splitlines()[1:-1],strict=True):
        N=300 if n<=300 else 500 if n<=500 else 1000
        *fields,digest=row.split()
        need(re.fullmatch('[0-9a-f]{64}',digest),'digest format')
        i,l,r,a,b,g=map(int,fields)
        need(i==n and 31<l<a<b<r<8*N-31 and b-a==15 and (a-l)%15==0 and g==ceil(Q(r-l,15)),'grid')
        need(angle(l)[1]<Q(2,3*n)<angle(l+1)[0] and angle(r-1)[1]<Q(16,n)<angle(r)[0],'angle')
        count+=g
        samples+=r-l+63
    need((count,samples)==(48844,783551),'group count')
    need(Q(16,91)<Q(12,25) and 16<Q(6*91,25),'exclusions')
    print('All finite order joins, including refined dense interval at 90')

def tile(rect):
    goals={'above':(Q('3.5'),Q('3.5'),1),'down':(Q('3.5'),Q('3.9'),183),'below':(Q('3.9'),Q(8),79)}
    data=defaultdict(list)
    for row in rect.splitlines():
        name,a,b,l,h,d,v=row.split()
        a,b=Q(a),Q(b)
        l,h,d,v=map(int,(l,h,d,v))
        need(name in goals and v>0 and d>0 and 0<=l<h and h*1001<=d,'middle')
        start,end,_=goals[name]
        need(start<=a<=b<=end and ((a==b)==(name=='above')),'band')
        data[name].append((a,b,Q(l,d),Q(h,d)))
    for key,(a,b,k) in goals.items():
        z=data[key]
        need(len(z)==k,'count')
        cuts=sorted({a,b}|{x for r in z for x in r[:2]})
        for i,j in list(zip(cuts,cuts[1:])) or [(a,b)]:
            reach=0
            for l,h in sorted((l,h) for x,y,l,h in z if x<=i and y>=j):
                need(l==reach,'reciprocal seam')
                reach=h
            need(reach==Q(1,1001),'unbounded orders')
    print('263 closed rectangles through reciprocal order zero')

def cover(low,central,clocks,scaled,high,wald):
    boxes=[]
    for line,(a,b,c,d,g) in zip(low,[(501,1000,75,85,115),(1001,2000,100,88,125),(2001,10000,125,90,131),(10001,100000,160,90,135)],strict=True):
        s=line.split()
        need([int(s[i]) for i in (1,2,6,8)]==[a,b,c,3*d-100] and Q(s[4])==Q(d,100) and int(s[-3])>g*10**6,'low')
        if a>501:boxes.append((a,b,Q(1,3),Q(d,100)))
    boxes.extend([(100001,None,Q(1,3),Q('.90')),(10**7,None,Q('.75'),Q('1.55'))])
    need((len(central),len(clocks),len(scaled))==(602,67,24),'central counts')
    for row in central:
        n,m,a,b,v=map(int,row.split())
        need(1001<=n<=m<10**7 and 80000<=a<b<=122000 and v>=147,'central')
        boxes.append((n,m,Q(a,100000),Q(b,100000)))
    for lines,unit,offset,g in [(clocks[1:],1000,0,813184),(scaled,10000,1,155543203)]:
        for row in lines:
            n,a,b,v=map(int,row.split())
            need(n>=1001 and 1<offset+Q(a,unit)<offset+Q(b,unit)<=Q('1.55') and v>=g,'clock')
            boxes.append((n,None,offset+Q(a,unit),offset+Q(b,unit)))
    need(high[-1].split()[:4]==['coverage','failures','0','[]'] and wald[-1]=='coverage True','sign stages')
    head={1001:'1.88',1501:'1.77',2001:'1.70',3001:'1.64',5001:'1.60',7001:'1.55',15001:'1.50'}
    upper=[]
    for row in high[:-1]:
        t=row.split()
        n=int(t[1])
        a,b,step=map(Q,(t[2],t[3],t[6]))
        need(n in head and int(t[11])==int(t[7])*(b-a)/step>0,'high boxes')
        need(a<b and step>0 and int(t[7])>0 and t[0]=='row' and t[10]=='boxes','high format')
        (bound,)=balls(row.split(' low ')[1].split(' at ')[0],1)
        need(bound[0]>0,'high margin')
        upper.append((n,None,a,b))
    for n,start in head.items():
        reach=Q(start)
        for a,b in sorted((a,b) for m,_,a,b in upper if m<=n):
            need(a==reach,'high gap or overlap')
            reach=b
        need(reach==Q('3.55'),'high seam')
    boxes.extend(upper)
    want={(n,m,a,b,j) for n,m in [(1001,1250),(1251,2000),(2001,7000)] for a,b,j in [(1550,1600,3),(1600,1720,2),(1720,1880,2)]}
    for row in wald[:-1]:
        n,m,a,b,j,s,k,c,d,r,t,x,y,g,f=map(int,row.split()[:15])
        key=n,m,a,b,j
        need(key in want and (s,k,c,d,r)==(80,125,49,300,(b-a)*j) and t>0 and g>12000000 and f==0,'stopped moments')
        want.remove(key)
        boxes.append((n,m,Q(a,1000),Q(b,1000)))
    need(not want and Q(49,1001)<Q('.049'),'pair')
    cuts={a for a,_,_,_ in boxes}|{b+1 for _,b,_,_ in boxes if b}
    need(min(cuts)==1001 and max(cuts)==10**7,'order endpoints')
    fills=0
    for n in sorted(cuts):
        reach=Q(1,3)
        for l,r in sorted((l,r) for a,b,l,r in boxes if a<=n and (b is None or n<=b)):
            if reach<l:
                need(Q(3,4)<=reach<l<1 and n*(1-l)**3>=100,'projection')
                fills+=1
            reach=max(reach,r)
        need(reach==Q('3.55'),'positive cover')
    print(len(cuts),'order ranges including the infinite tail,',fills,'projection fills')

def blocks():
    low=execute('blocks/LOW/low.py 0 1 2 3',True)
    c='blocks/CRITICAL/'
    rows=[execute(c+cmd,plain,c+table+'.tsv') for cmd,plain,table in [
        ('cover.py 0 18',False,'central'),('clocks.py 1001 1220 1550 5',True,'clocks1001'),('scaled.py',True,'scaled')]]
    for n,m in [(1001,1500),(1501,3000),(3001,7000)]:
        pair=execute(f'blocks/PAIR/certificate.py {n} {m}')
        for i,line in zip(range(155,188),pair,strict=True):
            j,tail=line.split(' ',1)
            a,b,*_=balls(tail,5)
            need(i==int(j) and a[1]<7 and b[1]<3,'pair bands')
    cover(low,*rows,execute('blocks/HIGH/cover.py verify'),execute('blocks/HIGH/cert.py verify'))
    report=execute('blocks/tail.py',True)
    need(len(report)==14 and report[-1]=='PASS. Uniform n times value tail < 10^-10 and derivative tail < 10^-8.','Taylor tail')
    scale=10**32
    need(report[0]=='Integer upper numerators at scale '+str(scale),'Taylor scale')
    for i,line in enumerate(report[1:-1],1):
        j,v=map(int,line.split())
        need(j==i and 0<v<scale//10**10,'Taylor bound')
    execute('blocks/middle.py cert',True,'blocks/middle.tsv')
    tile(read('blocks/middle.tsv'))

if __name__=='__main__':
    need(__debug__,'assertions required')
    mode=sys.argv[1:] or ['finite','grid','blocks']
    for part in mode:
        if part=='finite':
            need(execute('polynomial/certificate.py 90')==['Matched every row, 3 through 90'],'polynomial completion')
            expected=[str(n)+' '+('negative' if n<6 else 'equality' if n==6 else 'strict') for n in range(3,91)]
            need(execute('polynomial/half.py 90')==expected,'half classifications')
            dense(execute('dense/bracket.py 90 300'))
            names='constants optimized extension subcritical-check manuscript_check super-check slope-check symbolic comparison_replay effective-check eight'
            for f,count in zip(names.split(),(51,48,54,8,11,3,4,2,19,32,31),strict=True):
                need(len(execute('constants/'+f+'.py',True))==count,'scalar output '+f)
        elif part=='grid':execute('grid/verify.py',False,'grid/certificate.txt')
        elif part=='blocks':blocks()
        elif part=='joins':
            tile(read('blocks/middle.tsv'))
        else:raise ValueError(part)
    finite(read('polynomial/certificate.tsv'),read('grid/certificate.txt'))
    print('Passed',*mode)

