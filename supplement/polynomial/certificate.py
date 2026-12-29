"""2026-12-23 UTC. Exact certificates of real sign, root count and multiplicity."""
import sys
from hashlib import sha256
from pathlib import Path
from flint import fmpq, arb, arb_poly, ctx
from weights import Poly, require, rows, numerators

def digest(v):
    return sha256(''.join('%x\n' % int(z) for z in v).encode('ascii')).hexdigest()

def blocks(v):
    """First index of each nonzero sign block, starting at index zero."""
    b = []
    for i,z in enumerate(v):
        if z and (not b or (v[b[-1]]>0)!=(z>0)):
            b.append(i)
    return b

def text(values):
    return ','.join(map(str,values))

def exact(d, j, L):
    if j == L:
        return d.leading_coefficient()
    return d(fmpq(j,2*(L-j)))

def isolate(d,n):
    # The preliminary search is immaterial. Only rational endpoint tests certify.
    L = 10**9
    boundaries = [0,L] if n<27 else [0,2*L//n,2*L//5,L//2]
    ctx.prec = 224
    rough = arb_poly([arb(c) for c in d])
    lefts = []
    for i,(a,b) in enumerate(zip(boundaries,boundaries[1:])):
        s = -1 if i%2 == 0 else 1
        while b-a>1:
            j = (a+b)//2
            t = arb(j)/(2*(L-j))
            y = s * rough(t)
            if y>0:
                a=j
            elif y<0:
                b=j
            elif s*exact(d,j,L)>0:
                a=j
            else:
                b=j
        require(0<a and b<L and a+1==b, (n,a,b))
        require(not lefts or lefts[-1]+1 < a,(n,"separation"))
        require(s*exact(d,a,L)>0 and s*exact(d,b,L)<0,(n,a,b,"bracket"))
        lefts.append(a)
    return lefts

HEADER='n\tD_degree\tD_block_starts\tD_bound\tH_positive\troot_left_billionths\tD_sha256\tH_sha256'

def certificate(n,f,g):
    m = n*(n-1)//2
    d,h = numerators(n,f,g)
    vd = [d[i] for i in range(2*m+1)]
    vh = [h[i] for i in range(2*m+2)]
    require(d.degree()==2*m-(n==4) and h.degree()<=2*m+1,n)
    require(vd[:4] == [0,0,0,-1],(n,"zero"))
    require((d.leading_coefficient()>0)==(n>=5),(n,"right"))
    if n>=8:
        require(min(vh)>0,(n,"H"))
    else:
        require(h(1)<0,(n,"H at p=2/3"))
    changes = blocks(vd)
    bound = len(changes)-1
    expected = 0 if n<5 else (1 if n<27 else 3)
    if n == 26:
        require(bound==3 and d(1)>0,"26 split")
        shift = Poly([1,1])
        lo, hi = Poly(vd[::-1])(shift), d(shift)
        require(len(blocks(lo))==2 and len(blocks(hi))==1,"26 halves")
        bound = 1
    require(bound==expected,(n,changes))
    if n>=27:
        require(d(fmpq(1,n-2))>0 and d(fmpq(1,3))<0 and d(fmpq(1,2))>0,n)
    brackets = isolate(d,n) if expected else []
    require(len(brackets)==bound,(n,"lower bound"))
    return '\t'.join(map(str,(n,d.degree(),text(changes),bound,sum(z>0 for z in vh),
                              text(brackets),digest(vd),digest(vh))))

def records(N):
    yield HEADER
    for row in rows(N):
        yield certificate(*row)

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--emit':
        for line in records(int(sys.argv[2])):
            print(line,flush=True)
    elif len(sys.argv) in (1,2):
        source=Path(__file__).with_name('certificate.tsv')
        data=source.read_text('ascii').splitlines()
        N=len(data)+1 if len(sys.argv)==1 else int(sys.argv[1])
        require(N>=3 and len(data)>=N-1,'range')
        for i,(actual,wanted) in enumerate(zip(records(N),data[:N-1],strict=True)):
            require(actual==wanted,('certificate line',i+1))
        print('Matched every row, 3 through',N)
    else:
        raise SystemExit("usage: certificate.py [N | --emit N]")
