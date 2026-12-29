"""Reconstruct the 91--1000 interpolation proof from scratch.

python -IB verify.py > result.txt
Uses python-flint. No saved samples, claims or subdivisions are read.
"""
from functools import cache
from hashlib import sha256
from math import comb, factorial
from operator import mul
from flint import arb, arb_series, ctx

SCALE = 1 << 110
BLOCKS = [(91, 300), (301, 500), (501, 1000)]


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


@cache
def bounds(i, N):
    # p(i)=(1-cos(i/(4N)))/2. Alternating terms through 22 and 24.
    q = 4*N
    lo = sum((-1)**(r+1) * i**(2*r) * q**(24-2*r)
             * (factorial(24) // factorial(2*r)) for r in range(1, 13))
    return lo, lo + i**24, 2 * factorial(24) * q**24


def span(n, N):
    def floor_node(a, b):
        l, r = 0, 8*N
        while r-l > 1:
            j = (l+r)//2
            lo, hi, d = bounds(j, N)
            if b*hi < a*d:
                l = j
            else:
                check(b*lo > a*d, ('separation', n, j))
                r = j
        check(0 < l < r < 8*N, ('interior', n))
        return l
    L, R = floor_node(2, 3*n), floor_node(16, n)+1
    check(31 < L < R and R+31 < 8*N, ('domain', n, L, R))
    return L, R


def series(p, m):
    # All series are ordinary coefficients, including factorial divisors.
    ctx.cap = m+1
    check(0 < p < 1, 'density')
    y = 1-p/2
    h = (1-p)/y
    a = [y**(-comb(i, 2))/factorial(i) for i in range(m+1)]
    H = [h**comb(i, 2) for i in range(m+1)]

    def transfer(P, j, inverse=False):
        check(P.prec >= m+1-j, ('transfer precision', j))
        return arb_series([P[i-j]*H[i] if inverse else P[i-j]/H[i]
                           for i in range(j, m+1)])

    A = arb_series(a)
    Ap = A.derivative()
    B = 1/A
    D = Ap*B
    F = Ap*D
    E = transfer(B, 0)
    core = -E.derivative()/E
    joint = transfer(core*transfer(B*D.derivative(), 2), 3, inverse=True)
    G = F*D + A*(A*joint)
    check(F.prec >= m-1 and G.prec >= m-2, 'output precision')
    return a, F, G


def sample(i, N, orders):
    m = orders[-1]
    # Initial precision affects only running time. Acceptance is by enclosure.
    bits = 160 + max(0, 4*m - (m*i)**2//(168*N*N))
    while bits <= 24000:
        ctx.prec = bits
        a, F, G = series((arb(i)/(8*N)).sin()**2, m)
        values = []
        for n in orders:
            norm = a[n]*n*(n-1)
            f = F[n-2]/norm
            g = G[n-3]/(norm*(n-2))
            t = (g-f*f)*SCALE
            if not t.is_finite():
                break
            v = t.mid().floor().unique_fmpz()
            if v is None or not abs(t-v) < 2:
                break
            values.append(int(v))
        else:
            return values
        bits += bits//3 + 32
    raise ArithmeticError(('precision', i, N))


@cache
def operators(w):
    check(1 <= w <= 15, 'width')
    d = (w-1)//2
    h = w-1-d
    # Homogeneous cardinal polynomials times 63!, represented at (1,X).
    rows = []
    for j in range(-31, 33):
        P = [(-1)**(32-j) * comb(63, j+31)]
        for k in range(-31, 33):
            if j != k:
                P = [(w-d-k)*b - (d+k)*a for a, b in zip(P+[0], [0]+P)]
        rows.append(P)
    columns = list(zip(*rows, strict=True))
    slopes = [[(k+1)*b-(63-k)*a for a, b in zip(columns[k], columns[k+1])]
              for k in range(63)]
    num = SCALE * factorial(63) * factorial(32+h) * factorial(32-h) * 11**32
    den = 32**64 * 4**32

    def budget(matrix, factor):
        r = len(matrix)-1
        return [(c, 2*sum(map(abs, c)) + (num*factor*comb(r, k)+den-1)//den)
                for k, c in enumerate(matrix)]
    return budget(columns, 1), budget(slopes, 65*w)


def classify(values, w):
    check(len(values) == 64, 'stencil')
    sign, slope = operators(w)
    for letter, tests, direction in [('+', sign, 1), ('-', sign, -1), ('d', slope, -1)]:
        if all(direction*sum(map(mul, values, c)) > e for c, e in tests):
            return letter
    raise ArithmeticError('inconclusive group')


def certify(n, L, R, values):
    check(len(values) == R-L+63, ('sample count', n))
    labels = []
    for t in range(0, R-L, 15):
        w = min(15, R-L-t)
        offset = t+(w-1)//2
        labels.append(classify(values[offset:offset+64], w))
    u = labels.count('+')
    v = labels.count('-')
    check(u >= 1 and v >= 1 and ''.join(labels) == '+'*u+'d'+'-'*v,
          ('sign runs', n))
    digest = sha256(' '.join(map(str, values)).encode('ascii')).hexdigest()
    print(n, L, R, L+15*u, L+15*(u+1), len(labels), digest)
    return len(labels)


def main():
    print('n left right decreasing_from decreasing_to groups sample_sha256')
    samples = groups = nodes = 0
    orders = []
    for lo, N in BLOCKS:
        rows = {n: span(n, N) for n in range(lo, N+1)}
        data = {n: [] for n in rows}
        for i in range(min(L for L, R in rows.values())-31,
                       max(R for L, R in rows.values())+32):
            ns = [n for n, (L, R) in rows.items() if L-31 <= i <= R+31]
            if ns:
                nodes += 1
                for n, x in zip(ns, sample(i, N, ns), strict=True):
                    data[n].append(x)
        for n, (L, R) in rows.items():
            groups += certify(n, L, R, data[n])
            samples += len(data[n])
            orders.append(n)
    check(orders == list(range(91, 1001)), 'orders')
    check((nodes, samples, groups) == (3132, 783551, 48844), 'inventory')
    print('PASS', len(orders), 'orders', nodes, 'nodes', samples, 'samples', groups, 'groups')


if __name__ == '__main__':
    main()
