"""Exact checks for orders 3 through 90. Run with Python 3.10+ on a POSIX host."""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt, comb
from operator import mul
from pathlib import Path
import subprocess
import sys
import tempfile

N, L, B = 90, 8192, 10**9
HERE = Path(__file__).resolve().parent
HEADER = "n D_degree D_block_starts D_bound H_positive root_left_billionths D_sha256 H_sha256".split()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def fields():
    # Trial division suffices. A half power of -1 proves exact order L.
    modulus = 1
    for j in range((1 << 28)//L - 1, 0, -1):
        p = L*j + 1
        if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)) or pow(2, L, p) == 1:
            continue
        w = next(pow(x, j, p) for x in range(2, p) if pow(x, (p-1)//2, p) == p-1)
        require(pow(w, L//2, p) == p-1, "order")
        yield p, w
        modulus *= p
        if modulus > 34*3**(N*(N-1)):
            return
    raise ValueError("insufficient primes")


def modular_rows(workers):
    params = list(fields())
    size = sum(2*n*(n-1)+3 for n in range(3, N+1))
    with tempfile.TemporaryDirectory() as directory:
        exe = str(Path(directory)/"interpolate")
        subprocess.run(["c++", "-O3", "-std=c++20", str(HERE/"interpolate.cpp"), "-o", exe],
                       check=True)

        def evaluate(pair):
            data = subprocess.check_output([exe, *map(str, pair)])
            v = memoryview(data).cast("I")
            require(v.itemsize == 4 and len(v) == size, "truncated residue vector")
            return v

        with ThreadPoolExecutor(max_workers=workers) as pool:
            data = list(pool.map(evaluate, params))
    print(len(data), "prime fields,", L, "samples per field", flush=True)
    return [p for p, w in params], data


def reconstruct(primes, data, offset, n):
    # Centered Chinese remainder theorem. Only the needed prefix for this n.
    size = n*(n-1)
    bound = 17*3**size
    modulus, count = 1, 0
    while modulus <= 2*bound:
        modulus *= primes[count]
        count += 1
    weights = []
    for p in primes[:count]:
        q = modulus//p
        weights.append(q * pow(q, -1, p))
    out = []
    slices = [row[offset:offset+2*size+3] for row in data[:count]]
    for residues in zip(*slices, strict=True):
        value = sum(map(mul, weights, residues)) % modulus
        out.append(value if value <= modulus//2 else value-modulus)
    require(len(out) == 2*size+3 and max(map(abs, out)) <= bound, (n, "CRT"))
    return out[:size+1], out[size+1:]


def direct(n):
    # Vertices a,s,b have indices 0,1,2. Enumerate every oriented partial graph.
    edges = [(i, j) for j in range(n) for i in range(j)]
    m = len(edges)
    adj, f, g = [0]*n, [0]*(m+1), [0]*(m+1)

    def reachable(start, target):
        seen = frontier = 1 << start
        while frontier:
            i = frontier.bit_length()-1
            frontier ^= 1 << i
            frontier |= adj[i] & ~seen
            seen |= frontier
        return seen & (1 << target)

    def visit(k, occupied):
        if k == m:
            if not reachable(0, 1):
                f[occupied] += 1
                if not reachable(1, 2):
                    g[occupied] += 1
            return
        i, j = edges[k]
        visit(k+1, occupied)
        adj[i] |= 1 << j
        visit(k+1, occupied+1)
        adj[i] ^= 1 << j
        adj[j] |= 1 << i
        visit(k+1, occupied+1)
        adj[j] ^= 1 << i

    visit(0, 0)
    a, b = [0]*(2*m+1), [0]*(2*m+1)
    for i in range(m+1):
        for j in range(m+1):
            a[i+j] += (comb(m, j) << j) * g[i]
            b[i+j] += f[i] * f[j]
    delta = [x-y for x, y in zip(a, b)]
    comp = [4*x-3*y for x, y in zip(a, b)] + [0]
    for i in range(2*m+1):
        comp[i+1] += 4*a[i]-6*b[i]
    return delta, comp


def blocks(v):
    out = []
    for i, x in enumerate(v):
        if x and (not out or (x > 0) != (v[out[-1]] > 0)):
            out.append(i)
    return out


def translate(v):
    # Horner expansion at 1 + u
    out = [v[-1]]
    for c in v[-2::-1]:
        out = [i+j for i, j in zip(out+[0], [c]+out)]
    return out


def sign_test(v, k, expected, denominator=B):
    # Homogeneous evaluation at p=k/denominator, padding to a power of two.
    a, b = k, 2*(denominator-k)
    while len(v) > 1:
        v = [lo*b + hi*a for lo, hi in zip(v[::2], v[1::2]+[0])]
        if len(v) > 1:
            a, b = a*a, b*b
    require(expected*v[0] > 0, (k, "wrong endpoint sign"))


def digest(v):
    return sha256("".join(f"{x:x}\n" for x in v).encode("ascii")).hexdigest()


def verify(n, d, h, row):
    m2 = n*(n-1)
    degree = m2 - (n == 4)
    count = 0 if n <= 4 else 1 if n <= 26 else 3
    require(len(d) == m2+1 and len(h) == m2+2, (n, "length"))
    require(d[:4] == [0, 0, 0, -1], (n, "origin"))
    require((d[degree] if n >= 5 else -d[degree]) > 0 and not any(d[degree+1:]), (n, "one"))
    starts = blocks(d)
    require(len(starts) == (4 if n == 26 else count+1), (n, "Descartes"))
    if n == 26:
        require(sum(d) > 0 and len(blocks(translate(d[::-1]))) == 2
                and len(blocks(translate(d))) == 1, "split at 1")
    require(min(h) > 0 if n >= 8 else sum(h) < 0, (n, "comparison"))
    if n == 7:
        require(sum(h) == -378771955668536904, "value at order 7")
    half = Q(sum(x << (m2-i) for i, x in enumerate(d)), 1 << (2*m2-n+1))
    sharp = Q(45719457440039, 562949953421312)
    require(half < 0 if n < 6 else half == sharp if n == 6 else half > sharp, (n, "half"))
    require(len(row) == 8 and row[:5] == [str(n), str(degree), ",".join(map(str, starts)),
            str(count), str(sum(x > 0 for x in h))], (n, "certificate metadata"))
    require(row[6:] == [digest(d), digest(h)], (n, "coefficient digest"))
    ks = [int(k) for k in row[5].split(",")] if row[5] else []
    require(len(ks) == count, (n, "root count"))
    previous = 0
    for i, k in enumerate(ks):
        require(previous < k and k+1 < B, (n, "bracket"))
        sign_test(d, k, (-1)**(i+1))
        sign_test(d, k+1, (-1)**i)
        previous = k+1
    if ks:
        require(3*n*ks[0] > B, (n, "first root lower bound"))
    if n >= 27:
        a, b, c = ks
        require(50*n*(a+1) < 23*B and 2*B < n*b and n*(b+1) < 16*B, (n, "scaling"))
        require(5*(b+1) < 2*B < 5*c and 2*(c+1) < B, (n, "density"))
        require(25*(c+1) < 12*B if n < 31 else 25*c > 12*B, (n, "threshold"))
        scale = Q(3, 8)*Q(8, 9)**(n-1)
        lo, hi = [(Q(1, 2)-Q(c+i, B))/scale for i in (1, 0)]
        if n == 90:
            # The billionth brackets alone overlap after rescaling at 89 and 90.
            for u, expected in [(Q(65, 100), 1), (Q(71, 100), -1)]:
                p = Q(1, 2)-scale-u*n*scale**2
                require(Q(12, 25) < p < Q(1, 2), "dense probe")
                sign_test(d, p.numerator, expected, p.denominator)
            lo = max(lo, 1 + Q(65, 100)*n*scale)
            hi = min(hi, 1 + Q(71, 100)*n*scale)
        return lo, hi


def read_rows(lines):
    rows = [line.split("\t") for line in lines]
    require(len(rows) == N-1 and rows[0] == HEADER, "coverage")
    return rows[1:]


def main():
    workers = int(sys.argv[1]) if len(sys.argv) == 2 else 4
    require(len(sys.argv) <= 2 and workers >= 1, "usage: verify.py [workers]")
    rows = read_rows((HERE/"certificate.tsv").read_text(encoding="ascii").splitlines())
    primes, data = modular_rows(workers)
    offset, roots, positives = 0, 0, 0
    for n, row in enumerate(rows, 3):
        d, h = reconstruct(primes, data, offset, n)
        offset += len(d)+len(h)
        if n <= 6:
            require((d, h) == direct(n), (n, "direct enumeration"))
        interval = verify(n, d, h, row)
        roots += int(row[3])
        positives += len(h) if n >= 8 else 0
        if n >= 27:
            lo, hi = interval
            require(1 < lo < hi and (n == 27 or hi < prior_lo), (n, "displacement"))
            prior_lo = lo
            if n == 89:
                require(lo > 1 + Q(71, 100)*90*Q(3, 8)*Q(8, 9)**89, "join at 90")
        if n in (6, 26, 50, 70, 80, 90):
            print("Verified through order", n, flush=True)
    require(offset == len(data[0]) and (roots, positives) == (214, 243024), "totals")
    print("PASS:", roots, "simple roots and", positives, "positive comparison coefficients")


if __name__ == "__main__":
    main()
