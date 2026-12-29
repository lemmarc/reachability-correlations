"""Exact derivative table in the odds coordinate. Compare with the sign brackets."""
from csv import DictReader
from hashlib import sha256
from pathlib import Path
import sys

from flint import fmpq
from weights import Poly, require, rows, numerators

HEADER = 'n variations leading e20 e40 e43 e48 e50 first_before_20 middle_40'
D = 10**9


def sign(x):
    return 1 if x > 0 else -1 if x < 0 else 0


def at(a, j):
    # p = j/100. The odds t = p/(2(1-p)) have a positive denominator here.
    return sign(a(fmpq(j, 2*(100-j))))


def inspect(n, d, row):
    m = n*(n-1)
    require(n == int(row['n']) and d.degree() == int(row['D_degree']), (n,'degree'))
    digest = sha256(''.join('%x\n' % int(d[i]) for i in range(m+1)).encode('ascii'))
    require(digest.hexdigest() == row['D_sha256'], (n,'sign numerator'))
    # Delta = d(t)/(1+2t)^m. d/dp = ((1+2t)^2/2) d/dt.
    e = Poly([(i+1)*d[i+1] - 2*(m-i)*d[i] for i in range(m)])
    require(e == Poly([1,2])*d.derivative() - 2*m*d, (n,'chain rule'))
    require(e.degree() == m-1 and e.truncate(3) == Poly([0,0,-3]), (n,'ends'))
    signs = [sign(a) for a in e if a]
    changes = sum(x != y for x,y in zip(signs,signs[1:]))
    require(changes == (1 if n <= 5 else 2 if n <= 25 else 4), (n,'variation'))
    require(signs[-1] == (1 if n <= 5 else -1), (n,'leading'))
    left = [int(x) for x in row['root_left_billionths'].split(',') if x]
    require(len(left) == (0 if n < 5 else 1 if n < 27 else 3), (n,'root count'))
    # Bracket endpoints are in billionths of p. Full replay verifies their signs.
    tests = ['.']*5
    first = middle = '.'
    if n == 26:
        tests = [at(e,j) for j in (20,40,43,48,50)]
        require(tests == [-1,-1,1,-1,-1], 'order 26 derivative probes')
        require(5*(left[0]+1) < D and at(d,20) == 1, 'order 26 first root')
        first = 1
    elif n >= 27:
        tests[1],tests[3],tests[4] = (at(e,j) for j in (40,48,50))
        require(tests[1:] == [1,'.',1,-1 if n <= 28 else 1], (n,'derivative probes'))
        require(5*(left[1]+1) < 2*D < 5*left[2] and at(d,40) == -1, (n,'middle'))
        middle = 1
    return n,changes,signs[-1],*tests,first,middle


def table():
    cert = Path(__file__).with_name('certificate.tsv')
    with cert.open(encoding='ascii') as stream:
        print(HEADER)
        count = 0
        for expected,(n,f,g),row in zip(range(3,91),rows(90),DictReader(stream,delimiter='\t'),strict=True):
            require(n == expected, 'order')
            print(*inspect(n,numerators(n,f,g)[0],row))
            count += 1
        require(count == 88, 'orders')
        print('PASS derivatives 3 through 90')


if __name__ == '__main__':
    require(len(sys.argv) == 1 and __debug__, 'no arguments, assertions enabled')
    table()
