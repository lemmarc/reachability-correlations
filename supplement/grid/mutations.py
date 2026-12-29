"""Optional diagnostics for the interpolation calculation."""
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
from math import comb, factorial
from pathlib import Path
import runpy

root = Path(__file__).resolve().parent
v = runpy.run_path(str(root/'verify.py'))
check = v['check']


def reject(case, test, *args):
    try:
        test(*args)
    except ArithmeticError:
        print('Rejected', case)
        return
    raise ArithmeticError(('mutation accepted', case))


def audit(w, sign, slope):
    # Independently evaluate the recovered cardinal polynomials at every
    # node and check the error budgets against exact rational floors.
    d = (w-1)//2
    for i in range(64):
        x = i-31+d
        terms = [x**k * (w-x)**(63-k) for k in range(64)]
        for j in range(64):
            value = sum(m*col[j] for m, (col, _) in zip(terms, sign, strict=True))
            check(value == (i == j)*factorial(63)*w**63, 'cardinal')
    h = max(d, w-1-d)
    err = Fraction(11, 4)**32 * factorial(32+h) * factorial(32-h) / 32**64
    err *= factorial(63) * (1 << 110)
    for k in range(63):
        check(all((k+1)*x-(63-k)*y == z for x, y, z in
                  zip(sign[k+1][0], sign[k][0], slope[k][0], strict=True)), 'slope')
    for deg, factor, matrix in [(63, 1, sign), (62, 65*w, slope)]:
        for k, (col, allowance) in enumerate(matrix):
            check(allowance >= 2*sum(map(abs, col)) + comb(deg, k)*err*factor, 'error')


def compare(n, left, right, values):
    check(v['span'](n, 300) == (left, right), 'endpoints')
    out = StringIO()
    with redirect_stdout(out):
        v['certify'](n, left, right, values)
    expected = (root/'certificate.txt').read_text().splitlines()[n-90]
    check(out.getvalue().strip() == expected, 'record')


for w in range(1, 16):
    S, D = v['operators'](w)
    audit(w, S, D)
col, e = S[1]
reject('altered cardinal coefficient', audit, 15, [S[0], ((col[0]+1,)+col[1:], e), *S[2:]], D)
reject('omitted derivative budget', audit, 15, S, [(D[0][0], 0), *D[1:]])
L, R = v['span'](91, 300)
x = [v['sample'](i, 300, [91])[0] for i in range(L-31, R+32)]
compare(91, L, R, x)
reject('missing group', compare, 91, L, R, x[:15]+x[30:])
reject('truncated samples', compare, 91, L, R, x[:-1])
reject('wrong order', compare, 92, L, R, x)
reject('shifted endpoints', compare, 91, L+1, R+1, x)
reject('all signs reversed', compare, 91, L, R, [-z for z in x])
reject('corrupt sample', compare, 91, L, R, x[:100]+[1 << 109]+x[101:])
print('PASS 15 cardinal matrices and 8 negative tests')
