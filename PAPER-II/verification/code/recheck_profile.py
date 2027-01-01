"""Independent integer and rational checks.

No imports from the other verification scripts. All assertions use exact arithmetic.
The final figures are decimal approximations of the checked bounds.
"""
from fractions import Fraction as F
from math import comb, factorial, prod

assert __debug__


def exp_bounds(t):
    """Positive partial sum and positive geometric tail for exp(t), t >= 0."""
    t = F(t)
    assert t >= 0
    n = int(t) + 68
    term = total = F(1)
    for j in range(1, n + 1):
        term *= t / j
        total += term
    return total, total + term * t / (n + 1) / (1 - t / (n + 2))


def exp_upper(t):
    return exp_bounds(t)[1] if t >= 0 else 1 / exp_bounds(-t)[0]


def arctan_bounds(d):
    terms = [F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(8)]
    return sum(terms), sum(terms[:-1])


pi_lo, pi_hi = F("3.14159"), F("3.14160")
a, b = arctan_bounds(5)
c, d = arctan_bounds(239)
assert pi_lo < 16*a - 4*d < 16*b - 4*c < pi_hi


def gamma_square(j):
    """Gamma(j/2)^2 as a rational times pi raised to the second output."""
    if j % 2 == 0:
        return F(factorial(j//2-1)**2), 0
    h = (j-1)//2
    return F(factorial(2*h), 4**h * factorial(h))**2, 1


def pairings():
    # Directly count labelled pairings by the component of one fixed vertex.
    unrestricted, connected = [1], [0]
    for h in range(1, 81):
        unrestricted.append(prod(range(1, 6*h, 2)))
        bad = sum(comb(2*h-1, 2*i-1) * connected[i] * unrestricted[h-i]
                  for i in range(1, h))
        connected.append(unrestricted[h] - bad)
        C = F(connected[h], factorial(2*h)*6**(2*h))
        k = h + 1
        p, u = gamma_square(k + 2)
        q, v = gamma_square(3*h)
        square = 2 * C**2 * 24**k * p / (2**(3*h) * q)
        power = 1 + u - v
        assert power in (0, 2) and C > 0
        assert (3*k-1 - F(4, k+2))**2 <= square * pi_lo**power
        assert square * pi_hi**power <= (3*k-1)**2


def comparisons(k):
    # Clear positive denominators before taking forward differences.
    def den(j, length):
        return prod((6*(j-i)-1)*(6*(j-i)-5) for i in range(1, length+1))

    def separated(j, i):
        return F(den(i+1, i) * comb(j-1, i), den(j, i))

    def upper(j):
        return sum(separated(j, i) for i in range(1, 4)) + F(j, 2)*separated(j, 4)

    def step(i):
        return F((6*i-1)*(6*i-5), 24*i)

    ratio = step(k) * step(k+1) * F(12*(k+2), (3*k-3)*(3*k-1)*(3*k+1))
    common = k*(k+1)*(3*k-3)*(3*k-1)*(3*k+1)
    U = 3*k - F(7, 12)
    low = U - F(1, k)
    return (
        (ratio*U - (U+6)) * common,
        (U+6 - F(1, k+2) - ratio*low) * common * k*(k+2),
        (low*(1-upper(k)) - (3*k-1 - F(4, k+2))) * den(k, 4)*k*(k+2),
        (3*k-1 - U*(1-separated(k, 1)*(1-upper(k-1)))) * den(k, 5),
    )


def forward_differences():
    # The four numerators have degrees <= 6, 8, 11, 11 respectively.
    series = zip(*(comparisons(k) for k in range(30, 44)))
    for bound, values in zip((6, 8, 11, 11), series, strict=True):
        for j in range(bound + 1):
            assert values[0] >= 0
            values = [v-u for u, v in zip(values, values[1:])]
        assert values and all(v == 0 for v in values)


def density():
    root3, rootpi = F("1.7321"), F("1.7724")
    assert root3**2 > 3 and rootpi**2 < pi_lo and 3*pi_lo**2 > 16
    assert (2 + pi_hi*root3) / rootpi < F("4.21")
    assert 2*pi_hi < (4*F(".63"))**2
    y = F(8, 3)
    assert F("1.634")**2 > y
    assert y*(2 + F("4.21")*F("1.634"))*exp_upper(-y) < 2


def compact():
    assert (F(9, 2)+F(1, 16))**2 < 21
    assert F(3*21**2+8**2, 256) < 6
    assert F(21*(21+16), 64)+F(21, 2*32**2) < 13
    assert 1 + F(".63")*21*5 + F(21**3, 2) < 5000
    multiplier = exp_upper(13)*32**12
    assert 2*5000*21**4*exp_upper(6)*multiplier < 10**38
    quadrature = F(9*10**38, 2*97*comb(96, 48)**2)
    assert quadrature < F("1e-18")

    j = 841
    assert F(9, 2)**6/24 < 347 < j
    assert F(347*(j+2), (j+1)**2) < F(".42")
    assert 6*(1+19) < 200 and 347 < 19**2
    density_tail = 200*(j+1)*347**j*exp_upper(-347)/(factorial(j)*F(".58"))
    assert density_tail < F("1e-80")
    assert quadrature + 9*multiplier*21**4*density_tail < F("1e-14")

    r = F(9, 2)
    rate = r*(r*r/2-8)*(3*r*r/2-8) - 14/r
    assert rate > 100
    remainder = 2*r**8*(1+F(".63")*r**3+r**6/2)*exp_upper(-r*r*(r*r/2-8)**2/2)/100
    drift = 45000*exp_upper(F(21*9, 32))*F(24, 23*24**13)
    err = F("2e-11")
    assert remainder < F("2e-13") and drift + remainder < err
    e1 = err * (F(21**2, 2) + 8*21)
    assert e1 < F("8e-9")
    product = 2*(45001*e1 + (45001*e1/err + e1)*err)
    assert product < F(".0015")
    largest_linear = err * (21**4 + 8*8**2*21**2 + 16*8**4)
    assert product + largest_linear < F(".002")
    print("quadrature, series, integral tail, drift, product",
          *(float(v) for v in (quadrature, density_tail, remainder, drift, product)))


def unbounded():
    assert F(".58")**2 * F(".42") > F(3, 8)**2
    assert 4*F("1.58")**11 < (128*F(".26"))**2
    central = 640*F(8, 3)**22*F(1, 32)**19*prod(range(1, 24, 2))
    Y = F("9.6")
    assert Y-23/Y > 7
    assert 22*128 + 4*F("1.3")**6 < 3000
    tails = 6000*(Y/F(".30"))**3 * Y**2 * exp_upper(-Y**2/2) / 7
    assert central < F(".000013") and tails < F("1e-8")
    assert central + tails < F(".0001")
    assert 2*1000*10**4*exp_upper(-F(81, 2))/8 < F("1e-6")
    small = 0
    for w, b in [(12, F(9, 32)), (16, F(1, 8))]:
        assert 2*b*w - F(12, w) > 3
        small += 500*w**6*(1+F(w, 8)**6)*exp_upper(-b*w**2)
    assert small < F(".007")
    assert 9+F(20, 512) < F("3.1")**2
    assert 160+F(100, 512)+8*(F("8.2")+F(3, 8)) < F("16.9")**2
    assert F(4*195, 3*32)**2 < F("3.25")**2 * 2*pi_lo
    fringe = 16*8**4*exp_upper(-24)
    assert fringe < F(".001")
    print("central, Gaussian tails, small endpoints, fringe",
          *(float(v) for v in (central, tails, small, fringe)))


if __name__ == "__main__":
    pairings()
    forward_differences()
    density()
    compact()
    unbounded()
    print("Independent rational checks passed")
