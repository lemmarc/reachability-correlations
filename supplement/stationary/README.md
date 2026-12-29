# Stationary points and the limiting profile

*Sign changes and stationary points of reachability covariance in random orientations* · Version 1.0.0 · December 29, 2026

The [full check](../README.md) includes both calculations below. To inspect the arithmetic separately, start in the supplement root. Use the interpreter with python-flint for the first script. Write the transcripts to a temporary directory to keep the verified tree intact.

~~~sh
set -eu
work=$(mktemp -d)
python3 -EsB polynomial/derivative.py > "$work/derivative.txt"
cmp "$work/derivative.txt" polynomial/derivative.txt
python3 -ISB stationary/limiting.py > "$work/limiting.txt"
cmp "$work/limiting.txt" stationary/limiting.txt
~~~

Expect 88 consecutive order records, three sign-run records and five root enclosures. Any nonzero exit or difference requires investigation. The derivative argument also requires the independent verification of the covariance brackets in the full check.

## Derivatives at finite order

For distinct labels a, s, b let Δ be the covariance of a reaching s and s reaching b. We differentiate Δ itself. With $t=p/[2(1-p)]$, $K=1+2t$ and $M=n(n-1)$, let $d(t)=K^M\Delta(p)$. Since $dt/dp=K^2/2$,

$$
\Delta'(p)=\frac{e(t)}{2 K^{M-1}},\qquad
e(t)=K d'(t)-2M d(t).
$$

The [program](../polynomial/derivative.py) regenerates $d$ from the [failure weights](../polynomial/weights.py), checks its digest against the [sign certificate](../polynomial/certificate.tsv) and constructs $e_i=(i+1)d_{i+1}-2(M-i)d_i$ for $0\le i<M$. It also compares with direct formal differentiation. The degree is exactly $M-1$. Every row begins with $0,0,-3$. At $p=1$ the slope is $e_{M-1}/2^M$ by continuity. At $p=0$ the derivative vanishes, outside the interior count.

In the [table](../polynomial/derivative.txt), “variations” counts coefficient sign changes ignoring zeros. “leading” is the sign at one. Columns e20 through e50 give exact signs at the indicated hundredths of p. A dot marks a test unnecessary for that row. The last two columns give 1 upon the indicated strict root-order test.

| Orders | Variations | Leading | .20 | .40 | .43 | .48 | .50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3–5 | 1 | + | | | | | |
| 6–25 | 2 | − | | | | | |
| 26 | 4 | − | − | − | + | − | − |
| 27–28 | 4 | − | | + | | + | − |
| 29–90 | 4 | − | | + | | + | + |

For order 26 the upper endpoint of the first bracket is below .20, and Δ(.20) is positive. For orders 27–90 the second bracket ends below .40 and the third starts above .40, and Δ(.40) is negative. The open brackets have width $10^{-9}$ in p. The tests at interior points use exact rational evaluation at the corresponding odds.

Descartes' rule bounds the number of positive roots with multiplicity. For orders 3–5 the opposite signs near zero and at one give a root. The covariance crossings are already simple. In orders 6–26 the first crossing has positive slope. For order 26 the signs at .20, .43 and .48 then force the extra two stationary points and put the second minimum in the positive part. For orders 27–90 Rolle's theorem gives three derivative zeros up to the last crossing. One more follows because the slope there is positive and the endpoint slope is negative. The .40 test puts the third derivative zero below .40, since the second covariance crossing has negative slope. The .48 and .50 tests locate the last stationary point. In each range the lower count attains the upper bound, so every interior stationary point is simple. The claims beyond 90 use the analytic estimates in the manuscript.

## Profile on the open half-line

Let $F(c)$ be the limit of $n\Delta_n(2c/n)$ for $c>1$. In the smaller solution $t=e^{-c(1-t)}$, put $z=-\log t$ and $X=e^z$. Here t denotes the fixed point, distinct from the finite odds coordinate above. The change $c=zX/(X-1)$ is increasing. With $A=X-1-z$, $B=X^2-X-z$, the [program](limiting.py) forms the integer numerator of $F^{(j)}$ over the positive denominator $X^{4+j}A^{2+2j}B^{1+j}$ for $j=0,1,2$. Its differentiation operator on the curve is $(X-1)^2(\partial_z+X\partial_X)/(XA)$.

For a monomial $z^i X^k$, the coefficient of $z^s/s!$ after substitution is zero for $i>s$ and $(s)_i k^{s-i}$ otherwise, with falling factorial and $0^0=1$. Sum through $s=1999$ exactly. For each numerator let b be the largest k, d the largest i and C the sum of absolute coefficients with $k<b$. After division by $b^s$, the top term is quadratic in s. In its final sign its value exceeds one at 2000, its forward difference there is positive and its second difference is positive. The absolute remainder is bounded by $Cs^d(1-1/b)^s$. The program verifies a bound below one at 2000 and a ratio below one thereafter. The [transcript](limiting.txt) records the successive nonzero sign runs starting at indices 7 and 24 for F, 12, 14 and 48 for its derivative, and 18, 24 and 78 for its second derivative.

The manuscript's sign-variation argument now bounds the positive root counts by 1, 2 and 2, respectively. Opposite signs on five disjoint z intervals of width $10^{-32}$ attain the bounds. Through degree 140, the exponential series has a positive tail bounded by twice the next term for $0<z<6$. Enclose X outward on a grid of step $10^{-60}$ and evaluate the numerator monomial by monomial. The denominator increases with X and decreases with z on each verified rectangle. At fixed z the expression $zX/(X-1)$ decreases with X. The resulting location and height intervals have the following lower endpoints, each with width $10^{-14}$ except the exact zero.

| Event | c | F |
|---|---:|---:|
| Maximum | 1.19651269465457 | 1.79331167257613 |
| Inflection | 1.39795070117626 | 1.37839654992477 |
| Zero | 3.75611895059898 | 0 exactly |
| Minimum | 4.26062891716888 | −0.00072170752488 |
| Inflection | 4.76753585845239 | −0.00053368859336 |

Each line headed “root of derivative” in the transcript lists j and four integer endpoint pairs for c, F, F′, F″ in units of $10^{-14}$. The pair $(-1,1)$ encloses the vanishing quantity. Compact convergence of derivatives and transfer to finite orders require the separate analytic proof. This calculation gives no count of all finite-order stationary points outside the specified ranges.
