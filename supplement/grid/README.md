# Interpolation for orders 91 through 1000

## Scope

This calculation supports the lemma in “A further finite range by local interpolation” in the accompanying manuscript. Each unordered pair independently has probabilities 1−p, p/2, p/2 for absence and the two single orientations. For distinct a,s,b let f be the probability that a cannot reach s, and let g be the probability of this failure together with s being unable to reach b. Write Δ=g−f².

For **each** integer 91≤n≤1000, throughout 1/3≤np/2≤8, there is exactly one zero of Δ. The sign is strictly positive before it and strictly negative after it. The derivative at the zero is strictly negative. The proof checks real intervals in p separately for each n. It does not extrapolate beyond this domain.

## Reproduction

From this directory run the following commands using CPython with python-flint. Tested with CPython 3.14.10 and python-flint 0.9.0 containing FLINT 3.6.0 on macOS arm64. The code requires Python 3.10 or later.

~~~sh
set -eu
work=$(mktemp -d)
python3 -IB verify.py > "$work/result.txt"
cmp "$work/result.txt" certificate.txt
~~~

[verify.py](verify.py) reconstructs everything from the integer ranges and the displayed formulas below. It never reads [certificate.txt](certificate.txt). Require exit status zero and the final line

~~~text
PASS 910 orders 3132 nodes 783551 samples 48844 groups
~~~

The comparison checks the exact transcript of the reference run. The row fields are n, the exterior angular endpoints, the two boundaries of the interval certified decreasing, the number of groups, and the SHA-256 of the space-separated signed decimal sample integers, with no trailing newline in the hash input. A sample integer satisfying the enclosure need not be unique. A difference in a digest warrants investigation even if the sign proof passed. No hash or stored table is used to infer a mathematical sign.

The reference calculation took about 306 seconds on one process. Budget 0.5 GiB of memory. Diagnostic probes on individual large nodes reached about 128 MiB before allowing for storage of the full table. The main calculation depends on CPython integer arithmetic, the series identities, the implemented tests and the enclosure guarantees of python-flint's Arb arithmetic, including its native dependencies.

## Node evaluations

Put x=p/2, y=1−x, h=(1−p)/y, and m(i)=i(i−1)/2. Divide the three pair weights by y. A free pair now weighs 1/y, a single forbidden direction leaves weight one, and a double prohibition leaves h. All samples have 0<p<1. In exponential generating functions, products allocate the free labels, with the marked labels held fixed. Set

    A(w) = Σ y^(−m(i)) w^i/i!,   B = 1/A,   D = A′/A.

Here is one derivation of the two series used in the code. Let the strongly connected component of s have size j and internal weight S_j. Set Z_j=S_j w^(j−1)/(j−1)! and A_j=A(h^j w). The vertices only reaching this component have series L_j=A/A_j. Indeed, start with an arbitrary side forbidden to receive edges from the component. Splitting by the vertices actually reaching the component gives L_j A_j=A. A vertex outside the successful set cannot send an edge into it and has no incident edge to the component. Reversal gives the same series for the side only reachable from the component. The remaining vertices have series A_j. Edges between sides and the remaining vertices each have one prohibition, already of total weight one. The unmarked identity is Σ Z_j L_j² A_j=A′, hence Σ Z_j/A_j=−B′.

The two failed paths require a on the outgoing side or among the remaining vertices, and b on the incoming side or among the remaining vertices. With i,o,u vertices in the incoming, outgoing and remaining sets, the count of ordered distinct choices is (o+u)(i+u)−u. Differentiating the factors for these choices, one obtains

    F = Σ Z_j (L_j′ L_j A_j + L_j² A_j′) = A′D,
    G = Σ Z_j ((L_j′)² A_j + 2 L_j L_j′ A_j′ + L_j² A_j″)
      = FD + A² Σ Z_j h^(2j) (BD′)(h^j w).

The last equality follows by completing the square with (L_j A_j)′=A′. In particular the term for two distinct remaining vertices uses A_j″.

Let T_r divide coefficient i by h^m(i+r), where r counts marks. Transforming factors before a product and inverting with the summed mark count inserts h^(uv) for total sizes u,v including marks. Applied to Σ Z_j/A_j=−B′, this gives T_1(Σ Z_j)=−C′/C for C=T_0 B. Thus

    G = FD + A² T_3^(-1) ((−C′/C) T_2(BD′)).

Both series denominators A,C have constant one. Write a_n=[w^n]A. Divide [w^(n−2)]F by n(n−1)a_n and [w^(n−3)]G by n(n−1)(n−2)a_n to recover f and g. This restores the free-label factorials and the original probability scale.

## Control between nodes

Use the blocks 91–300, 301–500, 501–1000 with respective upper bounds N. Put p(z)=sin²(z/(8N)), Z(z)=Δ(p(z)). Find L and R with p(L)<2/(3n)<p(L+1) and p(R−1)<16/n<p(R) by bisection. The degree 22 and 24 cosine sums bound cos(z/(4N)) on the needed range by alternation. The program checks 0<L−31<R+31<8N, so p is strictly increasing with positive derivative. For each integer i from L−31 through R+31 enclose Z(i) and choose v_i with |v_i−2^110 Z(i)|<2. Working precision grows on failed trials. Only a strict comparison with the whole ball certifies the rounded value.

Tile [L,R] with closed intervals [k,k+w] of width 15 and a final interval of the remaining width if necessary. Put d=floor((w−1)/2), b=w−1−d, s=z−k−d. Use the 64 nodes s=−31,…,32. The manuscript proves that the exact interpolant has value and z-derivative errors bounded by E and 65E, respectively, where

    E = (32+b)! (32−b)! (11/4)^32 / 32^64.

Indeed the covariance is an expectation of an indicator times a difference of indicators on two independent copies. Its entire extension is bounded by cosh(Im(z)/(4N))^(n(n−1)) ≤ exp(Im(z)²/32). Apply the Cauchy estimate on circles of radius 32 about real points. Each node product, including products omitting one factor, is bounded on a unit cell starting at s=m by (32+m)!(32−m)!. The full error is the product times the order-64 divided difference including s. Differentiating the divided difference repeats s, giving an order-65 divided difference. The resulting derivative bound is (64+1/32)E ≤65E.

For t=(z−k)/w represent the cardinal polynomials multiplied by 63! in the basis t^r (1−t)^(63−r). The row for node j has coefficients of

    (−1)^(32−j) binom(63,31+j) ∏_{l≠j} ((−d−l)+(w−d−l)X).

For column r, write c for its vector and v for the 64 samples centered at k+d. Require the dot product v·c, with the intended sign, to exceed

    2 Σ |c_j| + ceil(2^110 63! E binom(63,r)).

The weighted basis sums to one. To test a negative derivative replace c by (r+1)c_(r+1)−(63−r)c_r, replace binom(63,r) by binom(62,r), and multiply E by 65w because t rescales the derivative. The only accepted row pattern has a nonempty run of positive groups, one decreasing group, and a nonempty run of negative groups. Thus the two closed neighbors give strict opposite signs at the boundaries of the decreasing group. The endpoint cells lie in the outer runs, excluding omissions, tangencies and endpoint zeros.

## Optional independent arithmetic check

[decimal_nodes.py](decimal_nodes.py) reconstructs the node integers from scratch using only the Python standard library. The positive integer argument is the process count. The following commands compare every row after sorting the three blocks into order.

~~~sh
set -eu
work=$(mktemp -d)
python3 -ISB decimal_nodes.py 4 > "$work/decimals.txt"
LC_ALL=C sort -n "$work/decimals.txt" > "$work/sorted.txt"
awk 'NR>1 && $1!="PASS" {print $1, $2, $3, $7}' certificate.txt > "$work/expected.txt"
cmp "$work/sorted.txt" "$work/expected.txt"
~~~

A full run on four workers took about 692 seconds. Budget 1 GiB for four workers. Single-worker probes on large nodes reached about 146 MiB. The full run included both the packed product length and digit format guards. All 910 rows from the full calculation matched the reference comparison.

The independent program checks the angular endpoints by exact rational bounds for sine from seven and eight Taylor terms. Binary floating point proposes indices, working precision and positive scaling factors only. Every proposed index is checked. Samples use the alternating cosine series for half of 1−cos(i/(4N)). Directed decimal rounding encloses every term and partial sum. On stopping before adding an even-indexed negative term to the upper endpoint, the preceding odd sum and the new even sum enclose the true value.

Let m be the largest order needed at a node. Replace A(w) by A(ρw) and each transform multiplier at total size k by η^k h^(−k(k−1)/2), where ρ and η are positive decimals chosen for conditioning. Each derivative contributes the mark's factor ρ, and η cancels upon inverse transformation, leaving the same final ratios. Directed products and divisions enclose the coefficients, the transform multipliers and their reciprocals. The increasing factors 1/y=2/(2−p) and 1/h=1+p/(2(1−p)) are evaluated at opposite endpoints for lower and upper bounds.

Use a scale H=10^d. Enclose each input coefficient by [a,a+2]/H. All subsequent polynomial operations use exact decimal integers with an inexact-operation trap, apart from explicit inward truncation to an integer followed by an error allowance. To convolve vectors, shift coefficients of magnitudes below U=10^r by U and pack into base 10^(2r+5). Each product position is below 1001·4U², so carries cannot cross positions. Subtract the shift contribution U times the sum of the participating coefficients of both factors plus U² per pair. The sum of the two allocated lengths must fit within the decimal precision, and the product must be a string of digits.

In the truncated polynomial ring use the coefficient absolute-sum norm. A pair (a,e) encloses X if ‖HX−a‖≤e. Projection to fewer degrees cannot increase this norm.

* For a product of (a,e) and (b,f) retaining k coefficients the new error bound is ceil((‖a‖f+‖b‖e+ef)/H)+k. Addition sums error bounds and differentiation multiplies by at most the degree.
* For a diagonal transform with multipliers enclosed by [t_i,t_i+2]/H the bound is ceil((e max t_i+2(e+‖a‖))/H)+k.
* Newton iteration only proposes an inverse b/H. Set r=‖ab−H²‖+e‖b‖ with products truncated in the ring. Require 2r<H². Since ‖1−Xb/H‖≤r/H², a geometric series bounds the scaled inverse error by ceil(2‖b‖r/H²).

Positive lower bounds for both numerators and the denominator justify taking ratio endpoints in the indicated directions. Clearing the positive denominators proves that each interval for 2^110 Δ is contained in [v,v+1). This check shares the transformed series and sample locations with the main computation. Its arithmetic uses CPython's decimal library and integers independently of Arb. The digest comparison is a diagnostic. The main interval proof needs no saved samples.

An additional diagnostic, [mutations.py](mutations.py), uses python-flint. It checks the 15 cardinal matrices at all interpolation nodes, checks their error allowances and rejects eight corruptions.

~~~sh
python3 -IB mutations.py
~~~
