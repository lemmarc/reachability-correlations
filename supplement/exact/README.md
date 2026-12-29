# Exact covariance polynomials for orders 3 through 90

## Scope

On n labelled vertices give each pair independently the states absent and either orientation, with probabilities 1−p, p/2, p/2. For distinct a,s,b let f be the probability that a cannot reach s, and g the probability of this failure together with the failure of s to reach b. Write Δ=g−f² and H=4(1−p/2)g−3f². The simultaneous event that a has no outgoing arc and b has no incoming arc has probability (1−p/2)^(2n−3), since the restriction on a→b occurs only once. Thus g is positive throughout, and the signs and zero multiplicities also apply to Δ/g.

The computation certifies the following statements for the indicated **finite** ranges.

* Δ starts negative and vanishes to order three at zero. At one it is negative for n=3, has a simple zero for n=4, and is positive for n≥5. The interior zero counts for orders 3–4, 5–26 and 27–90 are respectively 0, 1 and 3. Every interior zero is simple.
* H is strictly positive on [0,1] from order eight through 90. At p=2/3 it is strictly negative for orders 3–7.
* At p=1/2 the covariance is negative below order six. Among orders 6–90 the minimum of 2^(n−1)Δ at this density is 45719457440039/562949953421312, attained only at six. Positivity from one half through one follows from the comparison for n≥8 and the single-root count for n=6,7.
* Each interior zero is enclosed to one billionth in p. The checks include the two sparse brackets, the dense cutoff at 31, and strict decrease of the rescaled third displacement through order 90.

## Reproduction

From this directory, use a POSIX host with Python 3.10 or newer, a C++20 compiler named `c++`, native 32-bit unsigned int, a writable executable temporary directory and about 2 GiB of free memory. No network access, third-party packages or precomputed polynomial files are needed. The optional positive integer controls concurrent child processes. Its default is four. A five-worker run on macOS arm64 with CPython 3.14.10 and Apple Clang 21 took about three minutes. The largest reported process high-water mark was about 1.4 GiB.

~~~sh
python3 -ISB verify.py 5
python3 -ISB mutations.py
~~~

The first command compiles [interpolate.cpp](interpolate.cpp) in a fresh temporary directory and runs [verify.py](verify.py) against [certificate.tsv](certificate.tsv). Success requires exit status zero and the final line

~~~text
PASS: 214 simple roots and 243024 positive comparison coefficients
~~~

The second command is a diagnostic. It must reject seven altered inputs and exit successfully. The first command suffices for this optional reconstruction. The [full check](../README.md) uses a separate exact polynomial generator. These are computer-assisted calculations. They rely on the stated identities, the programs, host arithmetic, compiler and interpreter. The table contains bracket proposals and comparison data. Its digests play no role in proving any polynomial inequality.

## Weighted counting

Set z=p/[2(1−p)], K=1+2z, Y=1+z, m=binom(n,2). Pair weights 1,z,z give failure weights F=K^m f, G=K^m g. For the intermediate calculation only, divide each pair weight by Y. A free pair has weight K/Y, one forbidden orientation leaves total weight 1, and forcing absence gives r=1/Y.

Use power series in w, dividing the weight on j freely labelled vertices by j!. Let A have coefficients (K/Y)^binom(j,2)/j!, and let D count configurations in which a designated vertex reaches all others. The reachable set has no outgoing edge, so D A=A′. Excluding a specified target gives the series D A′ for marginal failure, with n−2 freely labelled vertices.

Take the strongly connected component containing s, with h vertices. Write Z_h for its internal weight times w^(h−1)/(h−1)!. Outside it let i vertices reach it only, j be reached from it only, and d have neither connection. The remaining pairs across these three sets each forbid just one orientation. All pairs between the component and the d vertices must be absent. Let U_h count a side of outsiders all reaching the component, including their pairs to the component but forbidding every edge back. The other side has the same series by reversal. Write A_h=A(r^h w).

Splitting a candidate side by the vertices actually reaching the component gives U_h A_h=A. Indeed the unsuccessful vertices have no incident edge to the component, and no edge from them to the successful vertices. Decomposition of a rooted configuration counted by D gives D=Σ_h Z_h U_h. Both triangular recurrences have unit diagonal. Unmarked total weight is Σ_h Z_h U_h² A_h=D A=A′.

For the two failures, a must be among j+d vertices and b among i+d. The count of **distinct ordered** choices is

    (j+d)(i+d) − d = ij + d(i+j) + d(d−1).

Consequently the joint failure series with n−3 freely labelled vertices is

    Σ_h Z_h [(U_h′)² A_h + 2 U_h U_h′ A_h′ + U_h² A_h″]
    = Σ_h Z_h (U_h′)² A_h + D A″ − A Σ_h Z_h U_h″.

Here the primes differentiate only the displayed factors. The equality follows by differentiating U_h A_h=A twice. In the code the first and last sums use `cross` and `M2`. This direct side calculation uses O(N³) scalar operations per sample through order N. Restore the two factorials (n−2)! and (n−3)! and multiply each result by Y^m to obtain F and G. At orders 3–6 a separate traversal exhausts all 14,408,712 configurations across the four orders, counts by occupied pairs via directed graph search, and compares both resulting polynomial vectors exactly.

## Recovering integer coefficients

The two integer polynomials are

    d = K^m G − F² = K^(2m) Δ,
    b = 4Y K^m G − 3K F² = K^(2m+1) H.

The degrees are at most 2m and 2m+1. Since F and G count subsets with nonnegative weights, their coefficient sums are at most 3^m. Thus every coefficient of either test polynomial has absolute value at most 17·3^(2m), using 4·2 + 3·3 = 17.

The driver finds distinct odd primes P below 2^28 by trial division, with L=8192 dividing P−1. It checks ω^(L/2)=−1, hence ω has exact order L, and excludes 2^L=1 in the field. The L points z=2ω^j avoid Y=0, and P>90 permits all factorial divisions. A coefficient of degree k is recovered modulo P by the inverse transform

    (L·2^k)^(-1) Σ_{0≤j<L} value(2ω^j) ω^(−jk).

The geometric sums vanish for different exponents, since 2m+1≤8011<L. The helper uses radix-two butterflies, verifies vanishing above each degree bound and sends native unsigned 32-bit residues to Python. Sums of at most 91 products of residues are below 91·2^56, fitting unsigned 64 bits. The factors 4Y and 3K before modular multiplication fit in 32 bits. At maximal order 456 fields suffice. The driver uses the shortest prefix whose product exceeds 34·3^(2m), so centered Chinese remainder reconstruction is unique at each order. It uses unbounded Python integers throughout.

## From coefficients to zeros

The table lists n, the degree of d, starts of its nonzero sign blocks in ascending degree, the bound after splitting if needed, count of positive coefficients of b, lower bracket indices k, and SHA-256 digests of d and b. For each vector use ascending signed lowercase hexadecimal coefficients without prefixes, one per line with final LF, zero-padded in degree through 2m or 2m+1. All fields are checked.

The substitution has positive derivative in the interior. The initial coefficients of d are 0,0,0,−1. The shortfall from degree 2m gives the order at p=1. The signs at either endpoint use the corresponding first or last nonzero coefficient, taking account of any vanishing. Descartes' rule gives the interior upper bound including multiplicity. At n=26 the unsplit bound is three. Since d(1)>0, the variations of (1+u)^650 d(1/(1+u)) and d(1+u), respectively one and zero, give the sharper bound one. Each proposed open bracket (k/10^9,(k+1)/10^9) has strict opposite signs by homogeneous integer evaluation. Pairing adjacent coefficients recursively pads with zero leading terms and multiplies by positive powers of the denominator. Disjoint brackets exhaust the upper bound, excluding extra or multiple roots. Strict positivity of every coefficient of b includes its constant and top coefficients, covering both endpoints.

The brackets put p₁ above 1/(3n) whenever it exists. For n≥27 they give np₁<23/50, 2<np₂<16, p₂<2/5<p₃<1/2 and p₃>12/25 exactly for n≥31. In particular 2/n lies between the first two zeros. For a_n=(3/8)(8/9)^(n−1) the intervals for (1/2−p₃)/a_n are strictly ordered through 89. The raw intervals for 89 and 90 overlap. At 90 the checker also evaluates Δ exactly at p=1/2−a_n−u n a_n² for u=.65,.71, with respective signs +,−. These tests refine the final interval and prove the strict join. The finite tests make no inference for larger orders.
