# The central slope certificate

*Sign changes and stationary points of reachability covariance in random orientations* · Version 1.0.0 · December 29, 2026

For distinct a, s, b let Δ be the covariance of a reaching s and s reaching b. Unordered pairs independently take the states absent, forward and reverse with probabilities 1−p, p/2, p/2. The manuscript appendix “Strict increase through the critical window” proves, with the computation here, that for every integer n≥1001 and v=n^(−1/3),

    F_n'(1 + λv) > 0,     −0.30 ≤ λ ≤ 1.50 − 7.50v,     F_n(c) = Δ(2c/n).

The prime denotes differentiation in c. Both endpoints are included. This component verifies exactly the finite part of the three inequalities in that appendix. The graph argument, the implication for the derivative and the analytic tail for t≥16 are in the manuscript.

## Reproduction

Use a trusted POSIX host with Python 3, a C++20 compiler named `c++` supporting signed `__int128_t`, and an executable temporary directory. Only standard libraries are needed. Copy this entire directory to any clean location. Review the sources and check the inventory against a trusted copy. From this directory run

~~~sh
set -eu
shasum -a 256 -c checksums.sha256
python3 -ISB verify.py
~~~

Require exit status zero and the following line.

~~~text
PASS central: 840 cells, 676378 visits, 344588 accepted, 321 outside
~~~

The [driver](verify.py) checks the hashes of both grids and the [source](fixed.cpp), stages their verified bytes in a fresh directory and compiles twice, with `-DUPPER_GRID=0` and `-DUPPER_GRID=1`. It requires a successful execution for each grid, the exact corner minimum, every slab report, consistent tree counts, three positive lower bounds and the completion marker at the required scale. It compares each full output to a fixed digest and both totals to their expected values. A nonzero exit, a missing stage, any unresolved box, a changed input or an unexpected output invalidates the replay. Digests protect against drift relative to the reviewed files. The compiler, interpreter and reviewed execution path still matter.

Optionally run `python3 -ISB negative.py`. The [failure tests](negative.py) repeat the checker and require 19 failures on controlled changes, including omissions, a changed endpoint, an invalid sign and a skipped stage. Their expected last line is `PASS central failure tests 19`.

## Mathematical interface

The coordinate t is kv² at forward size k. The checker covers the entire real region 0≤t≤16, vt≤1 on the following grids. Here i and j are zero-based cell indices and X,Y run over [0,1].

| Input | Cells | v | λ | Vertices |
|---|---:|---|---|---:|
| [core.txt](core.txt) | 10 × 42 | (i+X)/100 | (j−12+Y)/40 | 473 |
| [upper.txt](upper.txt) | 14 × 30 | (i+X)/140 | 3/4+(1−10v)(j+Y)/40 | 465 |

The first line gives the two cell counts, the endpoints of λ at v=0 in hundredths, and the number of shifts. The next gives ten shifts b in hundredths. Each remaining line gives one vertex, with j varying fastest. Divide its 30 integers by 10^10 to obtain the rows a, f, g, in that order. Bilinear interpolation applies only to these multipliers. The grid files are witnesses. Their discovery by numerical optimization adds no premise to the proof.

In `Grid`, exact corner checks verify all signs, dot products and coefficient bounds used by the analytic tail. In `Verifier::evaluate`, the variable R is √t, `gain` is the manuscript's S₀ and A is V. The row dot product `mass` is ab. The three entries of `answer` enclose

    s(aD − 1),    s(P − dB − fD − gE),    s(Q − d − gD).

All are evaluated with the same strictly positive scale s. The appendix gives the formulas and the error estimates for fixed-point quadratic enclosures, including truncation, outward rounding and the removable singularities. The raw unit is 2^(−47), using signed 64-bit storage and signed 128-bit intermediates. In `Verifier::prove`, failure to certify a sign or a range precondition triggers subdivision. Both closed halves are checked. The only geometric exclusion is a strict lower bound vt>1. Each grid has 6,720 initial boxes including the 16 bands in √t.

| Input | Minimum 10^12 fb | Visits | Accepted | Outside | Maximum depth | Least raw lower bounds |
|---|---:|---:|---:|---:|---:|---|
| core | 28387309727 | 318440 | 162409 | 171 | 13 | 1644, 8876246, 140604 |
| upper | 140823988362 | 357938 | 182179 | 150 | 14 | 1973, 3285568, 121115 |

Each last-column entry is minimized separately across accepted boxes. Scales can differ between boxes. Only positivity is needed.

## Evidence and limitations

A relocated replay on December 29, 2026 took about eight seconds including compilation on arm64 macOS with Apple Clang 21 and CPython 3.14.10. The largest reported child peak was about 131 MiB. The same two outputs were obtained with undefined-behavior checks enabled. The arithmetic was developed as a separate integer verification of inequalities also checked using floating-point enclosures, sharing the multiplier data and the mathematical reduction. The replay here uses only the integer implementation. It establishes no cross-host replication or formal proof. AI tools contributed the mathematical argument, multipliers, programs, checking and exposition.
