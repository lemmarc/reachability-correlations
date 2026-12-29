# Verification supplement

*Sign changes and stationary points of reachability covariance in random orientations* · Version 1.0.0 · December 29, 2026

[Proof map](VERIFICATION.md) · [Stationary points](stationary/README.md) · [Central slope](central/README.md)

For distinct vertices a, s, b, let Δ be the covariance of the events that a reaches s and s reaches b. Every unordered pair independently has three states with probabilities 1−p, p/2, p/2 for absence and the two single orientations. The paper counts the interior zeros of Δ for every integer n≥3. It also counts the interior zeros of its derivative through order 90 and studies its shape at larger orders. The [proof map](VERIFICATION.md) separates the calculations from their analytic consequences.

## Reproduction

The supplement works in isolation. Use a clean POSIX directory, a private executable temporary directory and a trusted C++20 compiler named `c++` supporting signed 128-bit integers. The reference run used macOS arm64, Apple Clang 21, CPython 3.14.10, SymPy 1.14.0, mpmath 1.3.0 and python-flint 0.9.0 with FLINT 3.6.0. Use reviewed installations and keep assertions enabled. A single Python installation with these dependencies suffices. For split installations, run the driver with the interpreter containing SymPy and export `BALL` as the absolute path of the interpreter containing python-flint.

Review the code, compiler, local dependencies and inventories before execution. No network or pre-existing build products are needed. From the supplement root, run

~~~sh
set -eu
shasum -a 256 -c checksums.sha256
(cd central && shasum -a 256 -c checksums.sha256)
python3 -IB verify.py
~~~

Require exit status zero and the exact final line

~~~text
PASS finite grid blocks derivatives profile central
~~~

The [driver](verify.py) runs six jobs with up to three concurrent workers. Each job checks arithmetic before reporting completion. The driver checks all expected child reports, all required stages and the derivative and profile transcripts. The central component checks the two grids, the C++ source and the full output of both compiled programs. A nonzero exit, missing completion, changed transcript, failed inventory, unresolved bound or inconclusive sign requires investigation. Timings, process memory, log order and diagnostic stderr may vary.

Keep other files, including transcripts and bytecode, outside the supplement. The driver checks the inventory before and after the run and pins the arithmetic files separately. The central directory has its own inventory. Hashes detect changes relative to trusted copies. A substituted program could print plausible output, so successful execution still depends on reviewing the sources and the execution environment.

## Work and resources

The full run took about 270 seconds on one host. Allow at least 4 GiB of free memory beyond the operating system for the parallel jobs. Observed peaks below are per-process high-water marks in macOS bytes, rounded up to whole MiB. They do not measure aggregate memory. The last three peaks were measured on individual repeats. No runtime or memory limit is implied for other systems.

| Job | Verified scope | Seconds | Peak MiB |
|---|---|---:|---:|
| finite | 88 orders, 214 simple zeros, 243,024 comparison coefficients, half-density bound, 422 dense signs, scalar estimates | 219.90 | 1,311 |
| grid | 910 orders, 3,132 angular nodes, 783,551 values, 48,844 groups | 269.50 | 192 |
| blocks | Positive bands, 2,130 stopped-moment cells, tail estimate, 263 reciprocal rectangles and joins | 69.83 | 46 |
| derivatives | 88 derivative polynomials, endpoint coefficients, exact probes and bracket positions | 89.97 | 1,030 |
| profile | Three infinite sign sequences, five simple roots and their images | 1.85 | 19 |
| central | Two grids, 840 cells, 676,378 visits, 344,588 accepted leaves and 321 exterior leaves | 10.73 | 131 |

The original [sign driver](replay.py) accepts `finite`, `grid` and `blocks` separately. Its `joins` argument checks selected finite and reciprocal geometry only. That shortcut can accept stale margins and shifted brackets and omits the positive-band proof. Use the six-job command for the full result.

## Additional checks

The following diagnostics are optional. For split installations, use the FLINT interpreter for `grid/mutations.py` and `polynomial/alternate.py`. Run each command from the supplement root. Inspect [the exact verifier](exact/README.md) before compiling its helper. The three-worker modular calculation took about 195 seconds with a reported child peak of about 1.46 GiB. The separate [decimal reconstruction](grid/README.md) adds about 12 minutes with four workers. Both figures come from earlier runs of those unchanged programs.

~~~sh
set -eu
python3 -IB negative.py
python3 -IB grid/mutations.py
python3 -ISB exact/mutations.py
python3 -ISB central/negative.py
python3 -ISB exact/verify.py 3
python3 -IB polynomial/alternate.py 90
python3 -IB dense/independent.py
python3 -IB blocks/LOW/direct.py
python3 -IB blocks/CRITICAL/second.py
python3 -IB blocks/bounds.py
python3 -IB blocks/decimal_check.py
~~~

Require rejection of all 24 targeted sign corruptions and all 19 central-slope corruptions. For the arithmetic checks require successful exits, the same polynomial totals, all dense probes passed, positive gaps in every low, central and clock band, Taylor bound below 10^−10, coverage True for stopped moments, zero coverage failures for upper blocks and all 99 pair rows. The decimal driver makes temporary copies of three calculations with a different interval library. These programs share some mathematical identities and inputs with the primary check. See [Verification and evidence](VERIFICATION.md) for scope and dependence.
