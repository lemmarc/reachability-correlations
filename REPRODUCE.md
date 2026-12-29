# Reproduction

## Prerequisites

Use a clean POSIX environment with CPython 3.14.10, SymPy 1.14.0, mpmath 1.3.0, python-flint 0.9.0 with FLINT 3.6.0 and a C++20 compiler named `c++` with signed 128-bit integer support. See the [supplement guide](supplement/README.md) for split installations, temporary storage and memory. Review the sources and dependencies before execution. Run as an ordinary user. References to the root Python interpreter mean the interpreter for the project environment.

## Integrity

From the repository root, run `shasum -a 256 -c PUBLIC-MANIFEST.sha256` before rebuilding. Every listed file should pass.

## Reproduction steps

From the repository root run

~~~sh
set -eu
cd supplement
shasum -a 256 -c checksums.sha256
(cd central && shasum -a 256 -c checksums.sha256)
python3 -IB verify.py
~~~

For optional arithmetic checks and fault tests see the [full commands](supplement/README.md). The shorter joins check cannot establish the bounds.

To rebuild the documents, copy the two TeX sources and references.bib from manuscript/ and [cmex.py](scripts/cmex.py) into a separate empty directory. The reference build uses Tectonic 0.17.0 with a complete trusted cache, Latin Modern, Computer Modern, AMS fonts and pypdf 6.21.4. In that directory run

~~~sh
set -eu
export TZ=UTC SOURCE_DATE_EPOCH=1798502400
tectonic --only-cached --untrusted --keep-logs --keep-intermediates manuscript.tex
tectonic --only-cached --untrusted --keep-logs --keep-intermediates summary.tex
mv manuscript.pdf typeset.pdf
python3 -IB cmex.py typeset.pdf manuscript.pdf
~~~

The last step adds a Unicode map for the exact CMEX10 subset. If the encoding differs, inspect it separately. Use the TeX source for precise mathematical notation.

## Expected results and limits

Require zero exit status and the last line `PASS finite grid blocks derivatives profile central`. Expect 88 finite orders, 910 interpolation orders, 263 reciprocal rectangles, derivatives through order 90, five limiting root enclosures and 840 central cells. See the [verification record](supplement/VERIFICATION.md) for strict signs, coverage and common dependencies. The document build yields a 76-page article and a one-page summary. Different toolchains can change PDF bytes.

See [Verification and evidence](VERIFICATION.md) for the scope of these checks.
