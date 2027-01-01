# Reproduction

## Prerequisites

Use Bash with cmp. Set P to the absolute path of CPython 3.14.10. Only the standard library is needed.

## Integrity

From the component root, run `shasum -a 256 -c SHA256SUMS.txt` before rebuilding. Every listed file should pass.

## Reproduction steps

From this component root run

~~~bash
set -eo pipefail
env -i "$P" -ISB verification/code/examples.py | cmp - verification/results/examples.txt
~~~

For a reading copy, copy manuscript.tex, summary.tex and references.bib from the manuscript directory into a fresh directory. With Tectonic 0.17.0 and a populated v33 cache, run `tectonic --only-cached manuscript.tex` and `tectonic --only-cached summary.tex` there. Compare the text, numbering and links. The distributed PDFs also use a fixed build timestamp and font character maps. A local compilation can differ in bytes.

## Expected results and limits

Expect zero exit and no differences. Check Section 8 for the three-vertex enumeration and the truncated fit at order 20. These examples do not test the general algorithm or its asymptotic runtime.

See [Verification and evidence](VERIFICATION.md) for the scope of these checks.

## Historical materials

Download the [original v1.0.0 archive](https://github.com/lemmarc/reachability-correlations/releases/download/v1.0.0/reachability-correlations-1.0.0.zip). Verify SHA-256 `6e2e53c0fdeb012cc21258ebced019ce9814f28b482d4396f8a192c202c7f93b` and extract the complete archive separately. Preserve its paths and original licensing terms.

For repository v2.0.0, Original Section 2 and Appendix L — Compare the search identity and single-mark cut calculation. No original numerical grid is required.
