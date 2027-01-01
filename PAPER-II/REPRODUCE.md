# Reproduction

## Prerequisites

Use Bash with cmp and CPython 3.14.10. Set P to the absolute path of the interpreter with SymPy 1.14.0 and F to the absolute path of the interpreter with python-flint 0.9.0 (FLINT 3.6.0). They can be the same executable. Keep assertions enabled and the code directory intact for sibling imports.

## Integrity

From the component root, run `shasum -a 256 -c SHA256SUMS.txt` before rebuilding. Every listed file should pass.

## Reproduction steps

From this component root compare every complete output before checking margins. The last command reads the reference transcripts after comparison, equivalent to passing freshly saved identical streams. The default precision does not reproduce all intervals.

~~~bash
set -eo pipefail
for n in coeff recheck_profile move_checks limiting
do
    env -i "$P" -IB "verification/code/$n.py" | cmp - "verification/results/$n.txt"
done
for n in ordinary lower tail
do
    env -i BITS=128 "$F" -EBsu "verification/code/$n.py" | cmp - "verification/results/$n.txt"
done
for n in positive negative
do
    env -i "$F" -IBu "verification/code/$n.py" | cmp - "verification/results/$n.txt"
done
env -i "$P" -IB verification/code/margins.py verification/results | cmp - verification/results/margins.txt
~~~

For a reading copy, copy manuscript.tex, summary.tex and references.bib from the manuscript directory into a fresh directory. With Tectonic 0.17.0 and a populated v33 cache, run `tectonic --only-cached manuscript.tex` and `tectonic --only-cached summary.tex` there. Compare the text, numbering and links. The distributed PDFs also use a fixed build timestamp and font character maps. A local compilation can differ in bytes.

## Expected results and limits

All ten comparisons should exit zero with no differences. Check all eleven strict margins using the printed radii. Program assertions alone are insufficient. The limiting pair is historical. The analytic estimates in the text are essential.

See [Verification and evidence](VERIFICATION.md) for the scope of these checks.

## Historical materials

Download the [original v1.0.0 archive](https://github.com/lemmarc/reachability-correlations/releases/download/v1.0.0/reachability-correlations-1.0.0.zip). Verify SHA-256 `6e2e53c0fdeb012cc21258ebced019ce9814f28b482d4396f8a192c202c7f93b` and extract the complete archive separately. Preserve its paths and original licensing terms.

For repository v2.0.0, Original Sections 2, 7–11 and 14–16 — Consult the exclusive expansion, derivative and exterior estimates used in the eventual shape argument.

For repository v2.0.0, Original verification item 10 and Section 15.1 — Compare the original limiting pair with the identical program and output in this component. Use the commands above for replay.
