# Reproduction

## Prerequisites

Use the separate archive below, POSIX, CPython 3.14.10, SymPy 1.14.0, mpmath 1.3.0, python-flint 0.9.0 with FLINT 3.6.0, a C++20 compiler supporting signed 128-bit integers and a private executable temporary directory. Allow at least 4 GiB free. Keep assertions enabled.

## Integrity

From the component root, run `shasum -a 256 -c SHA256SUMS.txt` before rebuilding. Every listed file should pass.

## Reproduction steps

Follow the historical procedure below for the proof calculations. Keep the two extractions separate.

For a reading copy, copy manuscript.tex, summary.tex and references.bib from the manuscript directory into a fresh directory. With Tectonic 0.17.0 and a populated v33 cache, run `tectonic --only-cached manuscript.tex` and `tectonic --only-cached summary.tex` there. Compare the text, numbering and links. The distributed PDFs also use a fixed build timestamp and font character maps. A local compilation can differ in bytes.

## Expected results and limits

Require all six jobs and their child checks to finish successfully, including the final PASS. Check the 422 dense signs separately. Appendix M locates the proof inputs. A partial join check cannot replace the full replay.

See [Verification and evidence](VERIFICATION.md) for the scope of these checks.

## Historical materials

Download the [original v1.0.0 archive](https://github.com/lemmarc/reachability-correlations/releases/download/v1.0.0/reachability-correlations-1.0.0.zip). Verify SHA-256 `6e2e53c0fdeb012cc21258ebced019ce9814f28b482d4396f8a192c202c7f93b` and extract the complete archive separately. Preserve its paths and original licensing terms.

For repository v2.0.0, Original verification items 1–11 and the current Appendix M — Follow the original REPRODUCE.md from the extracted reachability-correlations directory. Check its root manifest and both supplement manifests. Run the complete six-job driver from the old supplement directory and also run the independent dense check in the additional checks of its README.

For repository v2.0.0, Original Sections 1–8 and 10–14 and Appendices A–K — Compare the sign proof, interval estimates and derivative witnesses with this revision.
