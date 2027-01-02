# Reachability Correlations in Random Digraphs

[![Repository version](https://img.shields.io/badge/Version-v3.0.0-blue?style=flat-square)](https://github.com/lemmarc/reachability-correlations/releases/tag/v3.0.0) · [![Academic status](https://img.shields.io/badge/Status-Preprint-grey?style=flat-square)](CITATIONS.md)

If a message reaches a relay, does that make a path onward more likely? The answer can reverse three times on a large complete graph. On a planar network with at most four neighbors per vertex, it can reverse as many times as we choose.

**Paper I** explains how competing routes control these reversals. **Paper II** follows the transition from directed to undirected behavior as opposite arrows become more likely to occur together. **Paper III** shows how one calculation can cover many graph sizes.

**Earlier results.** Blake Stone obtained the exclusive supercritical coefficient, a crossing on that scale and the sparse negative law before our first edition. See [prior work](PAPER-I/PRIOR-ART.md) for the original manuscripts and the distinction between locating a crossing and proving its rank. The complete sign proof still needs the separate v1.0.0 archive.

## Main Results

### Paper I

Orient each retained edge independently and uniformly at retention probability $p$. For three distinct labels, consider the covariance of reaching the relay and continuing to the destination. On the complete graph it starts negative and has zero, one or three interior zeros for $n=3,4$, $5\le n\le26$ or $n\ge27$, respectively. All are simple. On a planar series-parallel graph of maximum degree four, one can instead prescribe either initial sign and any finite list of pairwise disjoint open intervals in $(0,1)$. There is exactly one simple zero in each and no further zero for $0<p\le1$.

### Paper II

Give each direction marginal $c/n$ on independent unordered pairs and write $\alpha$ for the conditional chance of the reverse arrow. For $c=1+\lambda n^{-1/3}$ at fixed real drift, the exclusive covariance limit on the $n^{4/3}$ scale persists exactly when $\alpha\to0$. The leading undirected answer emerges exactly when $n^{1/3}(1-\alpha)\to0$. At a finite limiting scaled gap, directed connections between critical components determine the limit. As the scaled gap diverges, rescaling the set of possible relays recovers the joint first-passage law.

### Paper III

A deterministic algorithm approximates the probabilities that specified vertices belong to the root’s strong component or that a terminal connection succeeds with each specified vertex on some walk between the terminals in uniformly oriented $G(n,2c/n)$. These probabilities average over the random graph and its orientation. For integers $M,C\ge1$, $b\ge2$, $r\ge0$, put $N=M^3$. Rational polynomials cover all $N\le n\le2N$ with $n\ge\max(5033,r+2)$, $1\le c\le3/2$ and $(c-1)n^{1/3}\le C$. For up to $r$ marks, values admit relative error $2^{-b}$ with extra precision. Absolute errors in the first and second $c$ derivatives at fixed order, scaled by $n$ and $n^{2/3}$ respectively, are at most $2^{-b}$. Bit cost is polynomial in $\log(2N)+C^3+b+r$. The cost counts $C,b,r$ by numerical value. The general algorithm has no implementation in this collection.

## Papers

| Paper | Title | Resources |
| --- | --- | --- |
| [I](PAPER-I/README.md) | Sign Changes of Reachability Covariance in Random Orientations | [PDF](PAPER-I/manuscript/manuscript.pdf) · [Summary](PAPER-I/manuscript/summary.pdf) · [Source](PAPER-I/manuscript/manuscript.tex) · [BibTeX](PAPER-I/CITATION.bib) |
| [II](PAPER-II/README.md) | Reciprocity and Reachability Covariance in Random Digraphs | [PDF](PAPER-II/manuscript/manuscript.pdf) · [Summary](PAPER-II/manuscript/summary.pdf) · [Source](PAPER-II/manuscript/manuscript.tex) · [BibTeX](PAPER-II/CITATION.bib) |
| [III](PAPER-III/README.md) | Approximating Marked Reachability Across Critical Graph Orders | [PDF](PAPER-III/manuscript/manuscript.pdf) · [Summary](PAPER-III/manuscript/summary.pdf) · [Source](PAPER-III/manuscript/manuscript.tex) · [BibTeX](PAPER-III/CITATION.bib) |

## Scope and Limitations

Counting zeros differs from counting stationary points. When opposite arcs cannot coexist on a pair, four simple turns are proved for orders 26 through 90 and for all sufficiently large orders. The claim for every order from 26 remains open. Paper III proves a complexity bound. Its examples illustrate individual steps and give no evidence of practical speed across the full range.

## Verification and Reproducibility

The papers give mathematical proofs. See Paper II and Paper III for the code and recorded output used in the computational checks.

[Verification](VERIFICATION.md) · [Reproduction](REPRODUCE.md) · [Checksums](PUBLIC-MANIFEST.sha256) · [Prior work](PRIOR-ART.md)

## Formal Verification

Not formalized.

## Citation

Cite each paper by its own edition. [Citation guide](CITATIONS.md)

## Licensing

No additional reuse license is granted for the manuscripts and their editable sources. Applicable research software is licensed under the Apache License 2.0. File-specific terms take precedence for `PAPER-II/verification/code/limiting.py` (Apache License 2.0) and `PAPER-II/verification/results/limiting.txt` (Excluded from project grants). [Full licensing guide](LICENSING.md)

## Contributions and AI Use

See [contributions and review limitations](AI-DISCLOSURE.md) for human responsibility, AI contributions and the scope of the checks.

## Contact

Research inquiries · [research@lemmarc.org](mailto:research@lemmarc.org)  
Corrections and attribution · [corrections@lemmarc.org](mailto:corrections@lemmarc.org)
