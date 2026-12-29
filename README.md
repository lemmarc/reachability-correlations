# Sign changes and stationary points of reachability covariance in random orientations

**Lemmarc · Repository version 1.0.0**

If a can reach s along a directed path, does that make it more likely that s can reach b? The two paths can share edges, but they cannot use an edge in opposite directions. As the graph gets denser, the effect can change sign three times.

Take three distinct vertices a, s and b among n vertices. Each pair independently receives no edge with probability 1−p or one of the two directions with probability p/2 each. We study the covariance of the two reachability events as p increases from 0 to 1.

## Main results

**Every interior zero is simple.** We prove that the covariance has no interior zero for 3 or 4 vertices, exactly one for 5 through 26 and exactly three for every n ≥ 27. The second local minimum is positive at 26 and negative at 27. As it falls below zero, two new crossings appear.

**Which crossing is second?** Alm, Janson and Linusson predicted the transition at 27 and estimated the second crossing near 7.5/n. We exclude every intervening zero, including tangencies, and prove that the second crossing satisfies p₂(n) = C/n + O(n⁻²), where 7.5122379010 < C < 7.5122379014.

The covariance is negative for large n when p is comparable to (log n)/n. For all sufficiently large n, the global maximum and minimum are each unique and nondegenerate. We also derive a critical scaling limit and bound its slope.

**Stationary points.** We count one for orders 3–5, two for 6–25 and four for 26–90, all in the interior. Whether there are exactly four simple stationary points for every n ≥ 26 remains open.

## Reading materials

[Preprint](manuscript/manuscript.pdf) · [One-page summary](manuscript/summary.pdf) · [LaTeX source](manuscript/manuscript.tex) · [References](manuscript/references.bib)

Public manuscript and sources, with no additional reuse license.

## Evidence and scope

The proof combines component decompositions and uniform estimates with exact polynomial calculations and rigorous interval bounds. The six computational checks establish the arithmetic used in the proof. The passage to all orders also requires the analytic arguments in the paper.

[Verification](VERIFICATION.md) · [Reproduction](REPRODUCE.md) · [Prior work](PRIOR-ART.md) · [Checksums](PUBLIC-MANIFEST.sha256)

Preprint without external human peer review. [Contributions and AI use](AI-DISCLOSURE.md)

## Citation and reuse

- Lemmarc. *Sign changes and stationary points of reachability covariance in random orientations*. Preprint, version 1.0.0, December 29, 2026. [BibTeX](CITATION.bib)

[Citation records](CITATIONS.md) · [Licensing and attribution](LICENSING.md) · [Software citation](CITATION.cff)

Research inquiries go to [research@lemmarc.org](mailto:research@lemmarc.org). Send mathematical corrections and attribution reports to [corrections@lemmarc.org](mailto:corrections@lemmarc.org).
