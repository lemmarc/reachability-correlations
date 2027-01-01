# Verification and evidence

A search from one vertex sees the same distribution whether opposite arcs are forbidden or drawn independently. Can two successive searches tell the difference? A two-cycle can change which vertices communicate in both directions, even when every arc keeps its marginal probability.

Theorem 1.1 uses a computer-assisted proof. Sections 4 and 5 and Appendices A and B bound the real slope. Compare [negative](verification/code/negative.py), [positive](verification/code/positive.py), the large-drift bounds and [strict margins](verification/code/margins.py) with the full [margin report](verification/results/margins.txt). The moving estimate also needs a separate analytic argument.

The proofs have not been formally verified in a proof assistant.
