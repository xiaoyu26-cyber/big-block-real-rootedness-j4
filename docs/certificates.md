# Proof obligations and expected results

The verifier checks the mathematical conditions on closed boxes, including their shared faces. Displayed maxima summarize individual strict interval tests. A second arithmetic backend reuses the parameter geometry and several formulas.

| Obligation | Inputs and verifier in checks/ | Acceptance test or expected count | Used by |
|---|---|---|---|
| F, coefficients and finite signs | data/roots.tsv.gz, finite_short.cpp, finite_all_lengths.cpp | 195,000 intervals, 390,000 strict signs through n = 1250; full-length construction also recomputes 1,248 boundary signs | Finite part of Theorem 1. Boundary signs are redundant. |
| S, right branch joins | seams.py | 200 closed a-boxes at b=1.8; positive denominator and mass < 1131 | N and V cover every point of the unbounded branch |
| N, active tilted contour | near.py | 150 b-boxes, 120 integration slabs on each side per box, strict normalized error < .927417 | First and subsequent active phase levels in this region |
| V1 and V2, scaled vertical chords | seams.py and chord.py | 30 and 100 parameter boxes, 128 integration slabs, error < .757 and < .384 | Other intermediate heights of the unbounded branch |
| V3, b approaching pi | far_geometry.py and far_scalars.py | Two closing heights; trigonometric rational bounds and directed total < .4894 | Uniform sign up to the end of the height range |
| M, root bracket and radial joins | middle.py | 300 × 12, two endpoint signs, negative derivative on bracket and convex hull of neighboring brackets | Continuation and ordering; join to R at a=4 |
| M, true contour error | middle.py | At least one proven admissible half-width in each box; 16,059 admissible among six per box, error < .379 | Active signs throughout the middle chart |
| R, radial branch and upper circle | circle_binary.cpp, circle_mpfi.cpp, data/radial.tsv.gz | 31,744 boxes per backend, all endpoint and angular predicates; shared faces at .032 and 4 | Continuation, choice of phase and all upper semicircle tails |
| R, scalar reduction | seams.py | q≤40 remainder < 2^-32, midpoint rotation remainder < 2^-45; total < .853 at m=1252 and decreasing | Bound for the true integral on R |
| E, regularized endpoint and second peak | endpoint.py | 80 curvature boxes, including 16 main-core boxes, 16 remote leaves; entire integral error < .772 | Continuation and sign on the smallest circles |
| E, terminal phase | endpoint.py | At a=40/m the phase passes the last required level; respective lower margins .279020, 1.064418, 1.849816, 2.635215 | First-hit root count in Section 9 |
| Integrity and diagnostics | SHA256SUMS, identities.py, rejection.py, endpoint.py | Symbolic identities, valid control and five rejected corruptions, strict failure of ordinary-arc bound at the competitor | Additional checks of implementation or reduction |

In the circle checks the cut interval [1.5,1.642] uses a loss of .0028. Outside the main core and this strip the loss is .0063. The archived method's binary and MPFI covers yield 65,989 / 777,606 and 37,851 / 563,075 core / remote angular leaves respectively, including 31,928 MPFI remote leaves within the strip. Adaptive leaf counts describe a run; covering inequalities supply the proof.

Read the chain in the other direction from the root count. Degree and endpoint signs combine with finite signs for the initial rows. For larger rows, S and the branch arguments in M, R and E give a single ordered path. N, V1–V3, M, R and E bound the normalized true integral wherever the phase hits a negative multiple of pi. E supplies the terminal level in every residue class. The intermediate value theorem then exhausts the degree without assuming monotonicity of the phase.
