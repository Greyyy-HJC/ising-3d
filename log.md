# Research and verification record

29 December 2026 UTC. This is a retrospective record of the work done with OpenAI Codex. It is a summary of sources, derivations and checks. It does not contain a full session trajectory.

## Scope

The starting point was the [3D Ising collection](https://openrsi.foundation/openrsi-physics/ising-3d/). The four candidate contributions were developed in parallel. We compared the block summaries with recent individual issues and public preprints. No numerical fit to the Monte Carlo critical point or bootstrap data was used. These documents do not claim a complete solution of the 3D Ising model or an exhaustive prior-art search.

## B5

Compared the delayed reflection-positive kernels and fixed-support estimates of [#8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668). The direct Fourier argument initially requires summability. Its removal uses a positive massive Green kernel at strictly positive reflected separation, a uniform bound, a limit giving summable decay, and a second application to the original kernel. The finite checks include odd diagonal layers, the negative signs possible there, smoothing moments and the signed fold. A separate read-through checked the parity normalization, the record-scale absorption and the support dependence.

## B6

Compared the two extremal derivative problems in [#8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666). The FK upper test conditions all edges of one orientation to be closed. The spin lower argument uses current bridges, contact control and two marked images for each plaquette orientation. The detour inverse needs a guard against competing interpretations. Enumeration without the guard exhibited collisions. A separate read-through checked the path replacement and the insertion for arbitrarily small coupling ratios.

## P3

Compared [Tzu Chen Huang's counting argument](https://hexagonmath.org/pdf/2612.01421v1) and [Xiao Huang's quantitative implementation](https://github.com/OpenRSI-Foundation/physics-commons/issues/8961). An initial block third-moment estimate gave a smaller loss at the first transport only. Keeping the disconnected exterior after a second switch led to the pointwise estimate in (3a), which also applies to the second transport. The checker sums current multiplicities exactly by parity and occupancy, then compares with direct spin sums on every needed induced complement. The stronger version was retested, including repeated labels, the tree estimate and both scalar budgets. We did not re-establish the full upstream spatial or magnetic estimates.

## N8

First reproduced [#10616](https://github.com/OpenRSI-Foundation/physics-commons/issues/10616), including all 19 comparison graphs and 18 rejection tests. A free 120-site box restricted the maximization in the susceptibility bound. A search outside Physics Commons identified the stronger public lower and upper proposals [#398130](https://github.com/lefttosolve2/open-math-agents/pull/398130) and [#398135](https://github.com/lefttosolve2/open-math-agents/pull/398135). Their programs were replayed unchanged. The second calculation retained the shell contribution in the newer lower proposal, bounded the denominator first by pinning layer three and then layer four, and used a larger finite cylinder with interval endpoints. The shell fractions were cross-checked by direct sums over all 262,144 words modulo three primes. That first version retained the arithmetic hypotheses of the newer upstream lower certificate. The upper endpoint is credited to its original proposer.

A follow-up used all of the fourth and fifth layers and pinned the sixth for the upper comparison. Two elimination orders were run and six sample masses were separately computed with unbounded integers. Combining the numerator and denominator in the character basis before applying monotonicity improved the correction from 278971 to 314168. The original 27 signed comparison graphs were also replayed with integer dyadics using the kernel included with #10616. The final sign check is a rational inequality independent of the algorithm used to propose the ratio. The version based on the cylinder is retained for comparison.

## Reproduction files

The root verifier compares outputs against the checked-in logs. The two Hübner scripts have separate replay logs. The earlier exact/interval branch has an independent replay log which was compared byte for byte with the original. The proof PDFs were generated from the adjacent Markdown manuscripts and inspected for layout. Numerical tests and internal review do not replace external mathematical review.

## B6-critical

See the [critical anisotropy research record](B6-critical/log.md) for the separate pressure and information estimates.

## P3-moments

The [P3 follow-up](P3-moments/) treats high moments of spatial averages. The finite odd-visit estimate bounds products for separated marks. A cube induction controls concentrated mass. Applying the argument again to two independent components uses a spatial exponent of $47/16$, just below 3. A sequential separation estimate improves the dependence on the moment order. The finite tests include odd visits of orders 3, 5 and 7, transport checks, geometric samples and scalar budgets. The slow-growth implication, spatial estimates and magnetic stability result attributed to Huang remain inputs. This is an extension of [#13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267).
