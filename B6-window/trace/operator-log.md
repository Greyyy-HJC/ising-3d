# Laboratory record for the traceless critical Ising response
All times UTC on 2026-12-30. This record covers mathematical checks of the local draft. The cited public issue numbers refer to OpenRSI-Foundation/physics-commons.

## 05:17
Located the archived manuscript for [issue 13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269) with `find . -maxdepth 5 -iname 'proof.md' | grep -i 'ising'`. Established a separate directory `ising-anisotropy-A` for this investigation.

## 05:18–05:19
Read the public manuscript for [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269) and queried this GitHub repository for `"PC-627" in:title`, most recent first. The three most relevant neighbors were [#13613](https://github.com/OpenRSI-Foundation/physics-commons/issues/13613) on the covariance at two equal couplings, [#14049](https://github.com/OpenRSI-Foundation/physics-commons/issues/14049) on signed observables in boxes and [#14050](https://github.com/OpenRSI-Foundation/physics-commons/issues/14050) on integrated Hessians. None of those statements identifies a critical second variation under arbitrary inhomogeneous small fields. Read [#9194, regularity.md, eq. (1)](https://github.com/fykuang02/open-problem/blob/fe1f15ece885f732bf605f5b74fa7cd08e85752a/problems/PC-627/layer-comparison/regularity.md), including the ordered side. The uniform two-spin estimate extends to products of four spins by comparing connectivity partitions in the monotone Ising random-cluster coupling.

Inspected [Huang, Theorem 14.12, §§14.5.1–14.5.4](https://hexagonmath.org/pdf/2612.02399v2#page=76), via `sed -n '4855,5030p' huang.txt` on a text extraction. The theorem explicitly names coordinate reflections. The diagonal version needed for the local bond contrast is an additional hypothesis in this note until proved separately.

Two tests of the route from an exterior-mean estimate to a pressure expansion were made. First, truncate the conditional mean at fixed radius and use translation compactness of the tilted specifications, which gives a qualitative uniform expansion. Second, retain the full tilt and bound the residual by entropy. Balancing the errors R^(-1/2), R^3 m^(1/2), m R^6 and R m^(1/4) at R of order m^(-1/7) gives a quantitative exponent 1/14. Here m is the maximum norm of the perturbation.

## 05:20
First response proof preserved with `cp proof.md snapshots/01-operator.md`, SHA-256 `a54308ad4057f4984a98d72a8446fe1bbe331b2f607ccba299e0ed3643a87354`. It proves the stronger ℓ² gradient estimate by testing the tilted profile against arbitrary finite arrays. The exact cancellation μ_a[(D−f_R) exp(−Y)]=0 removes any differentiation under a conditional distribution.

## 05:21–05:22
Investigated replacing issue 9194 by the spin-even part of [Huang, Theorem 14.12](https://hexagonmath.org/pdf/2612.02399v2#page=76). The block-product test has norm of order the product of the two local ℓ² norms. For a guarded block of side R, conditioning on a distant exterior at scale S gives an O(R/S) relative change of its mean absolute scale. Stopping the conditional-centering decomposition at the distance to an arbitrary exterior bounds the additional boundary error in a tilt by O(m S²). Direct balancing gives 1/7. Telescoping the block product over all intermediate radii improves this to 1/6. Estimating all same-radius increments together by the global entropy yields the smaller error O(m R sqrt(S) + R/S) and suggests 2/9. A Hellinger bound with conditional second moments treats the innermost scale. The next snapshot spells out these checks.

## 05:23–05:24
A short route uses a weak relative-density estimate with any exponent δ>0, avoiding issue 9194 entirely. At S of order m^(-1/4), the conditional likelihood differs from one by O(m^(1/4)). At R of order m^(-δ/18), the product error multiplied by R³ is O(m^(δ/36)). This is snapshot 02. Snapshot 03 corrects a TeX typo in (8) and allows the more general input O(R^(-3/2−η)) for 0<η≤1/2, giving rate ηδ/18. For qualitative convergence, fixed-R compactness and uniqueness suffice. The pair-input variant remains available separately.

## 05:25–05:26
Ran `python3 check.py | tee check-output.txt`. Exact rational enumeration at q=5/4 on a periodic 2×2×2 graph verified the coupling conversion, projected means, conditional independence and local cancellation on every one of 256 configurations or their relevant conditional sums. At tilt 0.0025, the log-mgf remainder was 6.52e−9 and the gradient error norm was 1.66e−5. The root-density contrast divided by squared tilt was 4.82055. The program also tested 5,000 rational choices of the two exponents. This is a check of finite identities only.

Snapshot 04 derives pressure curvature and diffuse Gaussian limits and gives an actual marginal contrast for permutation-related couplings. It isolates the permutation-invariant component of a marginal, which is not differentiated by the argument. The signed marginal claim uses (11) for the local test class, a stronger assumption than (A) alone.

## 05:27–05:28
Snapshot 05 gives a separate sharper exponent under the stronger spin-even mixing assumption. Ran `sha256sum snapshots/*` to inventory the five mathematical snapshots. The short proof and its consequences are separate from the two optional rate variants.

## 05:28–05:31
Checked conditional local tilts on an annulus by differentiating their finite log moment generating functions. Conditioning the observed inner cube fixes the inner boundary. The same local centering identity applies off a buffer of width 2S. For λ=δ/1000 and α=δ/36, expanding the six error exponents after the volume factor gave the upper bounds −0.0075δ, −0.145δ, −0.669, −1.344, −0.015δ, −0.745. A separate test with a site-oscillation factor yields a variance bound for the quadratic term using (M) on distant products.

## 05:31–05:34
Drafted the spin-field stability statement, including the finite-window susceptibility, moments and joint Gaussian independence. Checked [Li, Mei and Xia, Proposition 1.3, (3.18) and (3.24)](https://arxiv.org/pdf/2612.27027v2#page=12) with `sed -n '700,728p;799,833p' onearm.txt` and [Chang, Liu, Ma and Xu, Theorem 2.11](https://hexagonmath.org/pdf/2612.02172v1#page=8) with `sed -n '440,466p' chang.txt`. For the pointwise pair test, remove terms near the two outer neighbor boundaries and condition the remaining critical tilt on both shell assignments. The normalized log-mgf error is uniformly small. Inner conditional projections are telescoped up to radius n^(1−θ) and controlled by the entropy tiling bound and the strict bubble power in (3.24). Snapshots 06 and 07 record these arguments.

## 05:35
The finite regression suite was rerun with `python3 check.py | diff -u check-output.txt -`. There were no differences. The checksum manifest now includes the spin and pointwise snapshots. These checks do not certify the infinite-volume arguments.
