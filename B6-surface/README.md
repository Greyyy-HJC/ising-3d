# Critical local response, correlations and detection on layers

[50-page manuscript](proof.pdf) · [Main statements](overview.md) · [Research and verification log](log.md) · [Physics Commons B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/)

We study the zero-field nearest-neighbor cubic model near the isotropic critical point. Change all directional couplings by a vector $h$ with zero sum and length $m$. The reference law is critical. The perturbed Gibbs law is allowed to be any translation-invariant one, with the spin symmetry qualification below. The following are proposed results for review.

| Question | Conclusion | Location |
| --- | --- | --- |
| How much can a positive even spin product change? | For each fixed even order $k$, the relative error is at most $C_k mn$ on $Q_n$ for $mn\le c_k$, including unequal distances and repeated marks. | [K4](multiples.md) |
| Is the critical marginal actually differentiable? | Every spin-even local test has a derivative on the traceless plane with a power remainder. This gives the derivative of every atom in the free or symmetrized state, including the permutation-invariant part. | [R4 and R9](response.md) |
| When can a sample distinguish two coupling shapes? | On $j$ separated layers of thickness three, total variation tends to zero exactly when $m n\sqrt j\to0$ and to one exactly when $m n\sqrt j\to\infty$. At fixed positive parameter it stays away from both extremes. | [Lower bound](detection.md) · [Upper bound and converses](endpoint.md) |
| What is the information at criticality? | Fisher information is of order $j n^2$ on these layers in the free state. The actual full-cube score has information $\kappa|Q_n|+O(n^2)$, using #13269. | [R9–R11](response.md) |
| What happens on the whole cube? | A marginal likelihood formula in $L^1$ for $mn\to0$, with error $O(mn)$ for spin-flip invariant states. The pressure has a cubic remainder. | [14](likelihood.md) · [15–18](endpoint.md) · [R11](response.md) |

For example at $m=n^{-5/4}$, tests using the full configuration have vanishing error, while every fixed even correlation changes by a relative $O_k(n^{-1/4})$. This does not settle equality of exponents at two distinct fixed critical shapes. We give a sufficient range for spin stability, with no matching instability claim for the spin products.

## Reading the proof

The main argument uses three estimates at the isotropic point only. They concern the boundary prediction of a traceless local bond contrast (A), spin-even conditional means (E), and ordinary relative mixing (M).

1. [Interpolation](interpolation.md) proves (2) with different stopping radii in one tilted measure. The critical half-variance is retained through the scale changes. [Entropy](entropy.md) subtracts the information in the hidden sites. Its clearance weights make the error proportional to the observed surface up to logarithms.
2. [Detection](detection.md) and [likelihood](likelihood.md) give two applications. [Removal of logarithms](endpoint.md) uses (A+) and (E+) to replace the preliminary parameter $m n(1+\log_2 n)^{1+q}$ by $mn$ everywhere. For the two threshold equivalences see (13) and (17)–(19).
3. [Local response](response.md) sums spin-even shell increments, estimates the boundary part of the score, and identifies the actual derivative. [Pairs](pairs.md) compares conditional spin predictions in mean square. [All fixed orders](multiples.md) uses a gap between distance scales and the finite-range one-arm argument. The final linear bound uses (R3) only for spin-even products of predictions.
4. For a check of the spatial inputs, read [bubble](bubble.md), then §2 alone of [initial mixing](initial.md), then [one arm](arm.md). The separator in §2 needs the pair floor and the zero-field fourth moment bound. It is independent of the one-arm estimate. The finite-range version of the one-arm proof is applied to the changed model only **after** the free-state pair comparison.
5. The remaining [initial mixing](initial.md), [recursive mixing](optimal.md) and [diagonal reflection](diagonal.md) arguments give the preliminary version with logarithms. The [collinear-test proof](strict.md) uses the bubble note and the four-colour count in §1 of the one-arm note. It gives the strict ratio required for [the two improved powers](improved.md), hence the stronger results. The main argument uses (1)–(19). Equation numbers in the critical-input chapters are local.

## Provenance and scope

This is a follow-up to [#14757](https://github.com/OpenRSI-Foundation/physics-commons/issues/14757) and [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269). We reproduce the earlier initial mixing and diagonal proofs with updated references. The first paper treated a smaller range near $n^{-3/2}$, took the spatial estimates as preprint inputs and left the permutation average of a fixed marginal undifferentiated.

The bubble estimate, strict scale powers and four-colour argument are due to [T. C. Huang](https://hexagonmath.org/pdf/2612.02399v2). The one-arm estimate and entropy separator are due to [Li, Mei and Xia](https://arxiv.org/pdf/2612.27027v2). We supply the reductions used here, including a proof of the strict gain by a harmonic barrier for three collinear test regions. The chapters specify the remaining inputs from [Aizenman, Duminil-Copin and Sidoravicius](https://arxiv.org/pdf/1311.1937), [Aizenman and Duminil-Copin](https://arxiv.org/pdf/1912.07973) and [Ding, Song and Sun](https://arxiv.org/pdf/2107.09243), together with classical ferromagnetic inequalities. No claim is made to have checked other parts of the recent preprints.

## Verification

Run from the repository root.

~~~sh
python3 -I -B verify.py
sha256sum --quiet -c SHA256SUMS
bash typeset/followups.sh B6-surface
~~~

The PDF rebuild needs Pandoc and pdfLaTeX and can change metadata. The five finite programs in this directory use only the standard library. The public [record](trace/) includes the outputs and selected drafts. Infinite-volume, asymptotic and mathematical claims require independent review.
