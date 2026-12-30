# Checking the critical spatial inputs to PC-627

## 2026-12-30 15:53–15:55 UTC

Read the public submission [#14757](https://github.com/OpenRSI-Foundation/physics-commons/issues/14757), its Appendix B and the individual-pair argument. Its one-arm step uses Li, Mei and Xia, Proposition 1.3. The bubble bound is also used directly to sum the cost of replacing individual spins by conditional means. Inspected [Huang, chapters 3–5](https://hexagonmath.org/pdf/2612.02399v2#page=19), especially the one-sided prediction inequality, the lower comparison with deletion of a thick separator, and the upper fourth-cumulant estimate. The task is to reduce these to checked finite identities and established spatial bounds.

The upper normalized fourth bound suffices for the bubble contradiction. The four-color lower bound and the convergence theorem for the whole spin field are unnecessary. For the prediction error only the coincident-mark version of the excursion estimate is needed. Finite-volume control of fixed-radius neighborhoods before taking exhaustion may avoid all infinite-volume current convergence issues.

## 2026-12-30 15:57 UTC

Verified the required hypotheses in Aizenman–Duminil-Copin, §5, Aizenman–Duminil-Copin–Sidoravicius, Corollary 1.5, and Ding–Song–Sun, Corollary 1.3. Restoring a surrounding cube boundary to the truncated current component bounds the full loss from above. All lower bounds then involve only a fixed finite set of pair correlations before exhaustion. For radiality, direct reflection-positive half-space operator powers give complex interpolation on either axial or diagonal grids. The moments of a scaling field need never be constructed.

## 2026-12-30 15:59 UTC

Wrote the prediction, one-plane exponent gain, finite switching and fourth-cumulant sections. Checked the coefficient $2/3$ in the deletion lower bound against the three labelled pairings, and the single-power bubble factor by using the same radius in both moments of the visit count. The finite-boundary truncation keeps every denominator on a fixed compact set before exhaustion.

## 2026-12-30 16:01 UTC

Completed the verification in bubble.md. The second comparison uses the change of variables to the sum and difference of two replicas. Checking the marked component in the difference variables gives the multiplicity $2^{m-|C|+1}$, including when both marks coincide. The folded excursion count preserves the first reachable plane point and gives an injective allocation map. The one-variable spectral bound on the pair is enough for the spherical averaging step. The source of these arguments is the linked Huang preprint, and the note makes no priority claim for the bubble bound.

## 2026-12-30 16:04 UTC

Added check_bubble.py and its expected stdout check_bubble.txt. The first development run stopped in the subset enumerator. Corrected the submask recurrence to use the fixed full mask, then reran the exact comparisons, including the contracted second-moment inequality (9). All passed. Replay took about one second, using only standard-library rational arithmetic. A six-site ladder with nonuniform couplings is evaluated by both direct spin weights and independently summed current occupancies. The check covers the predictor by enumerating its active sets, erasure moments, two replicas, the fourth-order derivative, mixed misses, the single-current choice and the folded half-plane bound. It does not test the continuum limit or certify the asymptotic claim.

## 2026-12-30 16:09 UTC

Studied Huang §5.3 for the possible stronger two-point estimate. The monotonicity of $t k(t)$ for the radial limiting kernel follows directly from transverse Gaussian smearing and reflection positivity. The extra analytic input in the preprint can be bypassed for the four-point argument. Keep three positive smears in small balls along one coordinate line. The fourth position can be separated by a coordinate plane from this whole thin box everywhere outside it. The normalized fourth cumulant in that position is uniformly bounded by using the best of the three pairing upper bounds. A line-potential barrier gives a uniform contradiction to the lower bound from the four-colour count. This can be done at a fixed small smearing radius, with no exchange of shrinking-support and lattice limits.

## 2026-12-30 16:12 UTC

The optional extension strict.md now contains the collinear-test argument and the strict scale improvement. Verified the normalization $R^{-12}A_R^{-2}$ of the smeared fourth cumulant, the reflection norm against a product of three fixed tests, and the shell bound by the elementary potential of a shortened line segment. Its last section reuses the entropy separator and the two-copy step of optimal.md. The improved outer assignment bound changes the mixing iteration to $d\mapsto 2d(1+\epsilon)/(2d+1+\epsilon)$, which crosses $1/2$ in finitely many steps. In the diagonal estimate each of the reflected spin norm and the symmetric-system plus mean gains $R^{-\epsilon/2}$. Together the two strict powers make the dyadic corrections summable at the surface scale.
