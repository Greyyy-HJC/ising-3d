# Detectable anisotropy with stable spin correlations

[Complete manuscript, 21 pages](proof.pdf) · [Main theorem](overview.md) · [Pointwise proof](pointwise.md) · [Research record](log.md) · [Earlier result #13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269)

Jinchen He · Fermilab · Physics Commons [3D Ising B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) · PC-627

Start at the isotropic critical point and perturb all three couplings by $h$ with $\sum_i h_i=0$. Under the stated critical scale estimates, for some $\lambda_*,b>0$ all raw two-point functions at distances up to $n$ change by at most $O(n^{-b})$ **in relative terms** when $|h|\le C_* n^{-3/2+\lambda_*}$. But for $\sqrt{|Q_n|}|h|\to\infty$ the two laws on the full window have total variation distance tending to one. For bounded local parameters we identify the limiting Gaussian experiment.

The perturbation goes to zero. Universality at fixed distinct coupling ratios remains open. The proof uses the two-point, one-arm and bubble estimates set out in [Appendix B](mixing.md). The latter input comes from recent preprints and has not been independently verified here.

## Reading the proof

| Part | What to check |
| --- | --- |
| [Overview](overview.md) | Model, scale inputs, main conclusion |
| [Operator](proof.md), (1)–(9) | Dyadic conditional centering, subgaussian estimate, uniform response to a spatially varying perturbation |
| [Consequences](consequences.md), (10)–(13) | Pressure at criticality, Gaussian limits and permutation contrasts of fixed marginals |
| [Window likelihood](experiment.md), (14)–(19) | Conditional tilts in a guarded cube and annulus, entropy per site, likelihood of the genuine infinite-volume marginal |
| [Spin tests](spin.md), (20)–(24) | Stability of smeared spin moments and independence from the integrated Gaussian contrast |
| [Pointwise pairs](pointwise.md), (25)–(32) | Uniform total variation bound on two shells followed by a dyadic replacement down to individual spins |
| [Appendix A](exterior.md) | Diagonal reflection estimate (D) implies (A) with $\eta=1/2$ |
| [Appendix B](mixing.md) | Derivation of (M) from scale inputs by entropy and a choice of separating shell |

The [operator file](proof.md) is one chapter. The [PDF](proof.pdf) includes all chapters and both appendices. Appendix equation numbers are local.

## Verification

Run the following in this directory with Python 3.11 or newer.

~~~sh
python3 -I -B check.py | diff -u check-output.txt -
python3 -I -B check_lan.py | diff -u check_lan.txt -
python3 -I -B check_scales.py | diff -u check_scales.txt -
(cd trace && sha256sum -c snapshots.sha256)
~~~

The first program checks exact identities in 256 configurations, floating-point examples of Taylor errors and 5,000 rational exponent budgets. The second tests relative entropy decompositions, boundary kernels and signs in 9,216 configurations across three boxes. See the [method](check-lan-log.md). The third checks both lattice shift identities and 1,000 window and 5,000 shell exponent choices. All finite checks are diagnostics. The mathematical estimates and the external inputs require separate review.

The PDF can be rebuilt with Pandoc and pdfLaTeX from the repository root by running `bash typeset/followups.sh B6-window`. Developed with OpenAI Codex.
