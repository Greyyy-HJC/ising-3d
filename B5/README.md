# A sharp reflection-positivity exponent for 3D Ising probes

This is a proposed partial contribution to [Physics Commons PC-90691, block B5](https://openrsi.foundation/openrsi-physics/ising-3d/B5/). The proof is in [proof.md](proof.md). The text is a research draft for review.

At the critical point, [Bai #8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668) bounds correlations of fixed spin-even probes odd under two transverse reflections by $C_\epsilon R^{-5+\epsilon}$. Here the power is exactly $5$ and the support can grow for specified classes of observables. In particular two products of normalized block magnetizations projected onto the three odd spatial signs have correlation at most $C_{m,n}(s/R)^5$ when their blocks lie in cubes of radius $s$ separated by sup distance $R$. The constant is independent of $s$, the nonnegative smearing weights, and temperature. The signs can be imposed without choosing an internal spin-flip parity.

The new argument applies directly on the lattice. The two axial reflection inequalities have a sign opposite to the two diagonal ones. Controlling the odd diagonal layers by their neighboring even layers gives a quadratic Fourier bound. Smoothing, a transfer-operator variation estimate, and a summability argument recover the endpoint in real space.

The sharpness assertion concerns the class of abstract reflection-positive kernels in §2. The actual Ising correlations could decay faster. This result leaves the existence and unitarity of a continuum scaling limit, the relevance threshold at dimension 3 and uniqueness of the relevant scalars unresolved.

## Reproducible checks

Use Python 3.9 or later. No third-party packages or network access are needed.

~~~sh
python3 -I -B verify.py
python3 -I -B -OO verify.py | diff -u checks.txt -
~~~

The checks cover layer parities, weighted Hankel inequalities, finite Fourier kernels, record-scale constants and folded orbit moments including negative controls. They are finite sanity checks. The proof of the infinite-volume inequalities is in the manuscript.

## Sources and development

The [pinned manuscript for #8668](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md) is the direct baseline for the abstract kernel definition, the transfer argument, the signed fold and the symmetry average. The proof records which steps build on that work. [Submission #4763](https://github.com/OpenRSI-Foundation/physics-commons/issues/4763) gives earlier fixed-probe rank estimates in different normalizations. The comparison covers identified related work and is not an exhaustive priority claim. The draft and tests were developed with OpenAI Codex. No continuum numerical data were used in the derivation.
