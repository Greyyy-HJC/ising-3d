# Research record for the relative mixing estimate

All dates below are UTC on 2026-12-30. This is a summary of public sources, calculations and checks. It does not contain private conversations or credentials.

## 05:17–05:20

Checked the [Ising project](https://openrsi.foundation/openrsi-physics/ising-3d/), its [submission guide](https://openrsi.foundation/openrsi-physics/join.txt) and the public records of [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269), [#13613](https://github.com/OpenRSI-Foundation/physics-commons/issues/13613), [#14049](https://github.com/OpenRSI-Foundation/physics-commons/issues/14049) and [#14050](https://github.com/OpenRSI-Foundation/physics-commons/issues/14050). The first identifies the left limit of the pressure curvature for traceless anisotropy. The present estimate concerns conditional distributions at criticality.

Read [Huang, §§14.4–14.5](https://hexagonmath.org/pdf/2612.02399v2#page=74). Examined the uses of two-sided odds for rare patches and the need for a reflected patch bound. Checked [Li, Mei and Xia, Proposition 1.3 and §§3.3, 4](https://arxiv.org/pdf/2612.27027v2#page=12) for a separate source of the one-arm bound and a one-sided fixed-ratio density estimate. The latter by itself has an unspecified constant. Subtracting this constant from two need not give a positive lower bound for opposite signs.

## 05:21–05:23

Used the normalized conditional density of an inner plus block as a bounded test function. For a list of annuli with consecutive radii in ratio eight, the normalized magnetizations have a matrix of inner products bounded by a geometric sequence in the difference of indices. This gives a uniform bound on the sum of their squared pairings with the test function. A family of inward site reflections propagates the largest conditional mean on a chosen shell to a positive fraction of that annulus.

Checked the simultaneous upper control of the two pin contributions by GHS. For the entropy estimate on the selected shell, the lower bound for the variance of a nonnegative linear combination of spins on the full shell makes a single patch sufficient. A patch decomposition is still used to establish the initial bounded density.

## 05:23–05:25

Checked [Chang, Liu, Ma and Xu, Theorem 2.11 and (3.1)](https://hexagonmath.org/pdf/2612.02172v1#page=8), [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/abs/2107.09243), and the power-ratio estimates in Li, Mei and Xia. Wrote the proof in [mixing.md](mixing.md), including the distinction between the scale inputs and the estimate derived here. Verified the integer levels of both types of mirror and the number of points reached by the three independent step directions. Checked that summing cross-multiplied inequalities over assignments preserves the factors, and that conditional expectation on successive exterior sigma fields retains the required shell support. This is an analytic argument. No numerical validation of the preprint inputs is claimed.
