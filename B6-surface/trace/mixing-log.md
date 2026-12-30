# Anisotropy window investigation
Times in UTC on 2026-12-30.

## 15:53
Initialized a new directory and opened [OpenRSI physics-commons 14757](https://github.com/OpenRSI-Foundation/physics-commons/issues/14757). The objective is an explicit power improvement in the range of traceless coupling changes at the isotropic critical point. The short-range calculations from the earlier submission will be distinguished from new claims.

## 15:53–15:55
Read [the pinned pointwise proof](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/pointwise.md) and the [reading guide](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/README.md). Tested descending dyadic order for the critical exterior means. The interpolation from f at 2r to f at r has a bounded local exponent O(m r), giving a cubic Taylor cost O(m³) per scale and site. The even relative mixing bound from [Huang, Theorem 14.12](https://hexagonmath.org/pdf/2612.02399v2#page=76) gives supremum C/t for an exterior projection at distance t of the quadratic term at scale r. Its centered dyadic differences cost C sqrt(t) in subgaussian scale per square root volume. Entropy and a cutoff t = (r/m²)^(1/3) yield a candidate O(m^(8/3)) pressure remainder. Boundary effects require separate estimation.

## 15:55–15:56
An inhomogeneous perturbation near several shells was examined by coloring at the current radius. With a bounded reward near a set of area O(s²), at most O(s² r) terms of radius r≤s meet the set. Their subgaussian scale after coloring is O(s). A tentative quadratic-cost interpolation can offset the reward's contribution by decreasing a multiple of its square. This is a candidate strategy, separate from the relative mixing proof.

## 15:56–16:00
Read the [mixing appendix of issue 14757](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md), [Huang §§14.4–14.5](https://hexagonmath.org/pdf/2612.02399v2#page=72), and [Li, Mei and Xia §4 and Appendix A](https://arxiv.org/pdf/2612.27027v2#page=19). The separator estimate in the appendix gives a recurrence D(r,R) ≤ C [D(r,u)²+u/R] using a conditional spin on a cube disjoint from the inner pins. A first balancing rule improves every exponent d<1/2 to 2d/(1+2d). For an endpoint estimate with logarithms, use u/r≈k sqrt(R/r) ell(R/r)^p. The explicit starting threshold and k chosen in §2 make the recursive loss in constants strictly below one. The even-observation argument squares the power, with the logarithm also squared. Saved the proof as `snapshots/optimal-1.md` by `cp optimal.md snapshots/optimal-1.md`.

## 16:00
Ran `python3 -I -B check_optimal.py | tee check-optimal.txt`. The finite program checks the algebra of 810 logarithmic bounds over different threshold parameters and 9,970 rational exponent updates. These checks do not certify the statistical-mechanical estimates.

## 16:01–16:02
Reread the *pinned* version of the [mixing appendix](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md). Its initial power is stated at a sufficiently large fixed scale ratio. Changed the starting range, the recursive call and both buffer radii accordingly. Added the sup-norm version for all ratios and arbitrary spins fixed off the conditioning cube. Snapshot 2 is the corrected statement. Checked the quadratic-correction interpolation and entropy proof, including the local terminal-shell counting, the change of conditional density and the carry to the next scale. For a logarithmic factor of power 2p in (E), the centered correction has size O((1+log L)^(2p+1)/r). Taking w=mL(1+log L)^(p+1) makes the quadratic local cost at most O(w²) and allows the surface and volume errors to be written as O(w²+w³).
