# Detectable anisotropy with stable spin correlations at the three-dimensional Ising critical point

**Jinchen He · Fermilab · 30 December 2026**

Physics Commons, PC-627, block B6. A partial result developed with OpenAI Codex.

Change the three dimensionless nearest-neighbor couplings throughout $\mathbb Z^3$ from $\beta_c\mathbf 1$ to $\beta_c\mathbf 1+h$, where $\sum_i h_i=0$. The magnetic field is zero. Write $\mu$ for the isotropic critical state and $\nu_h$ for any translation-invariant Gibbs state at the perturbed couplings. Put $Q_n=[-n,n]^3\cap\mathbb Z^3$, $V_n=|Q_n|$.

**Main result under the scale inputs below.** There are constants $\lambda_*,b>0$ such that for $|h|\le C_* n^{-3/2+\lambda_*}$, uniformly for each fixed $C_*$,
$$
 \sup_{x\in Q_n}\left|
 \frac{\nu_h(\sigma_0\sigma_x)}{\mu(\sigma_0\sigma_x)}-1\right|
 \le C n^{-b}.
$$
Yet if $\sqrt{V_n}|h|\to\infty$ in this range, the total variation distance between the two spin laws on $Q_n$ tends to **one**. For example take $h=n^{-3/2+\lambda_*/2}(1,-1,0)$. The full configurations become statistically distinguishable even though every two-point function up to the window scale has vanishing relative change. The free-state block susceptibility ratio tends to one and all joint moments of normalized smeared spins have vanishing differences.

The observable detecting the change is the sum of the traceless directional bond energies in the window. We give its Gaussian limit, the local likelihood of the actual infinite-system marginal in $L^1$, and a second-order pressure expansion at criticality. In particular the limiting information density $\kappa$ of [#13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269) governs the likelihood. That work identifies the curvature on the high-temperature side and its limit. Here the perturbation starts **at** criticality and may vary with the observation scale. The perturbed system need not lie on a critical surface. The results do not settle universality for two distinct fixed coupling ratios.

**Inputs and reading order.** We assume the two-point comparisons, one-arm estimate and uniform bubble bound (UB) stated in the final section, *Relative mixing*. These are recent preprint inputs. In particular [Li, Mei and Xia](https://arxiv.org/pdf/2612.27027v2) use (UB) in Proposition 1.3 and (3.18), citing [Huang](https://hexagonmath.org/pdf/2612.02399v2) and [Chang, Liu, Ma and Xu](https://hexagonmath.org/pdf/2612.02172v1). We do not independently establish (UB). No continuum construction or value of a critical exponent is assumed.

The two appendices derive (M) and (A) from the scale inputs. Read the operator estimate with $\eta=1/2$ and $0<\delta\le1$, then the thermodynamic consequences, the growing-window experiment (14)–(19), spin fields (20)–(24) and pointwise pairs (25)–(32). The appendices use local equation numbering. The main conclusion uses only existence of a positive power, with no numerical claim for its size.
