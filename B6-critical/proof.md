# Finite anisotropic susceptibility and a surface error for local information at the three-dimensional Ising transition

**Proposed partial result for PC-627, 3D Ising B6.** The argument concerns responses at the isotropic point, including the critical left limit. It uses a reflection estimate in the cubic diagonal sector related to the B5 problem.

## 1. Results

Use the zero-field, nearest-neighbor Ising model on $\mathbb Z^3$, with weight $\exp(\sum_e K_e\sigma_{e^-}\sigma_{e^+})$, spins $\pm1$ and dimensionless couplings. Unless differentiated, the three directional couplings equal $\beta\ge0$ and the state is the free limit. Write $Q_s=[-s,s]^3\cap\mathbb Z^3$, $|x|_\infty=\max_i|x_i|$, $\mathcal F_s=\sigma(\sigma_x:x\in Q_s)$, and
$$
 E_i(x)=\tfrac12\sigma_x(\sigma_{x+e_i}+\sigma_{x-e_i}),\qquad
 D_u(x)=\sum_{i=1}^3 u_i E_i(x),\qquad \sum_i u_i=0.
$$
Thus $D_u$ is centered. The norm $|u|$ is Euclidean. All constants below are universal.

**Theorem.** For integer $s\ge1$ and every finite $\beta\ge0$,

1. The covariance $K_u(x)=\langle D_u(0)D_u(x)\rangle$ satisfies
$$
 |K_u(x)|\le C|u|^2(1+|x|_\infty)^{-5}.
$$
Consequently $\sum_x K_u(x)=\kappa(\beta)|u|^2$ with
$$
 \operatorname{sech}^4(6\beta)\le\kappa(\beta)\le C.
$$
The sum outside $Q_R$ is absolutely bounded by $C |u|^2 R^{-2}$ for $R\ge1$.

2. The following conditional expectation converges in $L^2$ as $N\to\infty$ along all integer cube radii:
$$
 S_{s,u}=\lim_{N\to\infty}\mathbb E\!\left[\sum_{x\in Q_N}D_u(x)\,\middle|\,\mathcal F_s\right].
$$
It satisfies the uniform **surface error**
$$
 \left|\,\|S_{s,u}\|_2^2-|Q_s|\,\kappa(\beta)|u|^2\,\right|\le C |u|^2 s^2. \tag{1}
$$
At any $\beta$ the finite-$N$ expression is exactly the score (logarithmic derivative at zero) of the marginal on $Q_s$ when the full state is reweighted by $\exp(t\sum_{x\in Q_N}D_u(x))$ and normalized.

3. For $0<\beta<\beta_c$, $S_{s,u}$ is the actual score of the infinite-volume marginal along $K_i=\beta+t u_i$, and its squared norm is that marginal's Fisher information. If $p$ is the pressure (log partition function per site), then
$$
 \left.\frac{d^2}{dt^2}p(\beta{\bf1}+tu)\right|_{t=0}=\kappa(\beta)|u|^2 .
$$
Both $\kappa(\beta)$ and the information for fixed $s,u$ converge as $\beta\uparrow\beta_c$ to the quantities in parts 1–2 evaluated in the critical free state. Thus any diverging eigenvalue of the pressure Hessian on this approach must lie in the isotropic direction.

For example, for *any* statistic $F$ of the spins in $Q_s$, the magnitude of the subcritical directional derivative of its mean is bounded by $C |u|s^{3/2}\sqrt{\operatorname{Var}(F)}$. For $u\ne0$ this order in $s$ is attained by taking the statistic proportional to the score. Equation (1) continues to hold at the critical point with the cutoff and left-limit interpretations. We do not assert twice differentiability of the infinite-volume pressure at criticality, a derivative transverse to the critical surface there, or equality of exponents at distinct coupling shapes.

## 2. Diagonal reflection estimate

Here is the estimate needed below. Let $V,W$ be real observables supported in $Q_s$, invariant under the three coordinate sign changes and odd under exchanging coordinates 1 and 2. Then
$$
 |\langle V\,\tau_x W\rangle|\le C (s/|x|_\infty)^5\|V\|_2\|W\|_2,\qquad x\ne0. \tag{2}
$$
Here $\tau_x$ translates supports by $x$. The signs are the reverse of those for the off-diagonal shear $x_1x_2$ on the first two axes and diagonals. This is why the transverse Fourier cancellation also works for $E_1-E_2$.

**Reflection and transfer.** For any coordinate or diagonal mirror through sites, conditioning on the plane spins in symmetric free domains makes the two open sides independent mirror copies. No bond jumps over the plane. For coordinate mirrors through bonds expand the crossing factors as $\cosh\beta(1+\tanh\beta\,\sigma_i\sigma_{\theta i})$, giving nonnegative sums of squares. Passing to the free limit yields reflection positivity (RP), including for observables touching a site mirror. Free limits and lattice symmetries follow from monotonicity of monomial correlations under edge additions, also proved by the switching argument in §4.

Normalize $V$ to unit norm. Use the three ordered labels $\alpha=12,23,31$, with $V_{12}=V$ and $V_{23},V_{31}$ its cyclic images. Extend by $V_{ji}=-V_{ij}$. Coordinate permutations act on these ordered indices, and sign flips act trivially. Let $U_{\alpha\alpha'}(x)=\langle(\tau_{s x}V_\alpha)V_{\alpha'}\rangle$ and $U=U_{12,12}$. All entries are bounded by 1.

Let $v$ be a signed coordinate vector or the sum of two such vectors with distinct indices, $d=|v|^2$, and $\theta_{v,c}$ reflection in $x\cdot v=c$, $\theta_v=\theta_{v,0}$. For $c=0,-d/2$, the matrices
$$
 U_{\alpha,\theta_v\alpha'}(x-\theta_{v,c}y),\qquad x\cdot v,y\cdot v\ge d, \tag{3}
$$
are positive semidefinite, with reversed labels interpreted by antisymmetry. Indeed the physical mirror is at $s c$, all supports lie in the closed positive half-space and these are allowed lattice planes. On the formal basis $b_{\alpha,x}$ with Gram matrix (3) at $c=0$, shifting by $v$ defines a symmetric positive contraction $T$ after quotient and completion. Symmetry follows by moving the shift between the two indices, positivity from (3) at $-d/2$, and contractivity by iterating $\|T^n b\|^2\le\|b\|\|T^{2n}b\|$ for finite combinations, whose shifted norms are bounded by the sum of absolute coefficients.

Put $M_r=\max(U(r e_1),U(r e_3))$ for integers $r\ge2$. Both terms are nonnegative nonincreasing moments of the corresponding axis transfer $T^{r-2}$ at $b_{12,v}$. For $r=|x|_\infty$ and a maximizing signed axis $x\cdot v=r$, Cauchy–Schwarz for $T^{r-2}$ at $b_{\alpha,x-(r-1)v},b_{\alpha',v}$ gives $|U_{\alpha\alpha'}(x)|\le M_r$ by cubic symmetry.

Also on every unit edge with smaller endpoint radius $r\ge40$,
$$
 |U(x)-U(y)|\le(12/r) M_{\lfloor r/5\rfloor}. \tag{4}
$$
Indeed if $h=x\cdot v\ge40$, take $q=\lceil h/2\rceil e$ with a signed axis $e\cdot v=1$, $z=x+\theta_v q$ and $k=\lfloor\lfloor h/2\rfloor/(2d)\rfloor$. Then $z-kv,q-kv$ have projections at least $h/5$ and $2k\ge h/6$. The difference $U(x+v)-U(x)$ pairs $b_{12,z-kv}$ with $T^{2k}(T-I)b_{\theta_v12,q-kv}$. Both squared norms are bounded by $M_{\lfloor h/5\rfloor}$, since reflected separations have sup norm at least $h/5$. Use $\|T^{2k}(T-I)\|\le1/(2k+1)$. For a unit step increasing the absolute value of a nonmaximizing coordinate, subtract the forward difference along a maximal outward axis at the endpoint from the forward difference along the corresponding outward diagonal at the start. This gives (4).

**Transverse cancellation.** Suppose first $L=\sum_x|U(x)|<\infty$ and let $F(p)=\sum_x U(x)e^{ip\cdot x}$. For a normal $v$ and tangent $q\perp v$, write $h_n=\sum_{x\cdot v=n} U(x)e^{iq\cdot x}$. On the two axes and the two diagonals in the $12$-plane these coefficients are real and even in $n$ by the symmetries of $U$. On axes 1 and 2, $h_n\ge0$ for $n\ge2$ by testing (3) with plane waves on a single layer $j\ge1$ across the two mirrors, giving $n=2j,2j+1$. Hence
$$
 F(tv+q)-F(q)=-2\sum_{n\ge1}h_n(1-\cos nt)\le Lt^2/2 .
$$
On either diagonal the mirror sends $12$ to $21$. Thus $[-h_{j+k}]_{j,k\ge2}$ is positive semidefinite by testing (3) at $c=0$ with plane waves on successive layers. Explicitly, for $v=e_1\pm e_2$ the other coordinate $x\cdot(e_1\mp e_2)=2l+(j\bmod2)$ on layer $j$. Restrict $|l|,|x_3|\le N$ and divide the wave by $2N+1$. Every allowed transverse difference between layers $j,k$ has normalized multiplicity bounded by 1 and tending to 1, justifying the limit by summability. The axis test uses the ordinary transverse square in the same way.

Writing $b_n=-h_n$, we have $b_n\ge0$ on even $n\ge4$ and $b_n\ge-(b_{n-1}+b_{n+1})/2$ on odd $n\ge5$. Put $w_n=1-\cos nt$. Then
$$
 \sum_{n\ge4} b_n w_n\ge
 \sum_{n\ge4,\ n\ {\rm even}} b_n[w_n-(w_{n-1}+w_{n+1})/2]
 \ge -\tfrac12t^2\sum_{n\ge4,\ n\ {\rm even}} b_n .
$$
The extra subtraction at $n=4$ is harmless and the bracket equals $\cos(nt)(\cos t-1)$. Bounding the first three layers separately gives $F(tv+q)-F(q)\ge-5Lt^2$ along either diagonal. Decomposing $(a,b,0)$ along the axes for the upper bound and the diagonals for the lower bound gives
$$
 |F(a,b,z)-F(0,0,z)|\le3L(a^2+b^2). \tag{5}
$$

**Pointwise bound.** Let $p_N$ be the law of the sum of two independent uniforms on $\{0,\ldots,N-1\}$ minus two further independent copies. Its transform $P_N=|N^{-1}\sum_{j<N}e^{ijt}|^4$ has integral at most $1/N$ and second moment at most $\pi^2/N^3$ on $[-\pi,\pi]$ with normalized measure. These follow by Parseval and $|t N^{-1}\sum_{j<N}e^{ijt}|\le\pi/N$ (indices start at zero). Hence at $|y_1|>2N$,
$$
 |(p_N^{\otimes3}*U)(y)|\le6\pi^2 L/N^5,
$$
by (5), since the term $F(0,0,z)$ integrates to zero by support. At a record $R$ for $r^5 M_r$ over $2\le r\le R$, $R\ge 2D$, $D=2^{27}$, take $x_0=Re_1$ or $Re_3$ realizing $M_R$. Put $N=\lfloor R/D\rfloor$, $y=x_0+3Ne_1$. All sites in the average are within $9N$ steps of $x_0$, at radius $\ge R/2$ along those paths. The error relative to $U(x_0)$ is at most $9N(24/R)M_{\lfloor R/10\rfloor}\le (216\cdot11^5/D)M_R<M_R/2$ by (4) if $M_R>0$. Smaller records use $M_R\le1$. Thus $M_r\le C_0(1+L)r^{-5}$ for all $r\ge2$. Summing this bound for $r>K$ and choosing $K$ fixed with $C_0\sum_{r>K}(24r^2+2)r^{-5}\le1/2$ gives $L\le(2K+1)^3+(1+L)/2$. This absorbs $L$ and makes the bound universal.

Remove summability by multiplying every covariance at nonzero $x$ by $e^{-m|x|}/|x|$ for $m>0$, with value 1 at zero and Euclidean length here. This preserves (3) by the Schur product theorem. Across a plane with positive normal distances $t,t'$ and tangential separation $w$, the multiplier has the positive Gram representation
$$
 \int_{\mathbb R^2}\frac{2\pi e^{ip\cdot w-(t+t')\sqrt{|p|^2+m^2}}}{\sqrt{|p|^2+m^2}}\frac{d^2p}{(2\pi)^2},
$$
by normal Fourier inversion of $4\pi/(|k|^2+m^2)$. Zero separation never occurs in (3). The preceding proof used only boundedness, symmetries and (3), so it applies to the product. Sending $m\downarrow0$ gives $C|x||x|_\infty^{-5}$ for the original kernel. This is summable, allowing a second application without the multiplier.

Finally for an axis $e_i$ and every $n\ge2s$, $\langle V\tau_{n e_i} V\rangle$ is a moment of order $n-2s$ of the one-site axis transfer by the same construction with centers at depth at least $s$. It is nonincreasing, hence bounded by its value at $s\lfloor n/s\rfloor$. The preceding bound for rescaled distances applies there. Reflecting across $x_i/2$ in a maximizing coordinate and using RP Cauchy–Schwarz bounds cross-correlations by the geometric mean of axial self-correlations at distance $|x|_\infty$. For $|x|_\infty<2s$ ordinary Cauchy–Schwarz suffices. This proves (2).

## 3. Summability, information and the surface term

**Bond correlations.** Write $D_{ij}=E_i-E_j$. Each $D_{ij}(0)$ satisfies the hypotheses of (2) after relabeling. For two different labels the same bound follows by the final reflection Cauchy–Schwarz step, since every coordinate mirror fixes every $D_{ij}(0)$. Expand $D_u=u_1D_{13}+u_2D_{23}$. This proves the pointwise and absolute tail estimates of part 1, and
$$
 \sum_x (1+|x|_\infty)|K_u(x)|\le C|u|^2. \tag{6}
$$
Permutation invariance makes the summed quadratic form scalar on the traceless plane. Indeed a permutation-invariant matrix has constant diagonal and constant off-diagonal, and one can extend the quadratic form by orthogonal projection onto that plane.

Let $B_L=\sum_{x\in Q_L}D_u(x)$. Window overlap counting gives
$$
 \left|\langle B_L^2\rangle-|Q_L|\kappa(\beta)|u|^2\right|\le C|u|^2 (L+1)^2. \tag{7}
$$
For each displacement $z$ the missing overlap is at most $3(2L+1)^2 |z|_\infty$, so (6) suffices. The same bound applies to the absolute sum of covariances from $Q_L$ to its exterior.

For the positive lower bound condition on the even sublattice. The odd spins are independent, with conditional variances at least $v=\operatorname{sech}^2(6\beta)$. Each odd vertex in $Q_{L-1}$ has coefficient $\sum_i u_i(\sigma_{x+e_i}+\sigma_{x-e_i})$ in $B_L$ because the two half-weights sum to one. The expected square of this coefficient is at least $2v|u|^2$ by conditioning instead on the odd spins. Both conditioning arguments can be made in a finite free box first. Consequently $\operatorname{Var}B_L\ge2v^2|u|^2$ times the number of odd vertices in $Q_{L-1}$. Divide (7) by the volume and pass to the limit.

**A sharp uniform error order.** At $\beta=0$ the spins are independent. Projecting $B_N$ onto $\mathcal F_s$ for $N>s$ retains exactly the bonds internal to $Q_s$ with full coefficient $u_i$. Distinct bond products are orthogonal. For $n=2s+1$ this gives
$$
 \kappa(0)=1,\qquad \|S_{s,u}\|_2^2=(n-1)n^2|u|^2 .
$$
The deficit is exactly $n^2 |u|^2$. Thus the order in (1) cannot be improved uniformly, even on $0<\beta<\beta_c$ by continuity at zero (the same subcritical domination as in §4 applies there for nonnegative couplings).

**Far exterior.** Write $P_s$ for conditional expectation on $\mathcal F_s$. If $N>R\ge1$ and $F$ is any statistic on $Q_s$, the pairing of $F$ with $\sum_{x\in Q_N\setminus Q_R}D_{ij}(x)$ is unchanged if $F$ is first averaged over all coordinate sign changes and then projected onto the negative eigenspace of $P_{ij}^{\rm swap}$, the coordinate exchange. Indeed the shell is invariant and its sum has the indicated signs. Both projections commute and contract the norm. Applying (2) to the projected statistic and each $D_{ij}$ and summing proves by duality
$$
 \|P_s(B_N-B_R)\|_2\le C |u|s^5/R^2. \tag{8}
$$
Hence the score limit exists and its tail beyond $R=s^2$ has norm at most $C|u|s$.

**Near exterior.** Partition $Q_{s^2}\setminus Q_s$ into six regions by a signed maximizing coordinate (settle ties by smallest index). For instance the positive first region has sites $(s+k,z)$ with $1\le k\le s^2-s$ and $|z|_\infty\le s+k$ in the transverse plane. For the sum $Y$ of $D_u$ over this region, RP across $x_1=s$ gives
$$
 \|P_sY\|_2^2\le\langle Y\,\theta Y\rangle .
$$
Indeed the pairing against each unit vector on $Q_s$ is bounded by the square root of the right side by RP and ordinary Cauchy–Schwarz. The two supports lie on their respective closed sides, including for $k=1$. The mirror preserves the directional labels. For normal depths $k,l$ the two centers are separated normally by $k+l$. Summing the decay over one transverse difference costs $C(k+l)^{-3}$ by counting two-dimensional sup-norm shells. There are at most $C(s+\min(k,l))^2$ choices on the smaller layer. Thus
$$
 \langle Y\,\theta Y\rangle\le
 C|u|^2\sum_{k,l=1}^{s^2}\frac{(s+\min(k,l))^2}{(k+l)^3}
 \le C'|u|^2 s^2 .
$$
For the last bound group by $n=k+l$, use at most $n$ pairs, and sum $2(s^2/n^2+1)$ up to $2s^2$. The other five regions obey the same estimate. The one-layer shell $Q_s\setminus Q_{s-1}$ has variance at most $C|u|^2s^2$ for its sum by (6). Together with (8),
$$
 S_{s,u}=B_{s-1}+R_s,\qquad \|R_s\|_2\le C |u|s, \tag{9}
$$
since $B_{s-1}$ is $\mathcal F_s$-measurable. Bounding the mixed term by a direct norm inequality would lose a half power. Instead
$$
 |\langle B_{s-1}R_s\rangle|
 =\left|\lim_{N\to\infty}\langle B_{s-1}(B_N-B_{s-1})\rangle\right|
 \le C |u|^2 s^2
$$
by the exterior version of (7). Expanding (9), applying (7) and accounting for $|Q_s|-|Q_{s-1}|=O(s^2)$ gives (1).

## 4. Thermodynamic identification

For a finite cutoff the marginal score identity follows immediately by differentiating the normalized tilt, since $\langle B_N\rangle=0$. To identify the score for *uniform* infinite-volume coupling changes below criticality we use the exponential decay theorem of [Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050) for the nearest-neighbor Ising model at fixed $\beta'<\beta_c$. No uniform decay rate as $\beta'\uparrow\beta_c$ is required.

Here are the details of the comparison and limiting operations. For a finite graph with nonnegative couplings, expand each exponential in edge powers. The sum of weights $\prod_e K_e^{n_e}/n_e!$ of currents with odd-degree vertices $A$ is denoted $Z_A$. The moment of $\sigma_A=\prod_{a\in A}\sigma_a$ is $Z_A/Z_\emptyset$. At fixed two-current total label parallel edges. All colorings have a common total weight. Switching colors along a fixed path in the total is a bijection between colorings with both boundaries toggled at the endpoints. In particular $\operatorname{Cov}(\sigma_A,\sigma_x\sigma_y)$ for an edge $xy$ is the mass, normalized by $Z_\emptyset^2$, in the split $(A\triangle\{x,y\},\emptyset)$ with $x,y$ disconnected. The connected terms exactly account for $Z_A Z_{\{x,y\}}$ by switching along $x,y$. This proves monotonicity of monomial expectations and existence of free limits. On the disconnected event the component of $x$ contains a vertex $a\in A$ by parity. Switching on $x,a$ (possibly the empty path) gives
$$
 0\le\operatorname{Cov}(\sigma_A,\sigma_x\sigma_y)
 \le\sum_{a\in A}\langle\sigma_x\sigma_a\rangle
$$
since the other moment is at most one.

Take a compact parameter neighborhood inside $0<K_i<\beta'<\beta_c$. All finite-volume correlations on the right are bounded by the full isotropic correlations at $\beta'$, hence by an exponentially summable majorant for fixed $A$. The same holds for any fixed local statistic by finite spin expansion. Differentiation in a free box gives the sum of bond covariances. The majorant permits passage to the infinite-volume derivative: integrate in the parameter first and apply dominated convergence. The limiting integrand is continuous since the same majorant gives equicontinuity of every fixed spin moment by the finite-volume derivative bound. Thus the actual derivative of a marginal atom is its pairing with $S_{s,u}$ by absolute convergence and the two half-bond weights. All finite marginal atoms have strictly positive probability by finite energy, so their logarithmic derivatives equal the values of $S_{s,u}$.

The first directional pressure derivative is $\sum_i u_i\langle E_i(0)\rangle$ in this neighborhood. Indeed the finite derivative is a spatial average, and moments for sites at distance at least $r$ from the boundary are squeezed between the corresponding centered free box of radius $r$ and the full state by monotonicity. The boundary fraction vanishes, then $r$ can grow. Integrating first justifies differentiating the limiting pressure as above (existence follows by tiling boxes and bounding the omitted interactions by their number times the largest coupling). A second derivative at the isotropic point now gives the stated covariance sum. Permutations make the isotropic and traceless spaces invariant for this Hessian.

Finally every local spin moment of the free limit is left continuous in the common $\beta$, since it is an increasing supremum of continuous finite-box moments. Thus (6) and the pointwise bound give left continuity of $\kappa$ by domination. At fixed $s$ the same argument for finite-cutoff conditional expectations is a finite ratio of local moments with positive denominator. Estimate (8) controls the information limit uniformly in temperature, using the triangle inequality for norms. This proves the claimed critical limits.

## 5. Context and limitations

The transfer argument follows [X. Bai, #8668, §4.2](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md). Section 2 adapts the transverse Fourier proof in our [companion submission #13265](https://github.com/OpenRSI-Foundation/physics-commons/issues/13265) ([pinned proof](https://github.com/Greyyy-HJC/ising-3d/blob/902be7be8ba97a2f6b326d2fd07859c29c7ab0a4/B5/proof.md)) to the opposite signs of diagonal bond contrasts. It is included to make the dependency explicit. The new application is the summable anisotropy covariance together with the surface error for the projected score and the pressure-Hessian consequence. The comparison problems in [B6](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) involve varying directional couplings. Our result controls the traceless part of the response at isotropic points only. No scaling prediction or continuum input is used.

### Comparison within PC-627

* [#8666](https://github.com/OpenRSI-Foundation/physics-commons/issues/8666) and [#8841](https://github.com/OpenRSI-Foundation/physics-commons/issues/8841) compare directional derivatives of spin or increasing random-cluster observables. [#13268](https://github.com/OpenRSI-Foundation/physics-commons/issues/13268) addresses the sharp leading constants of those comparisons when all couplings tend to zero. Here the observable is a **signed difference** of directional bond energies. Bounded ratios of positive directional responses on their own allow an unbounded difference.
* [#9194](https://github.com/OpenRSI-Foundation/physics-commons/issues/9194) gives finite-increment regularity of raw pair functions and comparison of certain coupling shapes. [#9306](https://github.com/OpenRSI-Foundation/physics-commons/issues/9306) treats thermal observables and matched-susceptibility tests. [#12105](https://github.com/OpenRSI-Foundation/physics-commons/issues/12105) bounds a reverse thermal width using return and collision probabilities of currents. The susceptibility here is instead the response of the **bond-energy contrast** to its conjugate perturbation, evaluated at isotropic couplings.
* The off-diagonal spin-two component in [#8668](https://github.com/OpenRSI-Foundation/physics-commons/issues/8668) and [#13265](https://github.com/OpenRSI-Foundation/physics-commons/issues/13265) has different mirror signs. Cubic symmetry alone has no $45^\circ$ rotation interchanging those signs. No identification of the microscopic contrast with a continuum stress tensor is used.

These comparisons concern the indicated results and do not establish priority over all literature. The finite checks in the accompanying code do not certify the infinite-volume analysis.
