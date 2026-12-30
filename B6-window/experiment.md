# A critical experiment in a growing window

An exponential tilt of a finite set is generally different from changing the coupling constants throughout space. We prove a quantitative comparison of these two experiments for the critical Ising model. In particular one may sample a window from the actual perturbed infinite system. No boundary treatment is required in the likelihood formula below.

## 1. Statement

Use the notation of the operator estimate and thermodynamic consequences. In particular $\mu$ is the critical state, $T$ the traceless plane and $\nu_h$ **any translation-invariant Gibbs state** at couplings $\beta_c\mathbf1+h$, $h\in T$. Write $\mu_n,\nu_{h,n}$ for their marginals on $Q_n$. Assume (A) with $\eta=1/2$ and (M) with $0<\delta\le1$. Put
$$
 V_n=|Q_n|,\quad Z_n=\sum_{x\in Q_{n-1}}D(x),\quad
 \lambda=\delta/1000,\quad \alpha=\delta/36.
$$
The sum is observable from $Q_n$ alone.

**Theorem.** Uniformly for $|h|\le n^{-3/2+\lambda}$,
$$
 \int \left|\frac{d\nu_{h,n}}{d\mu_n}
       -\exp\{h\cdot Z_n-\tfrac12\kappa V_n|h|^2\}\right|d\mu_n
 \longrightarrow 0. \tag{14}
$$
The error is bounded by a negative power of $n$. The same holds for $|h|\le C_* n^{-3/2+\lambda}$ with any fixed $C_*$. This is an absolute error on likelihoods even in a range larger than the bounded local-parameter regime. The assertion about **logs** below uses only bounded local parameters.

For each bounded sequence $u\in T$ and $h=u/\sqrt{V_n}$ this yields local asymptotic normality,
$$
 \log\frac{d\nu_{h,n}}{d\mu_n}
    = u\cdot\frac{Z_n}{\sqrt{V_n}}-\tfrac12\kappa |u|^2+o_{\mu_n}(1),
 \qquad \frac{Z_n}{\sqrt{V_n}}\ \Longrightarrow\ N(0,\kappa P)
 \quad\text{under }\mu_n . \tag{15}
$$
Indeed the Gaussian limit follows from the diffuse array theorem, and the approximating likelihood is bounded away from zero in probability. For fixed $u$ the same statistic under $\nu_{h,n}$ converges to $N(\kappa u,\kappa P)$, by (14) and uniform integrability of the exponential weights from (3). For example the limiting total variation distance from $\mu_n$ is $2\Phi(\sqrt\kappa |u|/2)-1$, with $\Phi$ the standard Gaussian distribution function. This follows by integrating the positive part of the likelihood minus one. We take total variation to be half the $L^1$ distance.


## 2. A uniform finite-domain computation

Set $m=|h|$, $N=\lceil n^{1+\lambda}\rceil$, $R=\lceil n^{\delta/40}\rceil$, $S=\lceil n^{1/4}\rceil$ and $W=m^2(2N+2)^3=O(n^{5\lambda})$. We can take $m>0$. Define
$$
 H_x=D(x)-f_R(x),\qquad Y_B=\sum_{x\in B} h\cdot H_x,
$$
where $H_x$ is supported in $Q_{R+1}(x)$ and has zero conditional mean given the exterior of $Q_R(x)$. The sets of centers used below are
$$
 I=Q_{n-2S},\qquad O=Q_{N-2S}\setminus Q_{n+2S},\qquad A=I\cup O .
$$
Let $\rho$ be the critical Gibbs kernel in $\Lambda=Q_N$ with arbitrary exterior spins, or in $\Lambda\setminus Q_n$ with both boundaries fixed (in the latter case use $O$ only). The calculation also works under $\mu$. For $B=I,O,A$ as applicable,
$$
 \log \rho(e^{Y_B})=\tfrac12 |B|\kappa m^2+
 O\!\left(W\left[R^{-1/2}+R^3\epsilon+m R^6+ S/n\right]\right),
 \qquad
 \epsilon=(R/S)^\delta + m S^3. \tag{16}
$$
All errors are uniform in the boundary and go to zero.

To prove (16), use the tilt $\rho_t$ by $tY_B$, $0\le t\le1$. For each $x\in B$, put $J_x=\sum_{y\in B\cap Q_{2R+1}(x)}h\cdot H_y$. Since $Y_B-J_x$ is exterior measurable at $Q_R(x)$, $\rho_t[H_x e^{-tJ_x}]=0$. Taylor expansion gives
$$
 \frac{d}{dt}\log\rho(e^{tY_B})
 = t\sum_{x\in B}\sum_{y\in B\cap Q_{2R+1}(x)}
       \rho_t[(h\cdot H_x)(h\cdot H_y)]
   +O(|B|m^3 R^6).
$$
Conditional on the exterior of $Q_S(x)$, the tilt changes the critical kernel by a density $1+O(m S^3)$ since only $O(S^3)$ terms can touch the box. The product has support in $Q_{3R+2}(x)$ and is bounded by $C m^2$. By (M) the expectation of each product differs from its infinite-volume critical expectation by at most $C m^2\epsilon$. This holds for any boundary, using the finite-energy observation after (A). The cost after summation is $O(W R^3\epsilon)$.

The unperturbed double sum is exactly $\mu(Y_B^2)$ since the omitted pairs are zero by conditional centering. By (3), replacing $H$ by $D$ in this variance costs $O(W R^{-1/2})$ by Cauchy–Schwarz. For the latter variance, the difference from $|B|\kappa m^2$ is bounded by
$$
 C m^2 \sum_z\|K(z)\|\,|B\setminus(B+z)|
 \le C W \left[S/n+S^{-1}\right].
$$
Indeed for displacements of length at most $S$ in maximum norm the lost sites lie in strips of total volume $O(N^2 S)$, and the remaining covariance tail is $O(S^{-1})$ by double projection. Since $S^{-1}\le C R^{-1/2}$, integration proves (16).

## 3. Passing from the infinite system to the experiment

Write $\rho^\xi$ and $\rho_h^\xi$ for the critical and perturbed Gibbs kernels in $\Lambda$ with boundary $\xi$. Let $\mathcal H(h)$ denote the specific relative entropy of $\nu_h$ with respect to $\mu$. By (10) and the slope estimate there,
$$
 \mathcal H(h)=h\cdot\nu_h D(0)-p(h)+p(0)
 =\tfrac12\kappa m^2+O(m^{2+\alpha/2}).
$$
The following bound has no surface error:
$$
 \mathbb E_{\xi\sim\nu_h} H(\rho_h^\xi\mid\rho^\xi)
 \le (2N+2)^3\mathcal H(h). \tag{17}
$$
Indeed, in a much larger cube use disjoint translates of $\Lambda$ on the grid of spacing $2N+2$, keeping only tiles with all their neighbors in the large cube. Reveal the complement of the tiles first. The two conditional laws inside are products of the respective kernels by the Gibbs property and the separating layer. The entropy chain rule gives at least the sum of their conditional entropies averaged under $\nu_h$. By translation invariance each term has the same expectation. Divide by the number of tiles and take the large-cube limit at fixed $n$. This proves (17).

The entropy argument for (12), applied just to the tail $f_R$, gives $|\nu_h f_R|\le C m R^{-1/2}$ uniformly in $R$. In particular,
$$
 \nu_h Y_A=|A|\left[\kappa m^2+O(m^{2+\alpha/2}+m^2 R^{-1/2})\right].
$$
Tilt $\rho^\xi$ by $Y_A$ and call the resulting normalized law $\widetilde\rho^\xi$. By subtraction of log densities,
$$
 \begin{aligned}
 \mathbb E_{\xi\sim\nu_h} H(\rho_h^\xi\mid\widetilde\rho^\xi)
 &=\mathbb E_{\xi\sim\nu_h} H(\rho_h^\xi\mid\rho^\xi)
 -\nu_h Y_A+\mathbb E_{\xi\sim\nu_h}\log\rho^\xi(e^{Y_A})\\
 &\le C W \left[R^{-1/2}+R^3\epsilon+mR^6+m^{\alpha/2}+S/n\right]=o(1).
 \end{aligned} \tag{18}
$$
Here we used (16), (17) and $(2N+2)^3-|A|=O(N^2 S)$. To check the powers, the terms including $W$ in the order $R^{-1/2}, R^3(R/S)^\delta, R^3 m S^3,m R^6,m^{\alpha/2},S/n$ have exponents at most
$$
 -0.0075\delta,\quad -0.145\delta,\quad -0.669,\quad -1.344,\quad
 -0.015\delta,\quad -0.745,
$$
respectively. Constants and integer roundings only affect prefactors.

By Pinsker and Jensen the marginal $\nu_{h,n}$ is within $o(1)$ in total variation of the mixture of $\widetilde\rho^\xi$ restricted to $Q_n$, with the boundary drawn under $\nu_h$. Under $\rho^\xi$, given the spin configuration on $Q_n$, the conditional mean of $e^{Y_O}$ equals $\exp(\tfrac12 |O|\kappa m^2+o(1))$ uniformly by the annular case of (16). The factor $e^{Y_I}$ is measurable on $Q_n$. Hence in the normalized marginal the outer factor cancels up to a uniform multiplicative $1+o(1)$. Finally by (M), the unweighted marginal of $\rho^\xi$ on $Q_n$ has density $1+O((n/N)^\delta)$ relative to $\mu_n$. The same relative bound up to a constant survives any common positive weighting and normalization. We obtain
$$
 \left\|\nu_{h,n}-\frac{e^{Y_I}\mu_n}{\mu_n(e^{Y_I})}\right\|_{\rm TV}=o(1). \tag{19}
$$

## 4. Replacing the localized statistic

Put $X=h\cdot Z_n$. Write $q_X,q_Y$ for the normalized tilts of $\mu_n$ by $X,Y_I$ respectively. By (3) both statistics have subgaussian scale at most $C mn^{3/2}$. Their difference, by the tail estimate (3) on $I$ and the volume of the omitted strip, has scale at most $C mn^{3/2}(R^{-1/2}+\sqrt{S/n})$. As in (4), each tilted law has relative entropy at most $C m^2 n^3$ with respect to $\mu_n$. Hence
$$
 H(q_X\mid q_Y)+H(q_Y\mid q_X)
 =(q_X-q_Y)(X-Y_I)
 \le C m^2 n^3(R^{-1/2}+\sqrt{S/n})=o(1).
$$
Pinsker and (19) now give the total variation assertion for $q_X$. The operator estimate (2) and the strip variance estimate used in (16) give
$$
 \log\mu_n(e^X)=\tfrac12\kappa V_n m^2+
 O(m^2 n^3[m^\alpha+S/n+S^{-1}])=\tfrac12\kappa V_n m^2+o(1).
$$
Replacing the normalizer therefore costs $o(1)$ in $L^1$, proving (14). All displayed errors decrease at a power rate, including the mixing error $(n/N)^\delta=O(n^{-\lambda\delta})$.

The case $m\sqrt{V_n}\to\infty$ in this window is particularly informative. The affinity $\int\sqrt{dq_X/d\mu_n}\,d\mu_n$ equals $\exp(-\kappa V_n m^2/8+o(1))$ by the same normalization estimate at $h/2$. It tends to zero, so $\|\nu_{h,n}-\mu_n\|_{\rm TV}\to1$. This contrasts with the stability of block magnetization proved next.
