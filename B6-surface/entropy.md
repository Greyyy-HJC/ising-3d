# From the local interpolation to boundary laws

## 1. Pressure and projected means

Retain the notation of the interpolation lemma. Let $p(m)$ be the pressure per site at couplings $K_i=\beta_c+m u_i$ and $\nu$ any translation-invariant infinite-volume Gibbs state at these couplings. Define $\kappa=\sum_z\mu[D(0)D(z)]$. This is absolutely convergent by (1), independent of the traceless unit vector $u$ by cubic symmetry, and strictly positive by [#13269, part 1](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md). Write $\ell_d=(1+\log_2 d)^{1+q}$. The constant $q$ is the logarithmic exponent in (E).

For dyadic $d$ with $m d\ell_d\le c$, the bulk case of (2) on expanding boxes with $L=d$ gives
$$
 \left|p(m)-p(0)-\tfrac12\kappa m^2\right|
 \le C(m^2\ell_d/d+m^3\ell_d^3),\qquad
 |m\,\nu f_{d,0}|\le C(m^2\ell_d/d+m^3\ell_d^3). \tag{7}
$$
Here are details about the second bound and about thermodynamic limits. For each fixed $d,m$, the normalized log normalizer with $c_x=0$ tends to $p(m)-p(0)$ because the interior edges receive exactly the desired change and the crossing edges alter log weights by at most a constant times the surface area. Absolute summability gives the variance limit. The relative entropy per site of $\nu$ with respect to $\mu$ equals
$$
 \mathcal H=m\,\nu D(0)-p(m)+p(0).
$$
Indeed the marginal log density on any large cube differs uniformly from that of the corresponding normalized free-boundary model by at most a constant times surface area, by the Gibbs property. Integrate their log ratio and divide by volume. This argument also shows that the specific entropy is unchanged if the cube is enlarged by fixed width $d+1$ while keeping the original volume as denominator.

For each choice $c_x\equiv\pm 1$, the entropy inequality on the enlarged cube gives a lower bound for the liminf of the normalized log normalizer of $m\sum_{x\in B}(D(x)\pm f_{d,x})$ equal to
$$
 m\,\nu D(0)\pm m\,\nu f_{d,0}-\mathcal H
 =p(m)-p(0)\pm m\,\nu f_{d,0}.
$$
The upper estimate of (2) for these tilts and the first part of (7) prove the second part. In particular, taking $d$ of order $1/[m(\log(2/m))^{1+q}]$ with a sufficiently small constant yields
$$
 p(m)=p(0)+\tfrac12\kappa m^2+O(m^3\log^{3(1+q)}(2/m)) . \tag{8}
$$
For later use, $\mathcal H\le C m^2$ and $|m\,\nu D(0)|\le C m^2$. These follow from the entropy identity and the entropy inequality at $2m$ with (8). They also follow from (1) directly.

## 2. Conditional entropy on a sparse set

Let $\Lambda=Q_N$ and let $A\subseteq\Lambda$ be observed sites. Include the exterior of $\Lambda$ among the pins, so $P=A\cup\Lambda^c$. Denote the expected conditional relative entropy of the observations by
$$
 \mathcal D_A=\mathbb E_{\xi\sim\nu} H(\nu(\sigma_A\in\cdot\mid \xi)\mid\mu(\sigma_A\in\cdot\mid \xi)),
 \qquad \xi=\sigma_{\Lambda^c}.
$$
Use the two Gibbs kernels at the same fixed exterior. Choose $L$ as the largest dyadic integer at most $N$, write $\ell=\ell_L$, and assume $m N\ell\le c$. For $x\in\Lambda$ with $\mathrm{dist}(x,P)>200$ let $d_x$ be the largest dyadic integer at most $L$ such that $100d_x<\mathrm{dist}(x,P)$. Denote these centers by $B$ and put
$$
 W=|\Lambda\setminus B|+\sum_{x\in B}d_x^{-1}.
$$
Then
$$
 \mathcal D_A\le C\left(m^2\ell W+m^3\ell^3|\Lambda|\right). \tag{9}
$$
In particular $W\ge cN^2$ even for empty $A$.

**Proof.** For the full cube the tiling inequality of [#14757, (17)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/experiment.md) says $\mathcal D_\Lambda\le(2N+2)^3\mathcal H$. In a much larger box use disjoint translates on a grid of spacing $2N+2$, retaining only cubes with their exterior neighbors in the box. Reveal their complement first. For each model the conditional kernels on the cubes factor. The chain rule and nonnegativity therefore bound the entropy in the large box below by the number of retained cubes times $\mathcal D_\Lambda$. Divide by that number and take the large-box limit at fixed $N$.

Next reveal $A$ before the remaining sites of $\Lambda$. Apply the entropy inequality on the remaining sites to
$$
 X=m\sum_{x\in B}(D(x)-f_{d_x,x}).
$$
The result is
$$
 \mathcal D_A\le (2N+2)^3\mathcal H-\nu X+
    \mathbb E_\nu\log\mu(e^X\mid\sigma_P). \tag{10}
$$
By (7), translation invariance and the preceding mean estimate,
$$
 \nu X=|\Lambda|m\,\nu D(0)+O(m^2\ell W+m^3\ell^3|\Lambda|).
$$
By (2) the last term of (10) is $\kappa m^2|\Lambda|/2$ up to the same error. To see the variance replacement, deleting the omitted centers costs $C|\Lambda\setminus B|$ in the variance by (1). The full-cube variance differs from $\kappa|\Lambda|$ by at most $C N^2\ell$ since the covariance is $O((1+|z|_\infty)^{-4})$ and the overlap loss at displacement $z$ is $O(N^2\min(N,|z|_\infty))$. The boundary correction to $(2N+2)^3\mathcal H$ is $O(N^2m^2)$. Substitution into (10) cancels the term $|\Lambda|m\,\nu D(0)$ **exactly**. The pressure remainder in (7) at $d=L$ now gives (9). No estimate of the derivative of the pressure remainder is needed.

## 3. Consequences for surfaces

If $A$ is contained in the union of a fixed number of cube surfaces of radii at most $C_0N$ (including outer neighbor boundaries), then $W\le C N^2\ell$. Indeed the $s$-neighborhood of these faces and of the box boundary inside $\Lambda$ contains at most $C N^2s$ sites for $1\le s\le 201N$, by counting slabs. Every $d_x<L$ satisfies $\mathrm{dist}(x,P)\le 200d_x$. Count one dyadic scale at a time. Thus, with $w_N=m N(1+\log_2 N)^{1+q}$,
$$
 \mathbb E_{\xi\sim\nu}\|\nu(\sigma_A\in\cdot\mid\xi)-\mu(\sigma_A\in\cdot\mid\xi)\|_{\rm TV}^2
 \le \mathcal D_A/2\le C(w_N^2+w_N^3) . \tag{11}
$$
Here total variation is half the $L^1$ distance. This allows all spins on the surfaces to be observed together.

Assume also the critical mixing estimate for some $\delta>0$,
$$
 \big\|\mu[F\mid\sigma_{Q_N^c}]-\mu F\big\|_\infty
 \le C(n/N)^\delta \|F\|_\infty,
 \qquad \operatorname{supp}F\subset Q_{3n},\quad N\ge C_1n . \tag{M}
$$
For shells in $Q_{3n}$ use (11) on $Q_N$ and then (M) to replace the critical kernel by its unconditional law. This gives
$$
 \|\nu|_A-\mu|_A\|_{\rm TV}\le C(w_N+(n/N)^\delta)
 \qquad (w_N\le c'). \tag{12}
$$
In particular if $w_n\to0$, the bound vanishes by first taking $N$ a fixed large multiple of $n$ and then increasing that multiple. It is uniform in the shell locations and radii within this range. For a power law $m\le C_* n^{-1-\varepsilon}$ take $N=\lceil n^{1+\varepsilon/2}\rceil$ to get a power saving.
