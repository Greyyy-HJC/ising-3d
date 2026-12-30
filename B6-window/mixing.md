# Relative mixing from one-arm and two-point estimates

This note proves the density estimate used in the diagonal reflection argument. It gives a second route to a weaker form of [T. C. Huang, Theorem 14.4](https://hexagonmath.org/pdf/2612.02399v2#page=72). Huang gives a sharper dependence on scale. Here any positive power suffices. We adapt the entropy separator and lower-half construction of [Li, Mei and Xia, §§3.3 and 4](https://arxiv.org/pdf/2612.27027v2#page=12) (LMX). The additional step is to choose the separating surface using a square-sum estimate for magnetizations on many annuli.

## 1. Statement and inputs

Let $\mu$ be the zero-field critical free state of the nearest-neighbor Ising ferromagnet on $\mathbb Z^3$. Put $Q_r=\{x:|x|_\infty\le r\}$, $S_s=\{x:|x|_\infty=s\}$ and $\mathcal O_s=\sigma(\sigma_x:|x|_\infty\ge s)$. Write $G(x)=\mu(\sigma_0\sigma_x)$, $g(r)=G(re_1)$ and $\chi_r=\sum_{x\in Q_r}G(x)$. The following scale estimates are the inputs for integer radii $1\le r\le R$.

* **Two-point estimates.** $\chi_r\le C r^3 g(r)$, $G(x)\le Cg(r)$ for $|x|_\infty\ge r$, and $G(x)\ge c_K g(r)$ for $|x|_\infty\le Kr$ with each fixed $K\ge1$. Also $g(R)/g(r)\le Cr/R$.
* **One-arm estimate.** The central magnetization in $Q_r$ with plus boundary is at most $C\sqrt{g(r)}$.

For clarity about the dependence on recent work, [LMX, Proposition 1.3 and (3.18)](https://arxiv.org/pdf/2612.27027v2#page=12) give these estimates under their uniform bubble bound
$$
 \sum_{x\in Q_r}G(x)^2\le C r^3 g(r)^2. \tag{UB}
$$
LMX cite [Huang, Theorem 5.1 and (3.9)](https://hexagonmath.org/pdf/2612.02399v2) for (UB). An alternative statement appears in [Chang, Liu, Ma and Xu, Theorem 2.11, (2.23) with (3.1)](https://hexagonmath.org/pdf/2612.02172v1#page=8), since their upper bound is $C\chi_r^2/r^3$ and $\chi_r/r^3\asymp g(r)$. These are preprint inputs. The latter source labels §3.5 a sketch. We do not independently certify the bubble theorem in either source. The proof below uses neither Huang's relative mixing theorem nor a conformal limit. The one-arm estimate can be supplied directly in place of using (UB) to obtain it.

**Lemma.** There are constants $L>2$, $C<\infty$ and $\delta>0$ such that for $R\ge Lr$ and any integrable $U$ on $Q_r$,
$$
 \|\mu(U\mid\mathcal O_R)-\mu U\|_\infty
 \le C(r/R)^\delta\mu|U|. \tag{1}
$$
In particular all assignments on $Q_r$ have conditional probabilities within the indicated relative error of their unconditional probabilities, uniformly over the exterior spins. By the spatial Markov property the conditioning can be restricted to $S_R$, a finite set all of whose configurations have positive probability. The conclusion also bounds the covariance with any integrable exterior observation $V$ by the right hand side of (1) times $\mu|V|$.

## 2. Entropy cost of two sets of plus pins

We provide details of the LMX argument to specify exactly what we need. In a finite ferromagnet with free zero-field law $\mu_J$, let $A,B$ be events pinning two disjoint sets to plus. Write $\nu=\mu_J(\cdot\mid A\cap B)$ and let $S$ be any separating vertex set disjoint from the pins. As in [LMX, Lemmas 4.1–4.2](https://arxiv.org/pdf/2612.27027v2#page=19),
$$
 \log\frac{\mu_J(A\cap B)}{\mu_J(A)\mu_J(B)}
 \le \sup_{h\ge0}\big[-\log\nu(e^{-X_h})\big],
 \qquad X_h=\sum_{z\in S}h_z\sigma_z . \tag{2}
$$

Indeed, minimize relative entropy with respect to $\mu_J$ at fixed site means $m$, and call the minimum $F_J(m)$. On the face with the forced spins fixed, the minimizer has full support and is an Ising law with additional fields. This follows by mixing with the product law of the given means to exclude zero probabilities on the face, then applying Lagrange multipliers. Differentiating the minimum in a bond $xy$ gives the difference of the original and minimizing bond expectations, since each minimizer is a trial law at neighboring couplings and the minimizer is unique and continuous. By [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/abs/2107.09243), also in the limit of pinned spins, this difference is at least $-m_xm_y$. Deleting bonds between $\{m>0\}$ and its complement therefore cannot raise $F_J(m)$.

If a law $\rho$ supported on $A\cap B$ has means $\le0$ on $S$, these deletions separate the pins. In the resulting zero-field model $A$ and $B$ are independent, and their probabilities are at most their original ones by Griffiths' inequalities applied to the expansions of the plus indicators. Thus
$$
 D(\rho\Vert\nu)-\log\mu_J(A\cap B)=D(\rho\Vert\mu_J)
 \ge F_J(m)\ge -\log\mu_J(A)-\log\mu_J(B).
$$
Minimizing $\nu(e^{-X_h})$ for $h\ge0$ gives a tilted law with means $\le0$ on $S$ and equality at sites with $h_z>0$. The minimum exists by the positive probability of all-minus spins on $S$. The tilted law has entropy relative to $\nu$ equal to the right hand side of (2), proving the claim. We apply (2) along finite free exhaustions with fixed $A,B,S$. The minimum passes to the limit because the probability of all minus on $S$ stays bounded below for these fixed sets, so the minimizing fields remain in a compact set.

Hereafter write $\nu=\mu(\cdot\mid A\cap B)$. Suppose a subset $T\subset S$ has diameter at most $K s$ in sup norm and $\max_{z\in T}\nu(\sigma_z)\le b\sqrt{g(s)}$. For $h\ge0$ supported in $T$ and $X=X_h\ne0$, the two-point floor and the zero-field fourth-moment bound $\mu(X^4)\le3\mu(X^2)^2$ of Lebowitz give
$$
 \mu|X|\ge\sqrt{\mu(X^2)/3}\ge c'_K\sqrt{g(s)}\sum h_z .
$$
The first inequality follows by Hölder. The upper half of $\nu$ in order of $X$ has mean at least $\mu|X|$, by stochastic domination of $\mu$ and spin symmetry. Split an atom at the median if necessary. Consequently the lower half $\nu_-$ has mean at most $2\nu X-\mu|X|$. For $b$ sufficiently small depending on $K$, $\theta=2\nu X/\mu|X|\in[0,1]$. The mixture $\rho=(1-\theta)\nu+\theta\nu_-$ has nonpositive mean of $X$, and its density differs from one by at most $\theta$. The entropy inequality gives
$$
 -\log\nu(e^{-X})\le D(\rho\Vert\nu)+\rho X\le\theta^2\le C_K b^2 . \tag{3}
$$
For $X=0$ the same bound holds trivially. For a partition into patches the bounds add, since the exponentials are decreasing functions and $\nu$ is associated. This construction is the one in LMX §4.2.

## 3. Bounded starting density

Let $A$ prescribe all plus on $Q_r$ and let $B$ prescribe all plus on $S_{4r+1}$. On $S_{2r}$ the jointly pinned means are bounded by $C\sqrt{g(r)}$, by comparison with a plus box of radius $\lfloor r/2\rfloor$ around each site and the two-point estimates. For large $r$, partition $S_{2r}$ into at most $C a^{-2}$ patches of diameter at most $2s$, where $s=\lfloor ar\rfloor$ for a small fixed $a>0$. The ratio $\sqrt{g(r)/g(s)}\le C\sqrt a$ makes (3) applicable to each patch. Thus (2) bounds the log ratio by a constant independent of $r$. For bounded $r$ finite energy suffices. As $A$ is increasing, all-plus exterior spins maximize its conditional probability. Hence
$$
 F=\mu(\mathbf 1_A\mid\mathcal O_{4r+1})/\mu(A)
 \quad\text{satisfies}\quad 0\le F\le C,\qquad\mu F=1. \tag{4}
$$
This is also a direct consequence of [LMX, Proposition 3.3](https://arxiv.org/pdf/2612.27027v2#page=12).

## 4. A separating surface with small bias

For $s\ge32r$ use the annulus $H_s=Q_{2s}\setminus Q_{\lfloor s/2\rfloor}$ and set
$$
 Z_s=\frac{\sum_{x\in H_s}\sigma_x}{|H_s|\sqrt{g(s)}} .
$$
Its squared norm is bounded by $C\chi_{4s}/(s^3g(s))\le C$. For $t\ge 8s$ the annuli are separated by at least $t/4$, so
$$
 |\mu(Z_s Z_t)|\le C\sqrt{g(t)/g(s)}\le C\sqrt{s/t}.
$$
On any finite list of scales with successive ratios eight, the Gram matrix has uniformly bounded row sums in absolute value. By duality and (4),
$$
 \sum_s|\mu(F Z_s)|^2\le C\mu(F^2)\le C. \tag{5}
$$
For example, apply Cauchy–Schwarz to $\mu(F\sum c_s Z_s)$ and use $2|c_sc_t|\le c_s^2+c_t^2$ in the squared norm.

Write $m_A(x)=\mu(\sigma_x\mid A)$. For every $z\in S_s$,
$$
 0\le m_A(z)\le C\sqrt{g(s)}\,\mu(F Z_s). \tag{6}
$$
To see the pointwise upper bound, choose distinct signed axes $i,j,k$ with $z\cdot i=s$ and $z\cdot j,z\cdot k\ge0$. From $z$ take successively $n_1,n_2,n_3$ steps along $-2i,-(i+j),-(i+k)$, with each $n_\ell$ between zero and $\lfloor s/32\rfloor$. Every step reflects the current point in the site plane through its midpoint and normal to the step. The plane has integer level for the respective primitive normal $i,i+j,i+k$, and the whole of $Q_r$ lies strictly on the inward side. Indeed the current projections on these normals stay above $s/2$ while those of $Q_r$ are at most $2r$. The pinned mean cannot decrease at such a step. In symmetric free domains, condition on the plane spins. The two sides are independent reflected copies before pinning, and the inward plus pins increase the inward conditional spin mean by association. Integrate with the plane law given $A$ and exhaust the lattice by symmetric domains. This argument works for diagonal planes because no nearest-neighbor edge jumps over a site plane. The final points are distinct and all belong to $H_s$. There are at least $c s^3$ of them, the other means are nonnegative, and the average over $H_s$ is $\sqrt{g(s)}\,\mu(F Z_s)$ by conditioning. This proves (6).

Now let $B$ prescribe all plus on $S_R$ with $R/r$ large. Take $s=32r\cdot8^j$ for $j\ge0$ with $s\le\sqrt{rR}$. For a sufficiently large ratio there are at least $c\log(R/r)$ choices. By (5) and (6) at one such scale
$$
 \max_{z\in S_s}m_A(z)\le C\sqrt{g(s)/\log(R/r)} .
$$
The mean due to $B$ alone on this shell is at most $C\sqrt{g(R)}$ by plus comparison in a box of radius $\lfloor R/3\rfloor$. At nonnegative fields GHS says the response to each field decreases as the other fields increase. Integrate and take the pinning limit to get $\nu(\sigma_z)\le m_A(z)+m_B(z)$. Therefore
$$
 \max_{z\in S_s}\nu(\sigma_z)
 \le C\sqrt{g(s)}\left((\log(R/r))^{-1/2}+(r/R)^{1/4}\right).
$$
Apply (3) with the entire $S_s$ as a single patch of diameter $2s$. By (2) and association,
$$
 1\le\frac{\mu(A\cap B)}{\mu(A)\mu(B)}
 \le \exp\!\left(\frac{C}{\log(R/r)}\right) . \tag{7}
$$

## 5. Arbitrary assignments and iteration

Let $p(a,b)$ denote the joint mass of assignments on $Q_r,S_R$ and let $p_1,p_2$ be its marginals. A sign as an argument denotes a constant assignment. Spin symmetry and Griffiths' second inequality give
$$
 \frac{p(+,+)+p(+,-)}{2p_1(+)p_2(+)}\ge1 .
$$
Indeed, sum the two constant-sign indicators on each set. Their expansions have only even spin products, all with nonnegative coefficients. In particular, if the upper ratio in (7) is at most $1+\varepsilon$, the opposite-sign ratio is at least $1-\varepsilon$.

We give the cross-ratio argument of [Huang, Lemma 14.5](https://hexagonmath.org/pdf/2612.02399v2#page=72) explicitly. For a pair of disjoint finite sets the joint masses satisfy
$$
 \frac{p(a,b)p(a',b')}{p(a,b')p(a',b)}
 \le\frac{p(+,+)p(-,-)}{p(+,-)p(-,+)} . \tag{8}
$$
To check this, write $H_a(b)=\log(p(a,b)/p(-,b))$. Both $H_a$ and $H_+-H_a$ are increasing in $b$ by telescoping single-spin conditional log odds and using FKG. Thus $H_a(b)-H_a(b')\le H_+(+)-H_+(b')$ and $H_{a'}(b')-H_{a'}(b)\le H_+(b')-H_+(-)$. Addition proves (8). The argument also holds in external fields.

By (7) and spin symmetry, at $R\ge Lr$ the right side of (8) is bounded by $((1+\varepsilon)/(1-\varepsilon))^2$ for any fixed small $\varepsilon>0$ if the integer $L$ is sufficiently large. The reciprocal is bounded the same way by exchanging two assignments. Sum the cross-multiplied inequalities over $a',b'$ to bound $p(a,b)/(p_1(a)p_2(b))$ above and below. Choose $\varepsilon$ so the upper bound is at most $3/2$, hence the lower bound is at least $1/2$. This proves the fixed-ratio assertion
$$
 \|\mu(U\mid\mathcal O_R)-\mu U\|_\infty\le\tfrac12\mu|U|,
 \qquad R\ge Lr . \tag{9}
$$

Finally the centered conditional expectation in (9) is supported on $S_R$. Apply (9) repeatedly on the radii $r,Lr,\ldots,L^j r$ using the tower property, centering at the first step. After $j\ge1$ steps the supremum norm is bounded by $2^{-j}\mu|U|$. For $L^j r\le R$ conditioning further contracts that norm. Taking the largest such $j$ proves (1) with $\delta=\log 2/\log L$.

The proof does not identify an optimal power. Its use of (7) to obtain (9) requires only that the upper ratio tend to one uniformly as $R/r$ tends to infinity.
