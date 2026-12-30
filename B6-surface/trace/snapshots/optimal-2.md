# Critical relative mixing with a logarithmic loss

The assumptions and notation are those of the [mixing appendix of #14757](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md). We use its two-point estimates, plus-boundary one-arm upper bound, and §§2 and 5. In particular we start with its relative mixing estimate at some positive power. The new step is to apply the separating-surface estimate recursively, placing the separator using the current upper bound for the inner pins. The two-copy argument at the end follows the spin-even case of [Huang, §14.5](https://hexagonmath.org/pdf/2612.02399v2#page=76). No sharp relative mixing estimate is assumed.

Write $Q_r=[-r,r]^3\cap\mathbb Z^3$, $S_r=Q_r\setminus Q_{r-1}$, $\mathcal O_R=\sigma(\sigma_z:|z|_\infty\ge R)$, $g(r)=\mu(\sigma_0\sigma_{re_1})$ and $\ell(X)=1+\log X$. Here $\mu$ is the isotropic zero-field critical free state.

**Proposition.** There are an integer $C_*\ge4$ and constants $C,p<\infty$ such that, for $r\ge1$ and $R\ge C_* r$, $X=R/r$ and integrable $V$ supported on $Q_r$,
$$
 \|\mu[V\mid\mathcal O_R]-\mu V\|_\infty
 \le C X^{-1/2}\ell(X)^p\,\mu|V|. \tag{M1}
$$
If $V$ is invariant under the global spin flip, then
$$
 \|\mu[V\mid\mathcal O_R]-\mu V\|_\infty
 \le C X^{-1}\ell(X)^{2p}\,\mu|V|. \tag{M2}
$$
The powers of the logarithm are fixed independently of both radii.

**Application to arbitrary exterior spins.** For any spin-even $V$ in $Q_l(x)$ and all integers $s\ge l\ge1$, (M2) gives
$$
 \sup_\xi |\mu[V\mid\sigma_{Q_s(x)^c}=\xi]-\mu V|
 \le C (l/s)\ell(s/l)^{2p}\|V\|_\infty . \tag{E}
$$
Use $r=l$, $R=s+1$ and translation invariance when $s+1\ge C_*l$. For the remaining bounded ratios use $2\|V\|_\infty$ and increase $C$. The conditional expectation denotes the critical Gibbs kernel in the cube. It depends only on the outer neighbor boundary and every assignment on that finite set has positive probability. Thus the bound holds for every exterior configuration, even under any pins outside the cube. It also holds for this same conditional kernel inside any finite domain containing $Q_s(x)$, with arbitrary fixed spins off the domain. The comparison mean on the right of the difference is always the unpinned critical mean. No pins are allowed inside the conditioning cube.

## 1. A recursive bound for two all-plus assignments

Let $A$ pin all of $Q_r$ to plus and $B$ all of $S_R$ to plus. Put
$$
 D(r,R)=\frac{\mu(A\cap B)}{\mu(A)\mu(B)}-1.
$$
By association and [#14757, mixing appendix, (1)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md), for some $0<d\le1/4$, $C_0\ge1$ and all $R\ge C_* r$, choosing $C_*$ at least the starting ratio there,
$$
 0\le D(r,R)\le C_0 (r/R)^d. \tag{M3}
$$
When $D(r,R)\le1/2$, every assignment ratio on $Q_r,S_R$ differs from one by at most $C D(r,R)$. Indeed, by spin reversal and the Griffiths inequality for the two constant-sign indicators, the opposite-sign ratio is at least $1-D(r,R)$. The extremal cross-ratio inequality (8) of the same appendix thus bounds each cross ratio and its reciprocal by $[(1+D)/(1-D)]^2$. Summing after clearing denominators gives the same bounds on the joint mass divided by the product mass. The Gibbs property extends the estimate to the whole exterior. We use this first at an intermediate radius.

**Claim.** There are fixed $K\ge\max(C_*,16)$ and $C_1\ge1$ such that for every integer $u$ with $u/r\ge K$ and $R/u\ge K$,
$$
 D(r,R)\le C_1\left(D(r,u)^2+u/R\right). \tag{M4}
$$

Use $S_{4u}$ as separator. For $z\in S_{4u}$ let $P_z$ be the conditional mean of $\sigma_z$ given the exterior of $Q_u(z)$. It is supported on the outer neighbor boundary of this cube, hence measurable in $\mathcal O_u$. It has mean zero and $\|P_z\|_\infty\le C\sqrt{g(u)}$ by monotonicity and the critical plus-boundary estimate. The event $A$ is exterior to $Q_u(z)$, so
$$
 0\le \mu(\sigma_z\mid A)=\mu(P_z\mid A)
 \le C D(r,u)\sqrt{g(u)} .
$$
Here (M3) makes the intermediate assignment estimate applicable for $K$ large. For the outer event, comparison with a plus box of radius $\lfloor R/3\rfloor$ at $z$ gives
$$
 0\le \mu(\sigma_z\mid B)\le C\sqrt{g(R)}
 \le C\sqrt{g(u)}\sqrt{u/R}.
$$
We used the fixed-ratio pair comparison and $g(R)/g(u)\le C u/R$. By GHS, the jointly pinned mean is at most the sum of the two means. This follows first by increasing the two nonnegative pinning fields from zero and integrating the monotonicity of the response, then sending the fields to infinity.

The separator estimate [#14757, mixing appendix, (2)–(3)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/mixing.md) applies to $S_{4u}$ as a single patch of diameter $8u$. Its hypothesis is that all jointly pinned means on the patch are bounded by $b\sqrt{g(u)}$ with $b$ sufficiently small for this fixed diameter ratio. Above we obtained $b=C[D(r,u)+\sqrt{u/R}]$, which is uniformly small by (M3) on increasing $K$. The estimate gives $\log(1+D(r,R))\le C b^2$. This proves (M4).

## 2. Closing the estimate uniformly in both radii

We give the induction including its starting range to avoid a dependence of the constant on the number of iterations. Write $q=1-d/2<1$. Fix $p\ge1$ large enough that
$$
 8 C_1^2 q^{2p}\le1/2 .
$$
Choose a sufficiently large fixed $X_0$ and put
$$
 A_0=C_0 X_0^{1/2-d},\qquad k=A_0/(8 C_1).
$$
For all $X\ge X_0$ and $r\ge1$ let
$$
 u=\lceil r k\sqrt X\,\ell(X)^p\rceil,\qquad Y=u/r.
$$
Then
$$
 k\sqrt X\,\ell(X)^p\le Y\le 2k\sqrt X\,\ell(X)^p,\qquad
 K\le Y\le X/K,\qquad \ell(Y)\le q\ell(X). \tag{M5}
$$
Indeed the rounded expression grows past $K$. For the upper bounds use $X_0^{1/2-d}\le X^{1/2-d}$ to bound $Y$ by a fixed constant times $X^{1-d}\ell(X)^p$. For all sufficiently large $X_0$ this is at most $X^{1-3d/4}$ for every $X\ge X_0$, giving both upper bounds in (M5).

At fixed $r$ induct on the integer $R\ge C_* r$ to show
$$
 D(r,R)\le A_0 X^{-1/2}\ell(X)^p .
$$
For $X\le X_0$ this follows from (M3). Otherwise $C_* r\le u<R$, and (M4) and the inductive bound give
$$
 \frac{\sqrt X\,D(r,R)}{\ell(X)^p}
 \le C_1\left(\frac{A_0^2}{k}q^{2p}+2k\right)
 \le \frac{A_0}{2}+\frac{A_0}{4}.
$$
This proves the claim. Applying the assignment comparison from §1 for large $X$, and the original relative mixing bound for the remaining bounded interval, gives (M1).

## 3. Two copies for spin-even observables

We include the reduction to (M1) to specify where the square of the estimate enters. First let $V,W$ be bounded local functions on $Q_r$ and the exterior of $Q_{R-1}$ respectively, with $V$ spin-even. Work in a larger finite free box. For independent samples $\sigma,\tau$ let
$$
 s_x=(\sigma_x+\tau_x)/2,\qquad t_x=(\sigma_x-\tau_x)/2.
$$
The identity $2\operatorname{Cov}(V,W)=\mathbb E[(V(\sigma)-V(\tau))(W(\sigma)-W(\tau))]$ holds in the box. At each site exactly one of the two signs $s,t$ is active. Given the active set $L$ of $s$, the two sign systems are independent zero-field Ising systems on the induced graphs on $L$ and $L^c$ with doubled couplings. The law of $L$ is positively associated. Its weight is $Z(L)Z(L^c)$, up to normalization. Adding isolated inactive spins changes each partition function by a modular factor. Its logarithm is then supermodular in the active set because the gain from revealing the incident edges of a new vertex increases with the existing set by the two Griffiths inequalities. Complementation preserves supermodularity, so the lattice FKG inequality applies.

Use independent zero-field random-cluster configurations given the supports and fair signs on their components. If no $t$ component meets both $Q_r$ and the exterior of $Q_{R-1}$, reverse the signs on all $t$ components meeting $Q_r$. This exchanges the two samples there while keeping $W$ unchanged. Reversing $s$ instead exchanges the samples and flips both spins, which also reverses the first difference since $V$ is spin-even. Both systems must therefore connect $S_r$ to $S_R$ for a nonzero conditional contribution. Their crossing probabilities given $L$ are oppositely monotone by random-cluster comparison on induced subgraphs. Hence association and conditional independence bound the probability of both crossings by the product of the two single-system probabilities.

For either system, require all sites of $S_r,S_R$ to be active and the signs to be constant separately on each shell. The conditional probability of this requirement increases with the active set of that system. It vanishes for missing sites and otherwise its indicator has an expansion with nonnegative coefficients in even spin products, to which Griffiths applies. Biasing the support by this probability increases its mean crossing probability by association. On the selected supports, forcing equality of signs within each shell is wiring the shell by infinitely strong positive bonds. This can only increase connectivity. In the wired system the connection probability is the mean product of the two common signs.

Let $p(i,j)$ be the original one-copy probabilities of the two constant shell assignments with respective signs $i,j$. The weights of the common signs under this requirement are proportional to $p(i,j)^2$ for $s$ and to $p(i,j)p(-i,-j)=p(i,j)^2$ for $t$. Exhaust the finite free boxes. By (M1), $p(i,j)$ in the limit equals the product of the two shell probabilities times $1+O(X^{-1/2}\ell(X)^p)$. By spin reversal the product of marginal probabilities does not depend on $i,j$. Thus the mean common-sign product is at most $C X^{-1/2}\ell(X)^p$ for large $X$. Squaring this bound gives
$$
 |\operatorname{Cov}_\mu(V,W)|
 \le C X^{-1}\ell(X)^{2p}\|V\|_\infty\|W\|_\infty . \tag{M6}
$$

Finally take $R\ge2C_*^3 r$. Replace $V$ by its conditional mean on $S_{C_*r}$ and $W$ by its conditional mean on $S_{\lfloor R/C_*\rfloor}$. These replacements preserve the covariance by nearest-neighbor separation and preserve the spin parity of $V$. Both sup norms are at most constants times their original first absolute moments by the relative density estimate (1) of #14757 at ratios at least $C_*$. For the outer function use that density bound in the reverse direction by testing against each inner shell assignment. The replacements are functions of finite sets and work for integrable tests as well. Apply (M6) at the new radii, whose ratio is at least $C_*$ and comparable to $X$ up to fixed constants. For $C_*\le X<2C_*^3$ use the original relative mixing estimate, enlarging the constant. Testing the resulting covariance inequality against arbitrary exterior indicators proves (M2).
