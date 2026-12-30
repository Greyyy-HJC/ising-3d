# From a critical boundary estimate to a uniform nonlinear response operator

## Statement and inputs

Take the isotropic zero-field nearest-neighbor model on $\mathbb Z^3$ at its critical dimensionless coupling $\beta_c$. Let $\mu$ denote its free Gibbs state. Write $Q_R(x)=x+[-R,R]^3\cap\mathbb Z^3$ with the evident translated-cube convention and $P$ for orthogonal projection of $\mathbb R^3$ onto $T=\{u:\sum u_i=0\}$. Define
$$
 E_i(x)=\tfrac12\sigma_x(\sigma_{x+e_i}+\sigma_{x-e_i}),\qquad D(x)=P E(x),\qquad
 K(x-y)=\mu[D(x)D(y)^\top].
$$
The vector $D$ has zero mean by permutation invariance. For any finitely supported array $a:\mathbb Z^3\to T$ put
$$
 X_a=\sum_x a_x\cdot D(x),\qquad L(a)=\log\mu(e^{X_a}),\qquad
 d\mu_a=e^{X_a-L(a)}d\mu.
$$
All sequence norms use counting measure and Euclidean fiber norms.

The main additional input in this note is the following bound at all $R\ge1$, with conditioning on **all** exterior spins:
$$
 \|f_R(x)\|_\infty\le C R^{-2},\qquad
 f_R(x)=\mu[D(x)\mid\sigma_{Q_R(x)^c}]. \tag{A}
$$
For coordinate-reflection-odd observations an estimate of this kind occurs in [Huang, Theorem 14.12](https://hexagonmath.org/pdf/2612.02399v2#page=76). A separate proof is needed for the diagonal-reflection-odd contrasts in (A). The results here specify the implication of (A).

Two further inputs are used for an explicit rate.

* The critical covariance bound $\|K(z)\|\le C(1+|z|_\infty)^{-5}$ follows from [#13269, Theorem 1 and polarization](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md). In fact (A) gives the sufficient weaker power four by conditioning at both ends in disjoint cubes. Indeed $f_R(x)$ depends only on the exterior boundary by the Gibbs property. Replace $D(x)$ by $f_R(x)$ within its pairing with $D(y)$ and then $D(y)$ by $f_R(y)$ for $R=\lfloor|x-y|_\infty/3\rfloor$ and $|x-y|_\infty\ge6$. Thus we use only summability and an $O(R^{-1})$ absolute tail.
* We use the zero-field specialization of [#9194, regularity, equation (1)](https://github.com/fykuang02/open-problem/blob/fe1f15ece885f732bf605f5b74fa7cd08e85752a/problems/PC-627/layer-comparison/regularity.md) for isotropic couplings. For the infinite-volume free pair functions $G_\beta$ and small $m>0$,
$$
 \sup_z\big(G_{\beta_c+m}(z)-G_{\beta_c-m}(z)\big)\le C\sqrt m. \tag{B}
$$
The qualitative statements with a little-oh error only need convergence to zero here.

**Theorem.** Under (A) and (B), uniformly for every finitely supported $a$ with $m=\|a\|_\infty$ sufficiently small,
$$
 \boxed{\ \|\mu_a[D(\cdot)]-K*a\|_2\le C m^{1/14}\|a\|_2.\ } \tag{1}
$$
This includes every site outside the support of the perturbation. Consequently
$$
 \left|L(a)-\tfrac12\mu(X_a^2)\right|
 \le C m^{1/14}\|a\|_2^2. \tag{2}
$$
The estimate is uniform in support size, geometry and relative directions at different sites. In addition $0\le L(a)\le C\|a\|_2^2$ for **all** finite arrays. If the right side of (B) is replaced by an unspecified modulus tending to zero, (1) and (2) hold with $o(1)$ in place of $C m^{1/14}$.

## 1. Conditional centering and a subgaussian estimate

For any scalar random variable $Y$ define its subgaussian scale as the least $s\ge0$ for which $\mu(e^{tY})\le e^{t^2s^2/2}$ for all real $t$. This scale is subadditive by Hölder with exponents $(s_1+s_2)/s_i$, using limiting exponents if necessary. For each $r\ge1$ the local vector
$$
 J_r(x)=f_r(x)-f_{2r}(x)
$$
is bounded by $C r^{-2}$ and has conditional mean zero given the exterior of $Q_{2r}(x)$ by the tower property. Split centers into residue classes modulo $4r+3$ in each coordinate. In one class, condition on the exterior of the union of $Q_{2r}(x)$ over the finitely many contributing sites. Their interiors are conditionally independent, and their outer neighbor boundaries belong to the conditioning set. Each increment is measurable in its own cube and its outer boundary, and its conditional mean is zero. Thus the conditional Hoeffding bound on that class has scale at most $C r^{-2}(\sum_{x\text{ in class}} |b_x|^2)^{1/2}$ for the sum weighted by $b_x$. Summing scales and applying Cauchy–Schwarz over at most $(4r+3)^3$ classes gives $C r^{-1/2}\|b\|_2$.

The same argument at radius one applies to $D(x)-f_1(x)$ with a constant bound. For any fixed finite array $b$, the telescoping identity $f_R=\sum_{j\ge0}J_{2^jR}$ converges uniformly by (A). Sum the geometric series of scales to obtain
$$
 \operatorname{sg}(X_b)\le C\|b\|_2,\qquad
 \operatorname{sg}\left(\sum_x b_x\cdot f_R(x)\right)\le C R^{-1/2}\|b\|_2. \tag{3}
$$
In particular Jensen and (3) give $0\le L(a)\le C\|a\|_2^2$. Convexity in the scalar tilt gives
$$
 H(\mu_a\mid\mu)=\mu_a(X_a)-L(a)\le L(2a)-2L(a)\le C\|a\|_2^2.
$$
For any variable $Y$ of subgaussian scale $s$, Jensen applied to the change of measure gives $\pm t\mu_a(Y)\le H(\mu_a\mid\mu)+t^2s^2/2$ for $t>0$. Optimizing and using (3) shows
$$
 \left|\mu_a\sum_x b_x\cdot f_R(x)\right|\le C R^{-1/2}\|a\|_2\|b\|_2. \tag{4}
$$

## 2. Stability of the second moments under an inhomogeneous tilt

Tilting by $X_a$ changes the coupling of $x,x+e_i$ by $(a_{x,i}+a_{x+e_i,i})/2$, so every coupling lies in $[\beta_c-m,\beta_c+m]$, a positive interval for small $m$. On finite free boxes containing the perturbation, couple the random-cluster measures with cluster weight two for these couplings, the unperturbed model and the two endpoints. They can all be put between the same ordered extremal configurations. For example, run a common uniform heat-bath update for each bond. Its conditional open probability is $p$ when the endpoints are otherwise connected and $p/(2-p)$ when disconnected, with $p=1-e^{-2K_e}$. These probabilities preserve the indicated order, and finite-volume stationarity follows by taking limits.

Given the bonds, independent fair signs on connected components show that the spin product for a set $A$ has conditional mean equal to the indicator that every component meets $A$ evenly. This indicator depends only on the connectivity partition of $A$. If this partition agrees at the two endpoints it agrees in the middle as well. Thus the change of an even product between the tilted and the unperturbed model is bounded in absolute value by the sum over unordered pairs in $A$ of differences of the two endpoint connection probabilities, which are raw spin pairs. Cancel any repeated spins first. Free-box exhaustion gives the prescribed $\mu_a$ by the bounded local change of measure for fixed $a$. By (B), for $|A|\le4$ the product error is $O(\sqrt m)$ uniformly in its sites. Expanding the two local contrasts gives
$$
 \|\mu_a[D(x)D(y)^\top]-K(x-y)\|\le C\sqrt m. \tag{5}
$$
No centering in the tilted state is required.

## 3. Response at fixed radius and optimization

For each $x$ use $N_x=Q_{R+1}(x)$ and define
$$
 Y_x=\sum_{y\in N_x}a_y\cdot D(y),\qquad
 A_x=\sum_{y\in N_x}|a_y|,\qquad H_R(x)=D(x)-f_R(x).
$$
The variable $X_a-Y_x$ is measurable outside $Q_R(x)$. Conditional centering therefore gives the exact identity $\mu_a[H_R(x)e^{-Y_x}]=0$. Since $|Y_x|\le C A_x\le C R^3m$, for $R^3 m\le 1$ Taylor's formula yields
$$
 \mu_a H_R(x)=\mu_a[H_R(x)Y_x]+O(A_x^2). \tag{6}
$$
All constants are independent of $a,R,x$. By finite-range convolution,
$$
 \|A\|_2\le C R^3\|a\|_2,\qquad \|A^2\|_2\le C m R^6\|a\|_2. \tag{7}
$$
Equation (5) estimates the difference of $\mu_a[D(x)Y_x]$ and $\sum_{y\in N_x}K(x-y)a_y$ by $C\sqrt m\,A_x$. The omitted convolution tail costs $C R^{-1}\|a\|_2$ in $\ell^2$ by (A). To remove $f_R(x)$ from the product in (6), use
$$
 \mu_a(Y_x^2)\le C\sum_{y\in N_x}|a_y|^2+C\sqrt m\,A_x^2.
$$
Indeed the first term bounds the unperturbed second moment by summability of $K$, and the second bounds its change by (5). By (A) and Cauchy–Schwarz,
$$
 \left(\sum_x|\mu_a[f_R(x)Y_x]|^2\right)^{1/2}
 \le C R^{-2}\left(\sum_x\mu_a(Y_x^2)\right)^{1/2}
 \le C (R^{-1/2}+m^{1/4}R)\|a\|_2. \tag{8}
$$
Combining (4), (6)–(8), and dualizing (4) against arbitrary finite arrays $b$, gives
$$
 \|\mu_a[D(\cdot)]-K*a\|_2
 \le C\left(R^{-1/2}+R m^{1/4}+R^3m^{1/2}+m R^6\right)\|a\|_2. \tag{9}
$$
For nonzero small $m$ take $R=\lfloor m^{-1/7}\rfloor$. The four exponents in order are $1/14,3/28,1/14,1/7$, which proves (1). If (B) is merely qualitative, replace $m^{1/2}$ by the modulus and $m^{1/4}$ by its square root in (9). First send $m$ to zero at fixed $R$, then $R$ to infinity. Integrating $\frac{d}{ds}L(sa)=\sum_x a_x\cdot\mu_{sa}[D(x)]$ from zero to one gives (2).
