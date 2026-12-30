# From a critical boundary estimate to a uniform nonlinear response operator

## Statement and inputs

Take the isotropic zero-field nearest-neighbor model on $\mathbb Z^3$ at its critical dimensionless coupling $\beta_c$. Let $\mu$ denote its free Gibbs state. Write $Q_R(x)=x+([-R,R]^3\cap\mathbb Z^3)$ and $P$ for orthogonal projection of $\mathbb R^3$ onto $T=\{u:\sum u_i=0\}$. Define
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

The main additional input in this note is the following bound for some $0<\eta\le1/2$ and all $R\ge1$, with conditioning on **all** exterior spins:
$$
 \|f_R(x)\|_\infty\le C R^{-3/2-\eta},\qquad
 f_R(x)=\mu[D(x)\mid\sigma_{Q_R(x)^c}]. \tag{A}
$$
The [diagonal reflection argument](exterior.md) proves (A) with $\eta=1/2$ under the scale estimates in the [mixing note](mixing.md). Here we give the implication for the full range of $\eta$. The Gibbs property makes $f_R(x)$ a function of the outer neighbor boundary, and finite energy makes any almost-sure bound on this finite set valid for all boundary assignments.

The only additional assumption used for a **power rate** is a mixing estimate. For $0<\delta\le1$, all spin-even functions $V$ in $Q_s(x)$ and $S\ge C_0 s$, assume
$$
 \big\|\mu[V\mid\sigma_{Q_S(x)^c}]-\mu V\big\|_\infty\le C(s/S)^\delta\mu|V|. \tag{B}
$$
The relative estimate (M) supplies (B). For this part alone it suffices to have the corresponding absolute error for the products of two components of $D$, for which the absolute moments are bounded. A qualitative little-oh statement below uses uniqueness of the critical Gibbs measure in place of (B).

**Theorem.** Under (A) and (B), uniformly for every finitely supported $a$ with $m=\|a\|_\infty$ sufficiently small,
$$
 \boxed{\ \|\mu_a[D(\cdot)]-K*a\|_2\le C m^{\eta\delta/18}\|a\|_2.\ } \tag{1}
$$
For $\eta=1/2$ the exponent is $\delta/36$. The norm includes every site outside the support of the perturbation. Consequently
$$
 \left|L(a)-\tfrac12\mu(X_a^2)\right|
 \le C m^{\eta\delta/18}\|a\|_2^2. \tag{2}
$$
The estimate is uniform in support size, geometry and relative directions at different sites. In addition $0\le L(a)\le C\|a\|_2^2$ for **all** finite arrays. With (A) and uniqueness alone, (1) and (2) hold with $o(1)$ in place of $C m^{\eta\delta/18}$.

## 1. Conditional centering and a subgaussian estimate

For any scalar random variable $Y$ define its subgaussian scale $\operatorname{sg}(Y)$ as the least $s\ge0$ for which $\mu(e^{tY})\le e^{t^2s^2/2}$ for all real $t$. This scale is subadditive by Hölder with exponents $(s_1+s_2)/s_i$, using limiting exponents if necessary. For each $r\ge1$ the local vector
$$
 J_r(x)=f_r(x)-f_{2r}(x)
$$
is bounded by $C r^{-3/2-\eta}$ and has conditional mean zero given the exterior of $Q_{2r}(x)$ by the tower property. Split centers into residue classes modulo $4r+3$ in each coordinate. In one class, condition on the exterior of the union of $Q_{2r}(x)$ over the finitely many contributing sites. Their interiors are conditionally independent, and their outer neighbor boundaries belong to the conditioning set. Each increment is measurable in its own cube and its outer boundary, and its conditional mean is zero. Thus the conditional Hoeffding bound on that class has scale at most $C r^{-3/2-\eta}(\sum_{x\text{ in class}} |b_x|^2)^{1/2}$ for the sum weighted by $b_x$. Summing scales and applying Cauchy–Schwarz over at most $(4r+3)^3$ classes gives $C r^{-\eta}\|b\|_2$.

The same argument at radius one applies to $D(x)-f_1(x)$ with a constant bound. For any fixed finite array $b$, the telescoping identity $f_R=\sum_{j\ge0}J_{2^jR}$ converges uniformly by (A). Sum the geometric series of scales to obtain
$$
 \operatorname{sg}(X_b)\le C\|b\|_2,\qquad
 \operatorname{sg}\left(\sum_x b_x\cdot f_R(x)\right)\le C R^{-\eta}\|b\|_2. \tag{3}
$$
In particular Jensen and (3) give $0\le L(a)\le C\|a\|_2^2$. Convexity in the scalar tilt gives
$$
 H(\mu_a\mid\mu)=\mu_a(X_a)-L(a)\le L(2a)-2L(a)\le C\|a\|_2^2.
$$
For any variable $Y$ of subgaussian scale $s$, Jensen applied to the change of measure gives $\pm t\mu_a(Y)\le H(\mu_a\mid\mu)+t^2s^2/2$ for $t>0$. Optimizing and using (3) shows
$$
 \left|\mu_a\sum_x b_x\cdot f_R(x)\right|\le C R^{-\eta}\|a\|_2\|b\|_2. \tag{4}
$$

## 2. Stability of nearby second moments

First, (A) implies $\|K(z)\|\le C(1+|z|_\infty)^{-3-2\eta}$. For $|z|_\infty\ge6$, condition successively at the two ends at radius $\lfloor |z|_\infty/3\rfloor$. The first conditional mean is supported on the outer neighbor boundary of its cube, hence measurable outside the other cube. Applying (A) twice proves the bound. In particular the absolute covariance tail beyond $R$ is $O(R^{-2\eta})$.

For $0<m\ll1$ take $S=\lfloor m^{-1/4}\rfloor$ and $R\ge1$ with $S\ge C_0(2R+3)$. Given the exterior of $Q_S(x)$, the conditional distribution under $\mu_a$ differs from the original Gibbs kernel by a normalized exponential of $\sum_{z\in Q_{S+1}(x)}a_z\cdot D(z)$, since all other terms are exterior measurable. The resulting conditional density differs uniformly from one by $O(m S^3)=O(m^{1/4})$. Thus for $|x-y|_\infty\le2R+2$, applying (B) to each component of $D(x)D(y)^\top$ gives
$$
 \|\mu_a[D(x)D(y)^\top]-K(x-y)\|\le \epsilon,\qquad
 \epsilon=C\big[(R/S)^\delta+m^{1/4}\big]. \tag{5}
$$
This estimate is uniform in all finite supports. No centering in the tilted state is required.

For the qualitative version, fix $R$. As $m\downarrow0$ the left side in (5) tends to zero uniformly over the indicated pairs and all finite arrays, by compactness. Indeed translate $x$ to the origin, pass to a subsequence with fixed displacement, and take a weak limit of the translated tilted laws. Every fixed finite conditional specification converges uniformly to the unperturbed specification, since only finitely many terms touch its domain. Hence the limit obeys the original Gibbs equations and equals $\mu$ by uniqueness. This proves (5) with $\epsilon=\epsilon_R(m)=o_R(1)$.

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
Equation (5) estimates the difference of $\mu_a[D(x)Y_x]$ and $\sum_{y\in N_x}K(x-y)a_y$ by $C\epsilon\,A_x$. The omitted convolution tail costs $C R^{-2\eta}\|a\|_2$ in $\ell^2$ by (A). To remove $f_R(x)$ from the product in (6), use
$$
 \mu_a(Y_x^2)\le C\sum_{y\in N_x}|a_y|^2+C\epsilon\,A_x^2.
$$
Indeed the first term bounds the unperturbed second moment by summability of $K$, and the second bounds its change by (5). By (A) and Cauchy–Schwarz,
$$
 \left(\sum_x|\mu_a[f_R(x)Y_x]|^2\right)^{1/2}
 \le C R^{-3/2-\eta}\left(\sum_x\mu_a(Y_x^2)\right)^{1/2}
 \le C (R^{-\eta}+R^{3/2-\eta}\sqrt\epsilon)\|a\|_2. \tag{8}
$$
Combining (4), (6)–(8), and dualizing (4) against arbitrary finite arrays $b$, gives
$$
 \|\mu_a[D(\cdot)]-K*a\|_2
 \le C\left(R^{-\eta}+R^{3/2-\eta}\sqrt\epsilon+R^3\epsilon+m R^6\right)\|a\|_2. \tag{9}
$$
For small nonzero $m$ take $R=\lfloor m^{-\delta/18}\rfloor$. Then $R^{-\eta}=O(m^{\eta\delta/18})$ and $R^3\epsilon=O(m^{\delta/36})$ because $\delta(1/4-\delta/18)-\delta/6\ge\delta/36$ and $1/4-\delta/6\ge\delta/36$. Also $R^{3/2-\eta}\sqrt\epsilon=(R^3\epsilon)^{1/2}R^{-\eta}$, and $mR^6=O(m^{2/3})$. This proves (1). For the qualitative result first send $m$ to zero at fixed $R$, then $R$ to infinity. Integrating $\frac{d}{ds}L(sa)=\sum_x a_x\cdot\mu_{sa}[D(x)]$ from zero to one gives (2).
