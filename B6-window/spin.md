# Stability of the spin field past the scale of statistical detection

Use [the growing-window experiment](experiment.md) and its notation. Assume (A) with $\eta=1/2$ and (M) with $0<\delta\le1$. All limits below are uniform for $h\in T$, $|h|\le C_* n^{-3/2+\lambda}$, $\lambda=\delta/1000$, for fixed $C_*$. No existence or uniqueness of a continuum spin field is needed.

## 1. Observables with small single-site oscillations

For $F$ on $Q_n$ let $d_x(F)$ be the largest absolute change of $F$ under flipping the spin at $x$, and set $d_x=0$ off $Q_n$. If $|F_n|\le1$ and
$$
 n^{\lambda+3\delta/40}\|d(F_n)\|_2\longrightarrow0,
 \qquad\text{then}\qquad
 \nu_h F_n-\mu F_n\longrightarrow0. \tag{20}
$$
This holds for any translation-invariant perturbed Gibbs state. It contrasts with the full laws on $Q_n$, whose total variation distance tends to one when $\sqrt{V_n}|h|\to\infty$ in this range. Indeed by (14) their likelihood under $\mu_n$ tends to zero in probability, since $Z_n/\sqrt{V_n}$ is tight and $\kappa>0$. Integrating the minimum of one and the likelihood proves the assertion.

**Proof.** By §3 of the experiment it suffices to use the tilt by $Y_I$ under $\mu$. Denote its interpolation by $\rho_t=e^{tY_I}\mu/\mu(e^{tY_I})$, $0\le t\le1$. Let $U_x=h\cdot H_x$, $B_x=\sum_{y\in I\cap Q_{2R+1}(x)}U_y$, and $J=\sum_{x\in I}U_xB_x$. Replace $F=F_n$ by $F^{(x)}$ obtained by fixing the spins of $Q_R(x)$ to plus. Then $\rho_t[F^{(x)}U_x e^{-tB_x}]=0$ by conditional centering. The replacement costs at most $\sum_{z\in Q_R(x)}d_z(F)$. Expanding the exponential, using $|U_x|\le C m$, $|B_x|\le C mR^3=o(1)$, and subtracting the corresponding identity with $F=1$, gives
$$
 \left|\frac{d}{dt}\rho_t F-t\operatorname{Cov}_{\rho_t}(F,J)\right|
 \le C\left(m n^{3/2} R^3\|d(F)\|_2+n^3m^3R^6\right). \tag{21}
$$
Indeed each $z$ occurs at most $C R^3$ times in the replacement sum and $\|d\|_1\le\sqrt{V_n}\|d\|_2$.

Each product $U_xU_y$ in $J$ is supported in $Q_{3R+2}(x)$. Exactly as for (16), its conditional expectation under $\rho_t$ given the exterior of $Q_S(x)$ is within $C m^2\epsilon$ of its critical mean, where $\epsilon=(R/S)^\delta+mS^3$. Thus two products with centers at distance greater than $2S$ have covariance bounded by $C m^4\epsilon$. For closer pairs use $C m^4$. Counting at most $C R^3$ terms per center gives
$$
 \sqrt{\operatorname{Var}_{\rho_t}J}
 \le C n^3m^2R^3\sqrt{\epsilon+(S/n)^3}. \tag{22}
$$
The contribution from $(R/S)^\delta$ has exponent $2\lambda+3\delta/40+(\delta/40-1/4)\delta/2\le-0.035\delta$, and the others also vanish. Hence (21), Cauchy–Schwarz and integration give (20). Complex tests follow by separating real and imaginary parts.

## 2. Susceptibility and all finite families of spin tests

Let $M_n=\sum_{Q_n}\sigma_x$, $b_n^2=\mu M_n^2$ and
$$
 X_n(w)=b_n^{-1}\sum_{x\in Q_n}w(x)\sigma_x,\qquad |w(x)|\le1 .
$$
The [two-point inputs in the mixing note](mixing.md) and [Li, Mei and Xia, (3.18)](https://arxiv.org/pdf/2612.27027v2#page=13) give $b_n^2\ge c n^6 g(n)\ge c' n^{9/2}$. Thus for any fixed number of weights and fixed real coefficients, a bounded Lipschitz function of these tests has oscillation norm at most $C n^{3/2}/b_n=O(n^{-3/4})$. By (20), any such family has the same subsequential weak limits under the critical and perturbed laws, even for varying bounded weights. Critical tightness follows from $\mu X_n(w)^2\le1$ by nonnegative pair correlations.

For the next assertions take the perturbed **free** infinite-volume state. For every fixed $k$ and all these weights,
$$
 \nu_h\prod_{j=1}^k X_n(w_j)-\mu\prod_{j=1}^k X_n(w_j)\ \longrightarrow\ 0. \tag{23}
$$
In particular the finite-window susceptibility $\nu_h M_n^2/V_n$ divided by its critical counterpart tends to one, and the difference of the Binder ratios $\nu_h M_n^4/(\nu_h M_n^2)^2$ and $\mu M_n^4/(\mu M_n^2)^2$ tends to zero.

To justify passage to moments, the zero-field ferromagnetic pairing bound gives $\nu_h M_n^{2j}\le(2j-1)!!(\nu_h M_n^2)^j$. For clarity, on a finite free graph expand in currents. In a pair with sources the parity set of the $2j$ spin labels and the empty set, the component containing the first label contains a second listed label, with multiplicities counted. Bound by summing over such labels. Switching the two colors on a connecting path, possibly empty for coincident labels, gives at most that pair moment times the moment of the remaining labels. Iterate, sum and exhaust the graph. The same bound applies at criticality. For signed weights the even moment is bounded by the unweighted one by nonnegativity of all even spin moments. The fourth-moment case and Paley–Zygmund give
$\nu_h\{M_n^2\ge\nu_h M_n^2/2\}\ge1/12$.
Tightness of $M_n/b_n$ under the perturbed law therefore implies $\nu_h M_n^2\le C b_n^2$ uniformly as $n$ grows. The higher bounds now give uniform integrability of all fixed products, proving (23) by truncation. They also give uniform exponential moments at every fixed real argument.

## 3. Independence at criticality

Along any subsequence where a finite vector $X_n$ of the spin tests converges to $X$ under $\mu$, one has the joint convergence
$$
 (X_n,Z_n/\sqrt{V_n})\ \Longrightarrow\ (X,G),\qquad
 G\sim N(0,\kappa P),\qquad G\ \text{independent of }X. \tag{24}
$$
Indeed take a bounded Lipschitz $f$ and $h=u/\sqrt{V_n}$ with any fixed $u\in T$. Equations (14) and (20) give
$$
 \mu\left[f(X_n)e^{u\cdot Z_n/\sqrt{V_n}-\kappa |u|^2/2}\right]-\mu f(X_n)\longrightarrow0 .
$$
The weights are uniformly integrable by (3). In every joint subsequential limit the Laplace transform of the Gaussian coordinate weighted by $f(X)$ is therefore its ordinary Laplace transform times $\mathbb E f(X)$. Uniqueness of Laplace transforms proves (24). The claim concerns the joint law with the macroscopic integrated contrast and makes no assumption of Gaussianity for the spin field.
