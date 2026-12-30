# Thermodynamic consequences and a finite marginal contrast

Use the hypotheses and notation of [the operator estimate](proof.md), with $\alpha=\eta\delta/18$. The estimates with a little-oh remainder require just (A) and uniqueness. Here $h\in T$ is a constant directional perturbation, $p(h)$ is log partition function per site at couplings $\beta_c\mathbf 1+h$, and $\nu_h$ denotes a translation-invariant Gibbs state at those couplings. We consider sufficiently small $|h|$.

## 1. Actual critical pressure curvature

Taking $a=h1_{Q_n}$ and dividing (2) by $|Q_n|$ gives
$$
 p(h)-p(0)=\tfrac12\kappa|h|^2+O(|h|^{2+\alpha}),\qquad
 \kappa P=\sum_z K(z). \tag{10}
$$
Indeed, in $X_a$ every internal bond gets its full perturbation, and the number of crossing bonds is $O(n^2)$. Conditioning on the exterior under $\mu$ changes the two free log partition functions by only $O_h(n^2)$, uniformly in the exterior. The pressure exists by tiling boxes with a bound by the number of omitted bonds times the largest coupling. Absolute summability and window overlap give the covariance limit. Permutation symmetry and the zero row sums make the resulting tensor scalar on $T$. In particular the coefficient is the one identified from below in [#13269](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md), with $\kappa\ge\operatorname{sech}^4(6\beta_c)>0$.

For completeness, every such Gibbs state satisfies $p(k)\ge p(h)+(k-h)\cdot\nu_h D(0)$. Indeed the log density of its marginal in a free cube differs uniformly from the corresponding normalized free-box log weight by $O_h(n^2)$, by the same boundary argument. Divide the nonnegative relative entropy of its cube marginal with respect to the one for $k$ by the volume, and pass to the limit by translation invariance. Thus (10) and difference quotients at $h\pm |h|^{1+\alpha/2}v$ for unit $v\in T$ imply
$$
 \nu_h D(0)=\kappa h+O(|h|^{1+\alpha/2}).
$$
With little-oh remainders, use steps $\varepsilon|h|$ and send $\varepsilon$ to zero last. This argument includes the one-sided pressure slopes along every traceless line, even if at a nonzero parameter the slope is multivalued. Along the line the Peano second derivative and the derivative of the one-sided slopes at zero agree.

## 2. Diffuse Gaussian limits

For any sequence of finite arrays $a_n$ with $\|a_n\|_\infty\to0$, bounded $\|a_n\|_2$, and $\mu(X_{a_n}^2)\to v$, (2) applied to $t a_n$ for each fixed real $t$ gives convergence of moment-generating functions to $e^{t^2v/2}$. Hence the centered sums converge in law to $N(0,v)$. For $a_n(x)=n^{-3/2}\phi(x/n)$ with $\phi$ continuous, compactly supported and $T$-valued, dominated convergence over displacements gives $v=\kappa\int |\phi|^2$. Applying this to linear combinations proves joint convergence on all finite families of these test functions, with covariance $\kappa\int\phi\cdot\psi$. This is a finite-dimensional white-noise limit. The same estimate gives $b_n^{-2}L(b_n a_n)\to v/2$ whenever $b_n>0$ and $b_n\|a_n\|_\infty\to0$.

## 3. Actual derivative for signed local probes

Suppose $F$ is a fixed local statistic with zero mean in $\mu$, and for some $\gamma>0$ its conditional means $g_R=\mu[F\mid\sigma_{Q_R^c}]$ satisfy
$$
 \|g_R\|_\infty\le C_F R^{-3/2-\gamma} \tag{11}
$$
for all sufficiently large $R$. Then
$$
 \nu_h F=h\cdot\sum_y\mu[F D(y)]+o_F(|h|). \tag{12}
$$
The series converges absolutely by the double conditioning argument of §2 of the operator estimate, now with decay $O_F((1+|y|_\infty)^{-3-\eta-\gamma})$.

To verify (12), the relative entropy per site of the marginal of $\nu_h$ with respect to $\mu$ tends to $h\cdot\nu_h D(0)-p(h)+p(0)\le C|h|^2$, by the boundary comparison and (10). The proof of (3) using (11) gives subgaussian scale at most $C_F R^{-\gamma}\sqrt{|Q_n|}$ for $\sum_{x\in Q_n}\tau_x g_R$. Apply the entropy inequality to marginals on $Q_{n+R+1}$, divide by $|Q_n|$, and send $n$ to infinity at fixed $R$. Translation invariance yields
$$
 |\nu_h g_R|\le C_F R^{-\gamma}|h|.
$$
For $Y=h\cdot\sum_{Q_{R+1}}D(y)$ the conditional Gibbs kernels give $\nu_h[(F-g_R)e^{-Y}]=0$, since $Y$ contains every perturbed bond incident to $Q_R$ with its full coefficient. At fixed $R$, Taylor expansion and local weak convergence $\nu_h\to\mu$ by uniqueness give
$$
 \nu_h(F-g_R)=\mu[(F-g_R)Y]+o_R(|h|).
$$
The term $\mu[g_RY]$ costs $O_F(|h|R^{-\gamma})$ by (11) and summability of $K$. Letting $R$ tend to infinity after the small-field limit proves (12).

## 4. What the finite marginal identifies

Here we also use that (11) holds for every fixed spin-even local probe odd under a coordinate transposition and invariant under coordinate sign changes. This goes beyond (A) and is proved in §4 of the [diagonal reflection argument](exterior.md). Take $\nu_h$ to be the free state. It is invariant under the spin flip and each coordinate sign change. Let $p_h^s(\omega)$ denote its spin law on $Q_s$, and let $\bar p_h^s$ average this law over all six coordinate permutations. Define $S_{s,h}$ by the cutoff score in [#13269, part 2](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md). Then
$$
 p_h^s(\omega)-\bar p_h^s(\omega)=p_0^s(\omega)S_{s,h}(\omega)+o_s(|h|). \tag{13}
$$
Indeed first average each atom indicator under the spin flip and coordinate sign changes. The difference from its permutation average is a finite sum of probes of the form $G-G\circ\rho$ with $\rho$ a coordinate transposition. This follows by decomposing each permutation into transpositions and telescoping, with each intermediate function still sign-change invariant. Each summand obeys (12). The permutation-invariant average pairs to zero with $\sum_{Q_N}h\cdot D(y)$ at every cutoff, and the spin and coordinate sign averages do not affect this pairing. This gives exactly (13).

In particular, for any coordinate permutation $\pi$, $\bar p_{\pi h}^s=\bar p_h^s$ by covariance of the free states under relabeling. Finite energy, (13) and continuity at zero give
$$
 \sum_\omega\left(\sqrt{p_h^s(\omega)}-\sqrt{p_{\pi h}^s(\omega)}\right)^2
 =\tfrac14\|S_{s,h-\pi h}\|_{L^2(\mu)}^2+o_s(|h|^2).
$$
For $h=t(1,-1,0)$ and $\pi$ swapping the first two axes, division by $t^2$ identifies the limit with the information in #13269. This is the actual distance between two perturbed infinite-volume marginals. A derivative of the permutation-invariant component $\bar p_h^s$ would be an additional conclusion and does not follow here.
