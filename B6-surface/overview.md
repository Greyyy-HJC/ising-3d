# Local response and uniform stability at the three-dimensional Ising critical point

**Jinchen He · Fermilab · 30 December 2026**

A proposed partial result for Physics Commons, PC-627, block B6, developed with OpenAI Codex.

Consider the nearest-neighbor zero-field Ising model on $\mathbb Z^3$ with weight proportional in finite volume to $\exp(\sum_{xy}K_{xy}\sigma_x\sigma_y)$, counting each edge once. Change the dimensionless directional couplings everywhere from $\beta_c\mathbf1$ to $\beta_c\mathbf1+h$, where $\sum_i h_i=0$ and $m=|h|$ is the Euclidean length. Write $h=m u$ with $|u|=1$. Let $\mu$ be the isotropic critical state, $\nu_h$ **any** translation-invariant Gibbs state after the change, and $Q_n=[-n,n]^3\cap\mathbb Z^3$. We do not assume the new couplings to be critical.

**Uniform relative stability.** For each fixed even $k\ge2$ there are $c_k,C_k>0$ such that for $mn\le c_k$,
$$
 \sup_{x_1,\ldots,x_k\in Q_n}
 \left|\frac{\nu_h(\sigma_{x_1}\cdots\sigma_{x_k})}
 {\mu(\sigma_{x_1}\cdots\sigma_{x_k})}-1\right|\le C_k mn .
$$
Distances may be unequal or zero. In contrast, a single configuration in $Q_n$ distinguishes the two laws with vanishing sum of errors if $m n^{3/2}\to\infty$. For example at $m=n^{-5/4}$ the full laws separate while every fixed even correlation has relative error $O_k(n^{-1/4})$.

**The critical derivative.** Every fixed spin-even local observation has a Fréchet derivative along the traceless plane, given by an absolutely convergent covariance sum, with remainder $O_F(m^{1+b})$ for some $b>0$. This includes every atom of every fixed marginal in the free state, by spin reversal. The pressure admits the expansion $p(h)=p(0)+\kappa m^2/2+O(m^3)$ with $0<\kappa<\infty$.

**How much must be observed?** For $j$ separated layers of thickness three in $Q_n$, total variation vanishes exactly when $m n\sqrt j\to0$, and tends to one exactly when this parameter diverges. The Fisher information for these observations in the free state is of order $j n^2$. On the entire cube we identify the marginal likelihood in $L^1$ for $mn\to0$. We make no claim that $1/n$ is the breakdown scale of the correlation estimate, or that critical exponents agree at distinct fixed shapes.

**Two levels of proof.** The interpolation, entropy and shell arguments already give stability for $mn(1+\log n)^C\to0$ from the bubble and one-arm estimates. The chapters on strict powers and removal of logarithms give the stated stronger conclusions. The critical estimates are derived in separate chapters, following Huang and Li, Mei and Xia with credit at each step. This manuscript is a proof proposal for review. It assumes neither the construction of a conformal limit nor values of critical exponents.
