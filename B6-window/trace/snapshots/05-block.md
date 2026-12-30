# Optional sharper exponent by block tests

Assume (A) and (B) of [the short proof](proof.md) at $\eta=1/2$ and $\delta=1$. The following alternative to §§2–3 yields exponent $2/9$ in (1) and (2). It requires the stronger spin-even mixing input at exponent one.

**Conditional moments.** For arbitrary exterior spins of $Q_L(z)$ write $\rho$ and $\rho_a$ for the two conditional Gibbs distributions. For $m L^2\le1$ we have $\|d\rho_a/d\rho\|_{L^2(\rho)}\le C$. Indeed the influencing tilt is $W=\sum_{x\in Q_{L+1}(z)}a_x\cdot D(x)$. Write $W=U+V$. At depth $d=L-|x-z|_\infty\ge1$ take $r_x$ the largest dyadic integer at most $d$. Put $a_x\cdot(D(x)-f_{r_x}(x))$ in $U$ and the remainder in $V$. At $d\le0$ put the entire term in $V$. Then $|V|\le C m L^2(1+\sum_{d\ge1}d^{-2})$ by (A). Expand $U$ from radius one up to $r_x$ as in the proof of (3). Each conditioning cube lies within $Q_L(z)$, so the coloring proof works under $\rho$ with a deterministic subset of centers at each scale. Thus $U$ has mean zero and subgaussian scale at most $C m L^{3/2}$. Jensen gives $\rho(e^W)\ge e^{-C m L^2}$ and $\rho(e^{2W})\le e^{C(m L^2+m^2 L^3)}$, proving the density bound. For spin-even $Z$ in $Q_s(z)$ with $C_0s\le L$, Cauchy–Schwarz and (B) for $Z^2$ yield
$$
 \rho_a|Z|\le C\big(\mu Z^2\big)^{1/2}. \tag{a}
$$
This also holds for $\rho$ and after averaging over the exterior.

**Block products.** Partition the lattice into $B=Q_R(z_B)$ on the grid $(2R+1)\mathbb Z^3$. For a finite test array $b$ set
$$
 F_B=\sum_{x\in B} b_x\cdot D(x),\quad Y_B=\sum_{y\in Q_{2R+1}(z_B)}a_y\cdot D(y),\quad
 p_B=\|b1_B\|_2,\quad q_B=\|a1_{Q_{2R+1}(z_B)}\|_2,\quad V_B=F_BY_B.
$$
Then $\sum p_B^2=\|b\|_2^2$, $\sum q_B^2\le C\|a\|_2^2$ by finite overlap, and $\sup q_B\le C m R^{3/2}$. Take $L=K_0R$ for a fixed integer $K_0\ge 4C_0+4$ and $mL^2\le1$. By (3) the fixed absolute moments of $F_B$ and $Y_B$ are bounded by the corresponding powers of $C_j p_B$ and $C_j q_B$. These bounds hold in both conditional laws at radius $L$ by (a). Put $g_{r,B}=\mu[V_B\mid\sigma_{Q_r(z_B)^c}]$. By (B) at $r\ge L$,
$$
 \|g_{r,B}-\mu V_B\|_\infty\le C(R/r)p_B q_B.
$$
For each $S=2^j L$ with integer $j\ge0$, we claim
$$
 \left|\sum_B(\mu_a V_B-\mu V_B)\right|
 \le C\left(m R^{3/2}+m R\sqrt S+R/S\right)\|a\|_2\|b\|_2. \tag{b}
$$
At radius $L$, write $h_B=H(\rho_a\mid\rho)$ for the conditional relative entropy. By factoring the difference of densities into the difference and sum of their square roots and applying Cauchy–Schwarz,
$$
 |\rho_a V_B-\rho V_B|\le (2\rho_a V_B^2+2\rho V_B^2)^{1/2}\sqrt{h_B}\le C p_B q_B\sqrt{h_B}.
$$
The integral of the squared difference of the square roots is at most $h_B$ by $-\log t\ge1-t$. Color into boundedly many classes so distinct $L$-cubes of a class have lattice distance at least two. In each finite class of contributing blocks, both Gibbs measures factor conditionally on the common exterior since the tilt changes only nearest-neighbor couplings. Each conditional density depends externally only on that cube's neighbor boundary. The entropy chain rule and product additivity give $\sum_{B\text{ in class}}\mu_a h_B\le H(\mu_a\mid\mu)$. Thus the sum of $|\mu_a(V_B-g_{L,B})|$ is bounded by $C(\sup q_B)\|b\|_2\sqrt{H(\mu_a\mid\mu)}$, giving the first term of (b).

For $r=L,2L,\dots,S/2$, $g_{r,B}-g_{2r,B}$ is centered given the exterior of $Q_{2r}(z_B)$, depends only on that cube and its outer boundary, and is bounded by $C(R/r)p_B q_B$. Coloring uses $O((r/R)^3)$ classes. Thus the scale of the sum over $B$ at this radius is at most
$$
 C(r/R)^{3/2}(R/r)(\sum p_B^2q_B^2)^{1/2}\le C m R\sqrt r\,\|b\|_2.
$$
The entropy inequality of §1 summed over dyadic $r$ bounds the total mean under $\mu_a$ by $C m R\sqrt S\,\|a\|_2\|b\|_2$. The last remainder costs $C(R/S)\sum p_B q_B$, proving (b).

**Response.** For $r\ge2R$ put $f_{r,B}=\mu[F_B\mid\sigma_{Q_r(z_B)^c}]$ and $f_B=f_{2R,B}$. Since every $x\in B$ has $Q_{\lfloor r/2\rfloor}(x)\subset Q_r(z_B)$, the tower property and (A) give $\|f_{r,B}\|_\infty\le C r^{-2}R^{3/2}p_B$. Color increments $f_{r,B}-f_{2r,B}$ as above. Their sum has scale at most $C(r/R)^{3/2}r^{-2}R^{3/2}\|b\|_2=C r^{-1/2}\|b\|_2$. Summing dyadically to infinity and using entropy yields $|\mu_a\sum_B f_B|\le C R^{-1/2}\|a\|_2\|b\|_2$.

Because $X_a-Y_B$ is measurable outside $Q_{2R}(z_B)$, we have $\mu_a[(F_B-f_B)e^{-Y_B}]=0$. For $\sup q_B\le1$ expansion at zero gives
$$
 |\mu_a(F_B-f_B)-\mu_a[(F_B-f_B)Y_B]|\le C p_B q_B^2.
$$
Indeed the pointwise error is at most $\tfrac12|F_B-f_B|Y_B^2 e^{|Y_B|}$. The first factor has second moment at most $C p_B^2$ under $\mu_a$ by (a) and the sup bound for $f_B$. The remaining factor has second moment at most $C q_B^4$ by (a) and the unperturbed subgaussian bound for $Y_B/q_B$ (omit zero cases). Also $|\mu_a(f_B Y_B)|\le C R^{-1/2}p_B q_B$. The difference between $\sum_B\mu V_B$ and $\mu(X_bX_a)$ contains only pairs at distance greater than $R$ and is bounded by $C R^{-1}\|a\|_2\|b\|_2$ by the covariance tail from (A). Combining gives
$$
 |\mu_a X_b-\mu(X_b X_a)|\le C\left(R^{-1/2}+m R^{3/2}+m R\sqrt S+R/S\right)\|a\|_2\|b\|_2.
$$
Take $R=\lfloor m^{-4/9}\rfloor$ and $S=2^jL\in[m^{-2/3},2m^{-2/3})$. Then $mL^2=O(m^{1/9})$, $\sup q_B=O(m^{1/3})$, and the four terms are respectively $O(m^{2/9})$, $O(m^{1/3})$, $O(m^{2/9})$ and $O(m^{2/9})$. Duality and integration as in the short proof finish the estimate.
