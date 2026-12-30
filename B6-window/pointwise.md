# Pointwise stability of the spin two-point function

The growing-window experiment also yields a relative estimate for individual spin pairs. Use (A), (M), the uniform bubble bound (UB), the associated two-point and one-arm inputs of the mixing note, and the polynomial errors of the experiment. Let $G_h(x)=\nu_h(\sigma_0\sigma_x)$ for any translation-invariant Gibbs state at couplings $\beta_c\mathbf1+h$, with $h\in T$. Write $G=G_0$ and $g(r)=G(re_1)$.

**Theorem.** There are $\lambda_*>0$ and $b>0$ such that, for each fixed $C_*$,
$$
 \sup_{|h|\le C_* n^{-3/2+\lambda_*}}
 \sup_{|x|_\infty\le n}\left|\frac{G_h(x)}{G(x)}-1\right|\le C n^{-b}. \tag{25}
$$
These are raw spin pairs without subtracting a magnetization. In particular a fixed traceless direction can be perturbed on a scale strictly larger than $n^{-3/2}$ while keeping relative control up to distance $n$. This is a pointwise relative estimate even where the critical correlation tends to zero.

## 1. A power saved from the bubble bound

Let $B(r)=\sum_{x\in Q_r}G(x)^2$. By (UB) and the two-point floor at distances at most $r$, $B(r)\asymp r^3g(r)^2$. The same floor on $Q_{2r}\setminus Q_r$ gives
$$
 B(2r)-B(r)\ge c r^3 g(2r)^2\ge c' B(2r).
$$
As in [Li, Mei and Xia, (3.24)](https://arxiv.org/pdf/2612.27027v2#page=14), iteration using monotonicity of $B$ between dyadic scales gives some $a\in(0,1/2)$ such that
$$
 \frac{g(r)}{g(n)}\le C(n/r)^{3/2-a},\qquad 1\le r\le n. \tag{26}
$$
Indeed if $B(r)/B(2r)\le 1-c'$, use any $2a\le-\log_2(1-c')$ in this range. In particular $n^{3/2}g(n)\ge c n^a$.

## 2. Arbitrary observations on two shells

Fix $|x|_\infty\le n$, $1\le r\le n$ and denote by $A$ the union of the outer neighbor boundaries of $Q_r(0)$ and $Q_r(x)$. There exists $c_0>0$ such that
$$
 \|\nu_h|_A-\mu|_A\|_{\rm TV}\le C n^{-c_0}
 \quad\text{for }m=|h|\le C_* n^{-3/2+\lambda},\qquad \lambda=\delta/1000. \tag{27}
$$
The constants are uniform in the locations and radii above. Apply the experiment at window size $3n$, so the shells lie inside that window. Keep its notation $R,S,I,H_x,Y_I$, with these scales computed at $3n$. By §3 there it suffices to prove (27) for the critical law tilted by $Y_I$.

Discard all centers $y\in I$ at distance at most $2S$ in maximum norm from $A$, calling the remaining set $J$. At most $C n^2 S$ terms are discarded. This follows by covering the two boundaries by the twelve squares of their faces thickened by $2S+1$, also when $r<S$. By (3), $Y_I,Y_J$ have subgaussian scales at most $C m n^{3/2}$ and $Y_I-Y_J$ has scale at most $C m n\sqrt S$. If $q_I,q_J$ denote the two normalized tilts, the entropy inequality and (3) give
$$
 H(q_I\mid q_J)+H(q_J\mid q_I)=(q_I-q_J)(Y_I-Y_J)
 \le C m^2 n^{5/2}\sqrt S=O(n^{-3/8+2\lambda}).
$$
Indeed each entropy relative to $\mu$ is at most $C m^2 n^3$ by the convexity argument following (3). Pinsker's inequality bounds the change in total variation by a negative power of $n$.

For every assignment $\xi$ on $A$, the computation of (16), through its unperturbed double sum, gives
$$
 \log\mu(e^{Y_J}\mid\sigma_A=\xi)
 =\tfrac12\mu(Y_J^2)
  +O\!\left(n^3m^2\big[R^3\epsilon+mR^6\big]\right),
 \qquad \epsilon=(R/S)^\delta+m S^3 . \tag{28}
$$
To check the conditioning, for every retained center $y$ the cube $Q_S(y)$ is disjoint from $A$. Hence the Gibbs kernel there given its exterior is unchanged by the pins. The conditional centering at radius $R$ and the comparison via (M) at radius $S$ apply uniformly in $\xi$. There are at most $C n^3R^3$ nearby pairs and the same $C n^3m^3R^6$ Taylor error as before. The unperturbed double sum over nearby pairs is precisely $\mu(Y_J^2)$ by the zero correlations of separated $H$'s. No approximation of this variance by a volume integral is needed. The error in (28) tends to zero as a power of $n$ by the exponents of (16). Averaging the exponentiated formula over $\xi$ shows that $q_J|_A$ has density $1+O(n^{-c})$ relative to $\mu|_A$, for some $c>0$. This proves (27). The argument also applies to any fixed number of shells.

## 3. Replacement of point spins by their shell means

Put $p_s(z)=\mu[\sigma_z\mid\sigma_{Q_s(z)^c}]$. By monotonicity in the boundary spins and the critical one-arm estimate,
$$
 \|p_s(z)\|_\infty\le C\sqrt{g(s)}. \tag{29}
$$
It is a function of the outer neighbor boundary of the cube. The entropy tiling bound from §3 of the experiment gives, at every integer $u\ge1$ and center $z$,
$$
 \nu_h\!\left[H(\nu_h(\cdot\mid Q_u(z)^c)\mid\mu(\cdot\mid Q_u(z)^c))\right]
 \le C m^2 u^3. \tag{30}
$$
Here both kernels take the same exterior assignment sampled under $\nu_h$, and the measured variables are the spins of the cube. The estimate uses only the uniform $O(m^2)$ upper bound for specific entropy and tiles of spacing $2u+2$. If $W$ is centered under the critical conditional kernel on that cube for every exterior assignment, Pinsker and Cauchy–Schwarz therefore give
$$
 |\nu_h W|\le C \|W\|_\infty m u^{3/2}. \tag{31}
$$
The statistic may depend on the exterior as well. Below the relevant conditional identities hold for every assignment by locality, finite energy and the tower property.

Suppose $d=|x|_\infty\ge10r$ and $r$ is a dyadic integer. For $s=1,2,\ldots,r/2$ running over dyadic radii, write the successive product difference as
$$
 [p_s(0)-p_{2s}(0)]p_s(x)+p_{2s}(0)[p_s(x)-p_{2s}(x)] .
$$
The first term is centered under the critical kernel on $Q_{2s}(0)$ by the tower property, since the other factor lies outside. The second is centered on $Q_{2s}(x)$. The sup norms cost $C g(s)$ by (29) and the two-point comparison. The initial difference between $\sigma_0\sigma_x$ and $p_1(0)p_1(x)$ splits in the same way at radius one. Thus (31), followed by (26) and summation of the geometric progression, gives
$$
 |G_h(x)-\nu_h[p_r(0)p_r(x)]|
 \le C m\left(1+\sum_{s\le r,\ s\text{ dyadic}}s^{3/2}g(s)\right)
 \le C m r^{3/2}g(r). \tag{32}
$$
At $h=0$ the replacement is exact. By (27) and (29) the remaining discrepancy between the two means of $p_r(0)p_r(x)$ is at most $C n^{-c_0}g(r)$.

## 4. Choice of scales

Choose $0<\theta<\min(1/4,c_0/3)$ and $0<\lambda_*<\min(\lambda,a\theta/2)$. For $d\ge20$ take the largest dyadic $r\le\min(d/10,n^{1-\theta})$. Then $r\ge c\min(d,n^{1-\theta})$. The two-point floor gives $G(x)\ge c g(d)$. By (26), (27) and (32), the relative error is bounded by
$$
 C\left(m r^{3/2}+n^{-c_0}\right)(d/r)^{3/2-a}
 \le C\left(n^{\lambda_*-a\theta}+n^{-c_0+3\theta/2}\right).
$$
Both exponents are negative. For bounded $d<20$ apply the same deletion argument as in (27) with $A=\{0,x\}$. Their positive critical pairs have a common lower bound. This proves (25).
