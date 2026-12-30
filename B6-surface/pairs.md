# Relative stability of individual spin pairs from conditional shell bounds

Let $Q_s(z)=z+([-s,s]^3\cap\mathbb Z^3)$ and write $A_s(z)$ for its outer neighbor boundary. Let $\mu$ be the critical isotropic law and $\nu_h$ a translation-invariant Gibbs law for the zero-field nearest-neighbor model at $K_i=\beta_c+h_i$, $h=m u$ with $u$ a traceless unit vector. Thus $\nu_h$ is the state denoted by $\nu$ in (7)–(12). Put $m=|h|$, $G(x)=\mu(\sigma_0\sigma_x)$, $g(s)=G(se_1)$ and
$$
 p_s(z)=\mu(\sigma_z\mid Q_s(z)^c),\qquad
 w_s=m s(1+\log_2 s)^{1+q}.
$$
Here $q\ge0$ is the logarithmic exponent in the even mixing estimate. Conditioning on a set means conditioning on its spins. Use the critical estimates
$$
 G(x)\ge c g(|x|_\infty)\quad(x\ne0),\qquad
 \frac{g(s)}{g(r)}\le C(r/s)^{3/2}\quad(1\le s\le r),\qquad
 |p_s(z)|\le C\sqrt{g(s)} .
$$
The last bound follows from plus comparison. These are the two-point and one-arm inputs in [#14757](https://github.com/OpenRSI-Foundation/physics-commons/issues/14757).

Suppose $w_n\to0$. Use the following two shell estimates, uniform in positions, radii and the allowed states.

1. On a union of two shells of radii at most $n$, at center separation at most $n$, the total variation distance between the two laws is at most $\epsilon_n=o(1)$.
2. For a union $A$ of at most two shells inside $Q_D(z)$ with radii at most $D\le n$,
$$
 \mathbb E_{\nu_h}\!
 \left\|\nu_h(\sigma_A\in\cdot\mid Q_D(z)^c)
       -\mu(\sigma_A\in\cdot\mid Q_D(z)^c)\right\|_{\rm TV}^2
 \le C(w_D^2+w_D^3).
 \tag{P1}
$$
The two estimates follow from (12) and (11), respectively, by translating the observation window. Both kernels in (P1) use the same exterior configuration. The critical kernel is the finite-volume Gibbs kernel for every exterior assignment.

**Proposition.** Under these hypotheses,
$$
 \sup_{|x|_\infty\le n}
 \left|\frac{\nu_h(\sigma_0\sigma_x)}{G(x)}-1\right|
 \le C(\epsilon_n+w_n)=o(1).
 \tag{P2}
$$

**Proof.** For dyadic $r\ge4$ write $p_r^h(z)=\nu_h(\sigma_z\mid Q_r(z)^c)$. We first show
$$
 \|p_r^h(z)-p_r(z)\|_{L^2(\nu_h)}
 \le C w_r\sqrt{g(r)}. \tag{P3}
$$
Telescope $\sigma_z-p_r(z)$ into the initial increment $\sigma_z-p_1(z)$ and $p_s(z)-p_{2s}(z)$ over dyadic $1\le s<r$. Each latter increment is centered under the critical kernel in $Q_{2s}(z)$ by the tower property. This identity holds for every boundary by locality and finite energy. Its only varying term there is $p_s$, a function of $A_s(z)$ bounded by $C\sqrt{g(s)}$. Thus by (P1) the perturbed conditional expectation of the increment given $Q_{2s}(z)^c$ has $L^2(\nu_h)$ norm at most $Cw_s\sqrt{g(s)}$, since $w_n=o(1)$. For the initial increment use $Q_4(z)$ and the two shells $A_1(z),A_1(z+2e_1)$, whose union contains $z$ and all the sites needed for $p_1(z)$. Its bound is $Cm$.

Condition each term further on $Q_r(z)^c$ and use contraction in $L^2(\nu_h)$. The resulting sum is $p_r^h(z)-p_r(z)$. Moreover
$$
 m+\sum_{s<r,\ s\ \mathrm{dyadic}} w_s\sqrt{g(s)}
 \le C w_r\sqrt{g(r)}
 \left(1+\sum_{s<r,\ s\ \mathrm{dyadic}}(s/r)^{1/4}\right)
 \le C' w_r\sqrt{g(r)}.
$$
This proves (P3). It is important here to estimate a single spin in $L^2$, before multiplying the two predictions.

For $d=|x|_\infty\ge40$ take the largest dyadic $r\le d/10$. Given the exterior of $Q_r(0)\cup Q_r(x)$, the two interiors are conditionally independent in either model. The two-point functions therefore equal the expectations of the products of the corresponding shell predictions. Under $\nu_h$ replace each $p_r^h$ by $p_r$ using (P3), Cauchy–Schwarz and $\|p_r^h\|_2\le C(1+w_r)\sqrt{g(r)}$. This costs $Cw_r g(r)$. The remaining product has supremum norm at most $C g(r)$, so the first shell estimate costs $C\epsilon_n g(r)$. Since $r>d/20$ and $G(x)\ge c g(d)$, division proves (P2). For $0<d<40$ the first shell estimate on $A_1(2e_1)\cup A_1(x+2e_1)$ controls the pair directly and the finitely many denominators are positive. At $x=0$ the ratio is one. $\square$

In particular this implication needs no strict improvement of the exponent $3/2$ in the two-point comparison.
