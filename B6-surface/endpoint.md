# Removing the logarithms

Here we use the stronger pair estimate (S), proved in the chapter on three collinear tests. The strict powers (A+) and (E+) derived from it suffice. In this chapter equation numbers (1)–(14) refer to the preceding main argument. We give the changes explicitly, since simply setting the logarithmic exponent in (E) to zero would still leave scale sums.

Fix a common gain $0<a<1/4$ so that (A+) has exponent at least $2+a$ and (E+) has exponent at least $1+a$. For $mL\le c$, both versions of (2) satisfy
$$
 \left|\log\rho(e^X)-\tfrac12m^2\mu\!\left[\left(\sum_{x\in B}D(x)\right)^2\right]\right|
 \le C\left(m^2\sum_{x\in B} d_x^{-1-a}+m^3|B|\right). \tag{15}
$$

**Local costs.** Both estimates in (1) now have $C/r^{1+2a}$ in place of $C/r$. The far covariance is $O(d^{-4-2a})$ by double projection. In the coloring argument the subgaussian scale gains $r^{-a}$. In (4),
$$
 \|J_{r,x}\|_\infty\le C r^{-2-a},\qquad
 \|V_{t,x}\|_\infty\le C r^{-1-2a},\qquad
 \|C_{r,x}\|_\infty\le C r^{-1-a}.
$$
Indeed each earlier centered integral at scale $s<r$ contributes at most $C(s/r)^{1+a}s^{-1-2a}=Cr^{-1-a}s^{-a}$. The dyadic sum is bounded. For the linear terms in a deletion the new bound is
$$
 C m\left(r^{1-a}+\sum_{d\ge 2r,\ d\ {\rm dyadic}} r d^{-a}\right)
 \le C' m r^{1-a}.
$$
Quadratic terms cost $C m^2 r^{2-a}$, also at most a constant times $m r^{1-a}$. In (5) the quadratic cost and the squared deletion cost, both multiplied by $m\|J_{r,x}\|_\infty$, give at most $C m^3 r^{-2a}$ per center. In the second interpolation the product of the size of the correction and the deletion cost gives the same bound after multiplication by $m^2$.

**Terminal shells.** With $Y,d$ as in (5) use $|b|\le r^a/d$ for the additional tilt. The extra cost is $O(|b|r^{1-a})=O(1)$, and the log derivative is bounded by
$$
 C|A_y|r^{-2-a}(m+|b|)r^{1-a}
 \le C d^2(m+|b|)r^{-2a}.
$$
The two endpoint exponential bounds now give
$$
 \pi_t |Y|\le C(d r^{-a}+m d^2 r^{-2a}).
$$
Multiplying by $m^2\|f_{d,y}\|_\infty$ and summing dyadic $r<d$ costs $C(m^2d^{-1-a}+m^3)$ per terminal site. The discarded corrections at termination cost $C m^2 d^{-1-a}$ per site. The variance loss in (6) and the bulk terminal normalizer cost at most $C m^2 d^{-1-2a}$ per site. All scale sums converge geometrically. This proves (15).

**Pressure, entropy and likelihood.** In (7) the right side becomes $C(m^2d^{-1-a}+m^3)$. Taking $d$ comparable with a small constant times $1/m$ proves
$$
 p(m)=p(0)+\tfrac12\kappa m^2+O(m^3). \tag{16}
$$
For (9) use $W^+=|\Lambda\setminus B|+\sum_{x\in B}d_x^{-1-a}$. The first absolute spatial moment of the covariance is now finite, so the full-cube variance error is $O(N^2)$. As $W^+\ge c N^2$, the same cancellation gives
$$
 \mathcal D_A\le C(m^2 W^+ +m^3|\Lambda|),\qquad mN\le c . \tag{17}
$$
For $k$ bounded-thickness layers or $k$ cube surfaces, $W^+\le C k N^2$ because the cost per dyadic depth $d$ is $O(k N^2 d^{-a})$. For any fixed number of shells, (11), (12), (14), (P1)–(P3) and (K1)–(K3) therefore hold with
$$
 w_s=m s. \tag{18}
$$
In (14) use (15)–(17) throughout. For the three-plane experiment with possibly growing $k$, the upper argument now requires only $m n\sqrt{k}\to0$. In view of (13), this condition is **necessary and sufficient** for vanishing total variation. For $m n\sqrt{k}\to\infty$ total variation tends to one. We do not determine its limit at a fixed nonzero parameter for those layers.

## Both directions at the detection threshold

In fact for the layers of (13) and $m\to0$,
$$
 \|\nu_h|_A-\mu|_A\|_{\rm TV}\to1
 \quad\Longleftrightarrow\quad m n\sqrt{k}\to\infty. \tag{19}
$$
To prove necessity one must also cover a large bounded parameter, where $mN$ need not be small. In the proof of (17), choose $L$ to be the largest dyadic integer at most $\min(N,c/m)$, with $c$ sufficiently small. Only $mL\le c$ is required in (15) and the corresponding projected-mean estimate. The contribution to $W^+$ of the centers reaching this cap is at most $C N^3 L^{-1-a}\le C(N^2+m N^3)$, while the other layers are estimated by the same slab count. The pressure remainder in the cancellation is bounded by (16). Thus for all sufficiently small $m$,
$$
 \mathcal D_A\le C(m^2 k N^2+m^3 N^3).
$$
Take $N$ a sufficiently large fixed multiple of $n$. As in the outer-layer estimate for (14), the relative form of mixing gives
$$
 H(\nu_h|_A\mid\mu|_A)\le C(1+m^2 k n^2+m^3 n^3).
$$
If $m n\sqrt{k}$ has a bounded subsequence, this upper bound is finite uniformly on that subsequence. Jensen gives $\rho(P,Q)\ge\exp(-H(P\mid Q)/2)$ and Cauchy–Schwarz gives $\|P-Q\|_{\rm TV}\le\sqrt{1-\rho(P,Q)^2}$. Hence total variation stays bounded away from one there. The sufficient direction is (13). Together with the equivalence for vanishing distance, this bounds total variation away from both endpoints on compact positive parameter intervals.
