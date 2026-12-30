# Sharp polynomial detection scales

The entropy estimate applies to whole spin records. It gives a different detection scale according to how many layers are observed. Here is a precise family including both a surface and a volume.

Choose $1\le k\le \lfloor n/4\rfloor$ distinct horizontal levels between $-n+2$ and $n-2$, at least four units apart. Observe the union $A$ in $Q_n$ of the three consecutive planes at and immediately above and below each level. Put $b=1+q$ from (E). For the isotropic critical state $\mu$ and any translation-invariant state $\nu$ at $K=\beta_c\mathbf 1+m u$, $m\to0$, the following bounds are uniform in the levels and in the traceless unit vector $u$.

* If $m n\sqrt{k}(1+\log n)^b\to0$, then $\|\nu|_A-\mu|_A\|_{\rm TV}\to0$.
* If $m n\sqrt{k}\to\infty$, then $\|\nu|_A-\mu|_A\|_{\rm TV}\to1$.

Thus for $k\asymp n^\gamma$, $0\le\gamma\le1$, the threshold power is $1+\gamma/2$. No claim is made about the sharp logarithm or the limiting law at the threshold.

**Upper bound.** In (9) use $N=\lceil Tn\rceil$, $T$ any fixed sufficiently large constant. A slab count gives $W\le C k N^2(1+\log N)$ by summing the $O(kN^2s)$ bound at each dyadic depth $s$. Hence $\mathcal D_A\le C(k w_N^2+w_N^3)$, which vanishes at each fixed $T$. Pinning only affects the critical reference marginal by $O(T^{-\delta})$ in total variation by (M). Now let $T$ increase. The argument works for the union of $O(k)$ arbitrary axis-parallel square patches of side at most $2n+1$, in any positions within the window.

**Lower bound.** On the middle planes choose a grid of sites $S$ away from the lateral edges and spaced by four in both horizontal directions. There are $M\asymp k n^2$ centers and all their neighbors are observed. For each $x\in S$ put
$$
 N_{x,i}=\sigma_{x+e_i}+\sigma_{x-e_i},\quad
 a_x=\beta_c\sum_i N_{x,i},\quad b_x=u\cdot N_x.
$$
Use the statistic
$$
 T_S=\sum_{x\in S} b_x(\sigma_x-\tanh a_x).
$$
Condition on the complement of $S$. The center spins are independent. Their means are $\tanh a_x$ at criticality and $\tanh(a_x+m b_x)$ in the other model. The conditional test mean is zero in the former law and at least $c m\sum b_x^2$ in the latter, by the mean value theorem on a fixed compact interval. Each conditional variance of the sum is at most $C M$.

Choose $j$ maximizing $|u_j|$. The neighbor pattern with both spins on axis $j$ positive and opposite spins on each other axis gives $b_x^2\ge4/3$. Its conditional probability given all other sites is bounded below by a constant by finite energy. The neighbor sets are disjoint, so revealing them successively gives at least $c'M$ such patterns except with probability $O(M^{-1})$, by the variance bound for the sum of bounded martingale differences. Consequently a test at a sufficiently small fixed positive multiple of $mM$ has both error probabilities tending to zero by Chebyshev when $m\sqrt M\to\infty$. The test uses only the observed spins.

In particular, for just one layer of thickness three the upper and lower powers are both one. For the entire cube, the lower argument with $k\asymp n$ gives total variation tending to one already at $m n^{3/2}\to\infty$. In the other direction $\mathcal D_\Lambda\le C m^2|\Lambda|$ by the tiling inequality and the entropy bound before (9). Using an enlarged cube and (M) as above gives total variation tending to zero for $m n^{3/2}\to0$ without a logarithmic loss. The bounded local-parameter regime on the full cube was treated in [#14757, (15)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/experiment.md).
