# Sharp polynomial detection scales

The entropy estimate applies to whole spin records. It gives a different detection scale according to how many layers are observed. Here is a precise family including both a surface and a volume.

Choose $1\le k\le \lfloor n/4\rfloor$ distinct horizontal levels between $-n+2$ and $n-2$, at least four units apart. Observe the union $A$ in $Q_n$ of the three consecutive planes at and immediately above and below each level. Put $b=1+q$ from (E). For the isotropic critical state $\mu$ and any translation-invariant state $\nu$ at $K=\beta_c\mathbf 1+m u$, $m\to0$, the following bounds are uniform in the levels and in the traceless unit vector $u$.

* If $m n\sqrt{k}(1+\log n)^b\to0$, then $\|\nu|_A-\mu|_A\|_{\rm TV}\to0$.
* If $m n\sqrt{k}\to\infty$, then $\|\nu|_A-\mu|_A\|_{\rm TV}\to1$.

Thus for $k\asymp n^\gamma$, $0\le\gamma\le1$, the threshold power is $1+\gamma/2$. The stronger estimates (15)–(19) below remove the logarithmic loss and give both converses. The limiting law at a fixed positive parameter remains open here.

**Upper bound.** In (9) use $N=\lceil Tn\rceil$, $T$ any fixed sufficiently large constant. A slab count gives $W\le C k N^2(1+\log N)$ by summing the $O(kN^2s)$ bound at each dyadic depth $s$. Hence $\mathcal D_A\le C(k w_N^2+w_N^3)$, which vanishes at each fixed $T$. Pinning only affects the critical reference marginal by $O(T^{-\delta})$ in total variation by (M). Now let $T$ increase. The argument works for the union of $O(k)$ arbitrary axis-parallel square patches of side at most $2n+1$, in any positions within the window.

**Lower bound.** On the middle planes choose a grid of sites $S$ away from the lateral edges and spaced by four in both horizontal directions. There are $M\asymp k n^2$ centers and all their neighbors are observed. For each $x\in S$ put
$$
 N_{x,i}=\sigma_{x+e_i}+\sigma_{x-e_i},\quad
 a_x=\beta_c\sum_i N_{x,i},\quad b_x=u\cdot N_x.
$$
Write $\rho(P,Q)=\sum_\eta\sqrt{P(\eta)Q(\eta)}$ for Hellinger affinity. We claim for all small $m$ and large $n$ that
$$
 1-\|\nu|_A-\mu|_A\|_{\rm TV}\le \rho(\mu|_A,\nu|_A)\le \exp(-c m^2kn^2). \tag{13}
$$
The first inequality is pointwise comparison of the minimum with the geometric mean. Given the observed non-centers $A\setminus S$, the center spins are independent with fields $a_x$ in the first law and $a_x+m b_x$ in the second. Indeed this holds given the entire complement of $S$, and the kernels only use the observed neighbors. For $\psi(a)=\log(2\cosh a)$ the log affinity at one center is
$$
 \psi(a_x+m b_x/2)-\tfrac12[\psi(a_x)+\psi(a_x+m b_x)]\le -c m^2 b_x^2,
$$
by the positive lower bound on $\psi''$ on the compact interval of possible fields. Multiply over centers and apply Cauchy–Schwarz in the sum over observed non-centers. This bounds the square of the joint affinity by $\mu[\exp(-2c m^2\sum_{x\in S} b_x^2)]$.

Choose $j$ maximizing $|u_j|$. The neighbor pattern with both spins on axis $j$ positive and a specified pair of opposite spins on each other axis gives $b_x^2\ge4/3$. Its conditional probability given all other sites is at least $p_0>0$ by finite energy. The six-site neighborhoods are disjoint. Conditioning successively on the other neighborhoods thus bounds the last expectation by
$$
 (1-p_0(1-e^{-8cm^2/3}))^M\le e^{-c' m^2 M}.
$$
This proves (13), including a positive lower bound on total variation when $m n\sqrt{k}$ is bounded away from zero.

In particular, for just one layer of thickness three the upper and lower powers are both one. For the entire cube, the lower argument with $k\asymp n$ gives total variation tending to one already at $m n^{3/2}\to\infty$. In the other direction $\mathcal D_\Lambda\le C m^2|\Lambda|$ by the tiling inequality and the entropy bound before (9). Using an enlarged cube and (M) as above gives total variation tending to zero for $m n^{3/2}\to0$ without a logarithmic loss. The bounded local-parameter regime on the full cube was treated in [#14757, (15)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/experiment.md).
