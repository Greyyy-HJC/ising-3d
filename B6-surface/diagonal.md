# A uniform boundary estimate for diagonal contrasts

Use $G(z)\le C/(1+|z|_\infty)$, the plus-boundary magnetization bound $m^+_R(0)\le C R^{-1/2}$ and the following relative mixing estimate at criticality. Put $Q_s(x)=x+([-s,s]^3\cap\mathbb Z^3)$, $Q_s=Q_s(0)$ and $S_R=Q_R\setminus Q_{R-1}$. For some $\delta>0$, whenever $U$ depends on $Q_s$ and $V$ on the exterior of $Q_{R-1}$, assume
$$
 |\operatorname{Cov}(U,V)|\le C(s/R)^\delta\,\mu|U|\,\mu|V|,\qquad R\ge C_0 s,\quad s\ge1. \tag{M}
$$
Here $\mu$ is the infinite-volume critical spin state. The [initial mixing proof](initial.md) supplies (M), and (A1)–(A2) give the two power bounds above. This chapter reproduces [our earlier diagonal proof](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/exterior.md) with updated input references. We use the folding and patch strategy of [Huang, §§9.1 and 14.5](https://hexagonmath.org/pdf/2612.02399v2#page=75). The spatial oddness in Theorem 14.12 there is with respect to a coordinate plane. We need a **diagonal plane**. The single-spin test below avoids a second pair of patches. We include the lattice difference argument, since the normal can be almost perpendicular to the displacement and the mirror midpoint may be off lattice.

**Proposition.** Uniformly in the assignment of all spins outside $Q_{R-1}$,
$$
 |\mu[E_1(0)-E_2(0)\mid \sigma_{Q_{R-1}^c}]|\le C R^{-2},
 \qquad E_i(0)=\tfrac12\sigma_0(\sigma_{e_i}+\sigma_{-e_i}). \tag{D}
$$
By permutation this controls the entire traceless projection. Constants below can increase for bounded radii.

## 1. A reflected spin tested against a patch

Let $\theta$ exchange coordinates 1 and 2, $v=e_1-e_2$ and $P=\{x:x\cdot v=0\}$. Let $y\in S_R$ have depth $u=y\cdot v>0$ and let $B=Q_l(y)$ with $0\le l\le c_*u$. Choose $c_*$ sufficiently small throughout. Write $F_B^\pm$ for the indicator of a constant $\pm$ assignment in $B$, divided by its probability. With $s=\max(1,l)$, set
$$
 H(z)=\mu[\sigma_0 F^+_{Q_l(z)}],\qquad M=R^{-1/2}(s/R)^{\delta/2}.
$$
We claim, for $p=e_1$ or $-e_2$,
$$
 |\mu[(\sigma_p-\sigma_{\theta p}) F_B^+]|=|H(y-p)-H(y-\theta p)|\le C M u/R^2. \tag{1}
$$

**Transfer in a long direction.** Write $T_w$ for translation by $w$ on function arguments and $d_w=T_w-I$. For any signed axis or signed face diagonal $w$ with $|z\cdot w|\ge R/10$,
$$
 |d_w^j H(z)|\le C_j M R^{-j},\qquad 0\le j\le 3. \tag{2}
$$
A fixed smaller fraction works after decreasing $c_*$. Orient $w$ for positive projection (reverse and translate the difference if necessary). Reflection in $x\cdot w=0$ gives the positive semidefinite form $\mu[A\,\theta_w B]$ on observables supported in the positive closed half-space. Indeed condition on the plane in symmetric free boxes and take the limit. Translation by $w$ on this space is a symmetric positive contraction $T$. Moving the shift to the other side shows symmetry. Positivity follows from reflection in $x\cdot w=-|w|^2/2$, a site plane for a diagonal and a bond plane for an axis. In the bond case expand each crossing weight as $\cosh\beta(1+\tanh\beta\,\sigma_i\sigma_{\theta i})$. Contractivity follows by iterating $\|T^n A\|^2\le\|A\|\|T^{2n} A\|$, since the translated norms are bounded by the ordinary $L^2$ norm. This also deals with the null space before completion.

Translate the spin and the centered patch $F^+-1$ together so the spin is at $-q$, where $q$ is an integral vector with $q\cdot w=\lfloor z\cdot w/2\rfloor$ (use a signed coordinate). In the reflected form their positive-side centers are $-\theta_w q$ and $z-q$. Reserve $k=\lfloor R/1000\rfloor$ steps by pulling the latter center back by $kw$. Both centers still have depth at least $cR$. Thus the difference is a matrix element of $T^k(T-I)^j$. Its operator norm is at most $C_j R^{-j}$ by the spectral theorem. The squared reflected norms are at most $C/R$ for the spin by the two-point bound, and $C(s/R)^\delta$ for the centered patch by (M) applied to its mirror pair, since $\mu|F^+-1|\le 2$. This proves (2) without needing a uniform bound on the ordinary second moment of a normalized rare event.

**Short normal projection.** For $u\ge R/5$, (2) in direction $v$ proves (1). Otherwise the segment from $y-p$ to its mirror, including all points at bounded distance from it, has maximum norm at least $0.7R$ for large $R$. Along it we need
$$
 |(T_v+T_{-v}-2I)H|\le C M/R^2. \tag{3}
$$
At a point $z$ of this segment write $v=w-w'$ with both projections large. If both $|z_1|,|z_2|\ge R/4$, use $e_1,e_2$. Otherwise $|z_1|,|z_2|\le 0.46R$ and $|z_3|\ge0.7R$, so use $e_1+e_3,e_2+e_3$. The projections remain larger than $R/10$ in magnitude within distance $R/30$.

Here are details for the mixed difference. Put $A_{h,w}=(T_{hw}-T_{-hw})/(2h)$ for dyadic $h$. The identity
$$
 A_{2h,w}-A_{h,w}
 =\frac{(T_{hw}-T_{-hw})(T_{hw}+T_{-hw}-2I)}{4h}
$$
bounds the difference on $H$ by $C h^2 M/R^3$, by writing each long first difference as a sum of unit differences and using (2) of order three. In the product $A_{h,w}A_{h,w'}$ the cost of doubling $h$ is at most $C h M/R^3$, using the other operator's absolute coefficient sum $1/h$ or $1/(2h)$. Stop at the largest dyadic $h\le R/1000$. The final product is bounded by $C M/R^2$ by (2) of order zero. Summing back to $h=1$ costs the same. Replacing the two centered differences at $h=1$ by forward differences costs $O(M/R^2)$ by (2) of order two, since the other unit operator has bounded coefficient sum. Finally
$$
 T_v+T_{-v}-2I=T_{-w-w'}(T_w-T_{w'})^2.
$$
Expanding the square in $d_w,d_{w'}$ gives (3). On the normal lattice line through $y-p$, the values of $H$ are symmetric about the mirror by permutation invariance. The two central values agree for a half-integral midpoint, and the central slopes are opposite for an integral midpoint. Summing (3) from the center to the edge between $y-p$ and $y-\theta p$ costs at most $C u$ steps. This proves (1).

## 2. Folding and wiring

Use a symmetric free cube much larger than $Q_R$. For representatives in $x\cdot v>0$ set
$$
 s_x=(\sigma_x+\sigma_{\theta x})/2,\qquad t_x=(\sigma_x-\sigma_{\theta x})/2.
$$
On $P$ set $s_x=\sigma_x,t_x=0$. Then $E_1(0)-E_2(0)=s_0(t_{e_1}-t_{-e_2})$. Each off-plane pair has exactly one active sign. Given the support of $t$, the two systems are independent zero-field Ising models on complementary induced graphs, with the plane always in the $s$ graph. This follows by adding mirror bonds, giving coupling $2\beta_c$ within either graph off the plane and from the plane into the $s$ graph, with $\beta_c$ on in-plane edges. No edge jumps the diagonal plane.

The support law is positively associated. Its weight is a product of two partition functions on complementary sets, each log-supermodular in its active set. Indeed add isolated inactive vertices (this changes the weight by a modular factor), then reveal all edges with active endpoints. Log partition functions have nonnegative first and mixed partials in the bond strengths by the Griffiths inequalities. Thus the gain from activating a vertex increases with the previous active set, including the additional edges revealed. Taking complements preserves log-supermodularity. The lattice FKG inequality now applies.

In each system use the zero-field FK representation with independent fair signs on open components. If $W$ depends on $S_R$ and $|W|\le1$, reversing the sign of any marked component missing the shell shows
$$
 |\mathbb E[s_0 t_p W]|
 \le \mathbb P_s(0\leftrightarrow S_R)\,
       \mathbb P_t(p\leftrightarrow S_R). \tag{4}
$$
Shell vertices here and below are folded to their representatives. Indeed both connections are necessary and conditionally independent given the support. Their conditional probabilities are oppositely monotone by FK comparison on induced graphs, so association bounds the expectation of the product by the product of expectations. Missing endpoints count as disconnection.

In either system, bound the probability of reaching a target set by requiring all target signs to be active and equal, with either common sign allowed. Given the support, the probability of the requirement is increasing in this system's support. It vanishes if a target is absent, and otherwise the constant-sign indicator has a nonnegative expansion in even spin products, so apply Griffiths. Weighting the support by this probability increases the mean connection probability by association. On the resulting supports, wiring the target by infinite ferromagnetic couplings only increases connectivity. Consequently the original connection probability is bounded by the expected product of the marked spin (zero if absent) and the common target sign under this requirement. This last identity follows from the FK coloring, or by sending the added couplings to infinity.

For $s$ wire the full folded shell. The unfolded assignment is constant on $S_R$, so the bound is the plus-boundary magnetization at the center, at most $C R^{-1/2}$. For $t$ wire just a patch $B$ from §1, wholly in the open half-space. Unfolding and using global spin symmetry gives the upper bound
$$
 \frac{\mathbb E[t_p F_B^+ F_{\theta B}^-]}
      {\mathbb E[F_B^+ F_{\theta B}^-]}. \tag{5}
$$
Use the infinite-volume normalizations from §1, which cancel.

## 3. Unfolding and summing

In this finite box condition on all plane spins. Write $b_\pm=\mathbb E[F_B^\pm\mid P]$. Uniformly $c\le b_\pm\le C$. Indeed if $u$ is large, a cube of radius $\lfloor u/4\rfloor$ about $y$ misses $P$. By (M) and the Gibbs property, conditioning on any assignment of its boundary gives a mean between $1/2$ and $3/2$, choosing $c_*$ small. Every such assignment has positive probability in the full lattice and the conditional kernel is the same in the finite box. Average now over the boundary given the plane. Bounded depths are covered by finite energy.

Given the plane, the two halves are independent mirror copies. The denominator in (5) is $\mathbb E[b_+b_-]\ge c^2$. Its numerator is
$$
 \tfrac12\mathbb E\!\left[
 b_-\,\operatorname{Cov}(\sigma_p,F_B^+\mid P)
 -b_+\,\operatorname{Cov}(\sigma_p,F_B^-\mid P)\right].
$$
Both displayed contributions have the indicated nonnegative sign by conditional FKG. Spin reversal and the bound on $b_\pm$ therefore bound (5) by
$$
 C\mathbb E[\operatorname{Cov}(\sigma_p,F_B^+\mid P)]
 = C\mathbb E[(\sigma_p-\sigma_{\theta p})F_B^+].
$$
Pass to the free limit for fixed $R$ and patches. This last expectation is covered by (1). No conditional independence assertion for infinite half-spaces is needed.

For dyadic $U=1,2,4,\ldots\le 2R$, cover $S_R\cap\{U\le x\cdot v<2U\}$ by at most $C R/U$ patches with centers there and radii $\lfloor c_* U\rfloor$. On each face one tangential coordinate runs over length $O(R)$ and, at each such value, another runs over an interval of length $O(U)$. A grid of squares of side $\lfloor c_*U\rfloor+1$, taking a shell point of the strip in each occupied square, gives the count. With (1) the sum of the patch costs at this depth is at most
$$
 C (R/U)\,R^{-1/2}(U/R)^{\delta/2}\, U/R^2
 = C R^{-3/2}(U/R)^{\delta/2}.
$$
The geometric sum is $O(R^{-3/2})$. Combine with the $s$ estimate in (4) and take the supremum over $W$. This proves the **$L^1$** bound $C R^{-2}$ for the projection on $S_R$.

Finally let $r=\lfloor R/(2 C_0+4)\rfloor$. By the nearest-neighbor Gibbs property the projection on the exterior of $Q_{r-1}$ is a function of $S_r$ alone. Its absolute mean is at most $C r^{-2}$. Apply (M) to its absolute value against any normalized indicator on $S_R$, and use the tower property. This gives the same bound up to a constant for every assignment on $S_R$. The Gibbs property proves (D).

## 4. Every fixed local probe with the same two parities

More generally, if $V$ is supported in a fixed $Q_b$, even under spin flip and odd under $\theta$, then
$$
 \|\mu[V\mid\sigma_{Q_{R-1}^c}]\|_\infty\le C_b\|V\|_\infty R^{-2}. \tag{4a}
$$
Indeed reversing all $t$ signs on the inner cube implements $\theta$, while reversing all $s$ signs there implements $\theta$ followed by spin flip. If one system has no connection from that cube to the shell, flip its components meeting the cube, preserving any shell test and reversing $V$. Thus (4) holds with the two events of a connection from some inner site, and a factor $\|V\|_\infty$. Use a union bound over the finitely many possible marked sites in each system. For an $s$ site the same wiring gives an average of plus-boundary spin means within $Q_b$, still $O_b(R^{-1/2})$ by comparison with a centered box of radius $\lfloor R/2\rfloor$ about the site. For any fixed $t$ site $p$, the argument for (5) is unchanged. In (1) the two arguments now differ by $(p\cdot v)v$ up to sign. Sum at most $2b$ unit normal increments. For $u\ge R/5$ each uses (2), and otherwise each is within $O(u+b)$ steps of its symmetry center and uses (3). Since $u\ge1$, this costs only a factor depending on $b$. Patch summation and the last buffer apply verbatim. The constants need not be uniform as $b$ grows.
