# Strict upper growth from three collinear test regions

**Result.** In the critical nearest-neighbor cubic Ising model of [the bubble note](bubble.md), there are $\epsilon>0$ and $C<\infty$ such that
$$
 \frac{\chi_L}{\chi_r}\le C(L/r)^{2-\epsilon},
 \qquad \frac{g(L)}{g(r)}\le C(r/L)^{1+\epsilon}
 \qquad(1\le r\le L).
 \tag{S1}
$$
This is the upper growth conclusion of [T. C. Huang, §5.3, Corollary 5.5](https://hexagonmath.org/pdf/2612.02399v2#page=39). We use Huang's transverse Gaussian argument, four-colour count and reflection-positivity criterion. We give a different last step for rigidity. We put the three fixed tests along a line and compare the fourth cumulant outside a thin box with an explicit harmonic function. In particular we need neither joint real analyticity of four-point functions nor any regularity theorem for a limiting spin field.

**Dependencies.** We use the pair and bubble estimates (1), the finite switching identities (7)–(8), and the pair compactness, reflection positivity and complex-time argument in §7 of [bubble.md](bubble.md). We use the count (A3) of [arm.md, §1](arm.md) only. All these inputs have proofs in the indicated sections. The one-arm theorem, perturbed-state comparisons and relative mixing are unnecessary for (S1). The stronger mixing and diagonal estimates are derived in the chapter on strict powers.

## 1. Four separated labels or repeated labels

Write $J$ for minus half the fourth joint spin cumulant. For every fixed $K<\infty$,
$$
 \operatorname{diam}_\infty\{x_1,x_2,x_3,x_4\}\le K R
 \quad\Longrightarrow\quad
 J(x_1,x_2,x_3,x_4)\ge c_K A_R^2,\qquad A_R=\chi_R/R^3 .
 \tag{S2}
$$
The following extension of (A4) in the arm note is [Huang, Proposition 2.2](https://hexagonmath.org/pdf/2612.02399v2#page=18). Work first on a finite ferromagnet with pair matrix $G$. Set $a_i(u)=G(x_i,u)$ and $H_{ij}(u,v)=a_i(u)a_j(v)+a_i(v)a_j(u)$. For every finitely supported $w\ge0$,
$$
 \left(\sum_u w(u)\prod_{i=1}^4 a_i(u)\right)^2
 \le J(x_1,x_2,x_3,x_4)
 \sum_{ij\mid kl}\sum_{u,v}w(u)w(v)G(u,v)^2 H_{ij}(u,v)H_{kl}(u,v).
 \tag{S3}
$$
The outer sum uses any two distinct pairings. The kernel in this formula is the same zero-field finite-graph pair used in (7)–(8) of the bubble note.

To check (S3) fix a labelled total of edge copies as in (A3). Write $N_u$ for the number of allocations to four colours with respective boundaries $x_i u$ in colour $i$, and $S=\sum_u w(u)N_u$. For a pairing $\pi=ij\mid kl$ group colours $i,j$ and $k,l$ and fix the total in each group. Switching as in (7) within each group turns the prescribed boundaries into a pair and a vacuum, requiring the marked union component of that group to visit $u$. Thus after a colour permutation $S$ equals the sum, over the $R_\pi$ allocations of (A3), of
$$
 Z=\sum_{u\in C_1\cap C_2}w(u),
$$
where each $C_j$ uses its own pair and vacuum. If $D_\pi$ is the corresponding sum of $Z^2$, Cauchy–Schwarz gives $S^2/R_\pi\le D_\pi$. Add this for the two selected pairings $\pi,\rho$. By (A3), $S^2\le T(D_\pi+D_\rho)$, where $T$ counts allocations with the four labels connected in the union of the **two source colours**. If either pairing count or $T$ is zero the assertion follows from (A3) and $S=0$.

Take square roots, sum over totals with common weight $Z_0^{-4}\prod_e K_e^{M_e}/M_e!$ (vacuum mass $Z_0$, total edge multiplicities $M_e$), and apply Cauchy–Schwarz. The sum of $S$ gives the row product on the left of (S3), before squaring. The sum of $T$ gives $J$ by (7), since its other colours are independent vacua. In $D_\pi$ the two groups become independent on summing. Each group's mass of visits to $u,v$ is at most $G(u,v)H_{ij}(u,v)$ by (8). This proves (S3), including coincident labels with their roots retained. It passes to free limits by convergence of the spin moments.

For (S2), take $w$ uniform on the cube of radius $\lfloor R/3\rfloor$ centered at $x_1+\lceil(K+4)R\rceil e_1$. Every distance to a mark is comparable to $R$ with constants depending on $K$, so $a_i\asymp_K A_R$ on the cube. Its diameter is at most $R$, hence
$$
 \sum_{u,v}w(u)w(v)G(u,v)^2\le C B_R/R^3\le C A_R^2.
$$
Therefore (S3) implies $c_K A_R^8\le C_K J A_R^6$, giving (S2).

## 2. Extremal pair growth would give the Coulomb kernel

Along any sequence $R\to\infty$, take a subsequence as in §7 of the bubble note. The measures $\chi_R^{-1}\sum_z G(z)\delta_{z/R}$ converge vaguely to $k(|x|)\,dx$, with $|\cdot|$ the Euclidean norm in the continuum. This limit gives $[-1,1]^3$ mass one, has no atom at zero, and satisfies (20) there. The function $k(t)$ is positive and real analytic for $t>0$ by the positive-time extension along the first axis. Define for smooth compactly supported real $f$
$$
 S_R(f)=\frac{1}{R^3\sqrt{A_R}}\sum_{x\in\mathbb Z^3} f(x/R)\sigma_x .
$$
By the same translated-test argument as in §8 of the bubble note,
$$
 \mu[S_R(f)S_R(b)]\ \longrightarrow\
 \iint f(x)b(y)k(|x-y|)\,dx\,dy .
 \tag{S4}
$$
Convergence also holds for tests converging uniformly with supports in fixed compact sets, by boundedness of the rescaled pair mass on compact sets.

For $D>0$ let
$$
 H_D(t)=\int_{\mathbb R^2} e^{-|y|^2/D^2} k\big(\sqrt{t^2+|y|^2}\big)\,dy,\qquad t>0 .
$$
Plane reflection positivity and (S4) make $(H_D(t_i+t_j))_{ij}$ positive semidefinite for any positive $t_i$. Indeed the transverse Gaussian is the autocorrelation of a constant multiple of $e^{-2|y|^2/D^2}$. Use this function times smooth approximations to unit masses at times $t_i$ in the positive half-space. First use compact transverse cutoffs, then remove them using the integrable Gaussian tails and the boundedness of the kernel at positive time separation. Taking coefficients $1,-1$ gives midpoint convexity and hence convexity by continuity. Polar coordinates give
$$
 H_D(t)=2\pi e^{t^2/D^2}\int_t^\infty u e^{-u^2/D^2} k(u)\,du,\qquad
 H_D'(t)=2t H_D(t)/D^2-2\pi t k(t).
$$
For fixed $t>0$, $H_D(t)=O_t(1+D)$ as $D\to\infty$ by the bound $k(u)\le C/u$ at infinity. The pointwise limit of the nondecreasing derivatives is thus $-2\pi t k(t)$, so $t k(t)$ is nonincreasing.

Consequently for $0<s<1$, writing $Q=[-1,1]^3$,
$$
 \int_{sQ} k(|x|)\,dx-s^2\int_Q k(|x|)\,dx
 =s^2\int_Q\left[s k(s|x|)-k(|x|)\right]\,dx\ge0.
$$
If equality holds at $s=1/2$, continuity gives $t k(t)=(t/2)k(t/2)$ for $0<t<1$. Monotonicity makes this function constant on all the intervals $[t/2,t]$ and hence on $(0,1)$. Analyticity extends the identity to all positive $t$. It remains to exclude the case
$$
 k(t)=c/t,\qquad c>0 . \tag{S5}
$$

## 3. Three fixed tests and one moving position

Assume (S5) along the selected subsequence. Let $0<a<1/16$. Choose three nonnegative smooth functions $\varphi_1,\varphi_2,\varphi_3$ of integral one supported respectively in the Euclidean balls of radius $a$ centered at $-e_1,0,e_1$. Fix these tests before sending $R$ to infinity. Define the piecewise constant function
$$
 j_R(x)=\frac{1}{R^9 A_R^2}
 \sum_{y_1,y_2,y_3\in\mathbb Z^3}
 J(\lfloor Rx\rfloor,y_1,y_2,y_3)\prod_{i=1}^3\varphi_i(y_i/R).
$$
There exist constants $C,c_0>0$ independent of $a$ and these tests such that, for all sufficiently large $R$ depending on the tests,
$$
 0\le j_R(x)\le\frac{C}{1+|x|},\qquad
 j_R(x)\ge c_0 \quad \text{if } |x-2e_2|<1/4 . \tag{S6}
$$
In fact (7) gives the upper bound on $J$ by the product of the two pairs for **any** pairing. The three fixed lattice marks are mutually separated by at least $R/2$. Pair $\lfloor Rx\rfloor$ with a farthest one, at distance at least $cR(1+|x|)$, and pair the other two. Equation (1) bounds this product by $C A_R^2/(1+|x|)$. The lower bound follows from (S2) for a fixed diameter constant. In both estimates each $R^{-3}\sum_y\varphi_i(y/R)$ tends to one, which is why the constants can be uniform as $a$ varies.

Pass to a further subsequence with weak-* limit $j_a$ in $L^\infty(\mathbb R^3)$, using separability of $L^1$. The inequalities (S6) pass to this limit almost everywhere. For any smooth compactly supported test $f$, $\int f j_R$ differs by $o(1)$ from the fourfold multilinear $J$ applied to the scaled tests defining $S_R(f),S_R(\varphi_1),S_R(\varphi_2),S_R(\varphi_3)$. Indeed replace $f$ on each mesh cell by its value at the lower corner, using (S6) and uniform continuity. The lattice normalization is then $R^{-12} A_R^{-2}$.

### Harmonicity outside the box

Let
$$
 D_a=[-2,2]\times[-2a,2a]^2 .
$$
We claim $j_a$ is harmonic on $\mathbb R^3\setminus D_a$. Each point in this open set has a neighborhood $U$ strictly separated from $D_a$ by a coordinate plane. It suffices to test $\int(\Delta f)j_a$ for smooth $f$ compactly supported in such a $U$, with $\Delta$ the continuum Laplacian. Use the separating plane at coordinate $b$, approximating it by the lattice site plane at coordinate $\lfloor Rb\rfloor$, and write $\theta_R$ for that reflection. By strict separation, for all sufficiently large $R$ the single test lies on one side and the three other tests on the opposite side. Put
$$
 F_R=S_R(\Delta f),\qquad B_R'=\prod_{i=1}^3 S_R(\varphi_i).
$$
Cauchy–Schwarz in the reflection form for $F_R$ and $\theta_R B_R'$ on the same side gives
$$
 |\mu(F_R B_R')|^2
 \le\mu(F_R\,\theta_R F_R)\,\mu(B_R'\,\theta_R B_R')
 \le\mu(F_R\,\theta_R F_R)\,\mu((B_R')^2).
 \tag{S7}
$$
The last inequality uses ordinary Cauchy–Schwarz and reflection invariance. The second factor is bounded for each fixed choice of smears by the six-spin pairing bound and (S4). For that pairing bound, in a current with all six labels plus a vacuum, the first label is joined to at least one of the others by parity. Sum over its possible partners, switch the selected pair into the vacuum and repeat on the remaining four. Coincident labels are counted with multiplicities. All smearing weights in this use of the bound are nonnegative.

By (S4) and (S5), with $\theta$ reflection in the continuum plane, the first factor in (S7) converges to
$$
 c\iint \frac{\Delta f(x)\Delta f(y)}{|x-\theta y|}\,dx\,dy=0.
$$
The slight motion of the reflected test is allowed by (S4). Integration by parts in $x$ is valid since the inverse distance is harmonic in $x$ away from $\theta y$ and the supports have a positive gap. For the same reason each $\mu(F_R S_R(\varphi_i))$ tends to zero, while every pairing of two fixed tests remains bounded. Subtracting the three pair products from the four-spin expectation in (S7) proves $\int(\Delta f)j_a=0$. This is a local statement on the exterior, so the distributional harmonicity holds throughout it. By the standard Weyl lemma, take the smooth harmonic representative there. The bounds (S6) on the exterior then hold pointwise.

### A barrier at fixed positive width

For $x$ outside $D_a$ use
$$
 U_a(x)=\int_{-2+a}^{2-a}\frac{dt}{|x-t e_1|}.
$$
This is harmonic on the exterior, continuous up to the boundary, and tends to zero at infinity. At any boundary point choose a nearest $t_0$ to $x_1$ in the integration interval. Then $|x-t_0e_1|\le3a$, and at least one direction from $t_0$ along the interval has length at least one. Thus
$$
 U_a(x)\ge\int_0^1\frac{ds}{3a+s}
 =\log(1+1/(3a)) \qquad (x\in\partial D_a).
$$
By (S6) the boundary limsup of $j_a$ from the exterior is at most $C$, and $j_a$ tends to zero at infinity. The maximum principle gives
$$
 j_a(x)\le \frac{C\,U_a(x)}{\log(1+1/(3a))} \qquad (x\notin D_a).
$$
For example, add a positive constant to the right side, apply the bounded-domain maximum principle using a large exterior sphere and an arbitrarily close outer approximation to $D_a$, then let the constant decrease to zero. At $2e_2$ the potential is at most two. Choose $a$ sufficiently small that this contradicts the lower bound $c_0$ of (S6). The constants in (S6) are independent of $a$, and the argument only took lattice limits for fixed $a$. This excludes (S5) without extending any four-point function across colliding marks.

## 4. Uniform scales

Every subsequential pair limit has mass **strictly** larger than $1/4$ in $[-1/2,1/2]^3$ by §§2–3. The boundary has zero mass. Hence
$$
 \liminf_{R\to\infty}\frac{\chi_{\lfloor R/2\rfloor}}{\chi_R}>1/4 .
$$
Indeed a sequence attaining the liminf has a subsequence with the pair limit from §2 and the ratio converges to the half-cube mass. This proves $\chi_{2r}\le 2^{2-\epsilon}\chi_r$ for all sufficiently large integers $r$ and some fixed $\epsilon>0$. Iterate on doubling scales, absorbing the finitely many small scales into a constant, then use monotonicity of $\chi$ for intermediate lengths. Since $g(r)\asymp\chi_r/r^3$, this proves both assertions of (S1).
