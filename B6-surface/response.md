# The score of every fixed critical marginal

Let $\mu$ be the isotropic critical law. For $h=m u$ in the traceless plane, $m=|h|$ and $|u|=1$, let $\nu_h$ be any translation-invariant Gibbs law at $\beta_c\mathbf1+h$. Write $D_u$ for the symmetrized directional bond contrast, $P_R F=\mu[F\mid Q_R^c]$, and $B_{R,u}=\sum_{y\in Q_R}D_u(y)$. Use the finite Gibbs kernel at every exterior assignment. In this section suppose, after decreasing $\delta$ if necessary, that $0<\delta\le 1/2$. Use (E+) for spin-even $F$ on $Q_l$ with $R\ge l\ge1$, and (A+), in the form
$$
 \|P_R F-\mu F\|_\infty\le C(l/R)^{1+\delta}\|F\|_\infty,
 \qquad \|P_R D_u(0)\|_\infty\le C R^{-2-\delta}.
 \tag{R1}
$$
Use also the conditional shell estimate (11) with (18). Its consequence here, for $A$ contained in a fixed number of cube surfaces or outer neighbor boundaries in $Q_R$, is
$$
 \mathbb E_{\nu_h}\!
 \left\|\nu_h(\sigma_A\in\cdot\mid Q_R^c)
       -\mu(\sigma_A\in\cdot\mid Q_R^c)\right\|_{\rm TV}
 \le C\min(1,mR).
 \tag{R2}
$$
Indeed use Cauchy–Schwarz when $mR$ is small and the trivial bound otherwise. The same boundary is used in both kernels.

**Theorem.** For a bounded spin-even function $F$ supported on a fixed number of shells in $Q_n$, uniformly in the locations, direction and state,
$$
 |\nu_h F-\mu F|\le C\min(1,mn)\|F\|_\infty. \tag{R3}
$$
For every fixed spin-even local $F$,
$$
 \boxed{\quad
 \nu_h F=\mu F+\sum_{y\in\mathbb Z^3}\mu[F D_h(y)]
       +O_F(m^{1+\delta/5}),\qquad D_h=mD_u .
 \quad} \tag{R4}
$$
The series is absolutely convergent. The constant in (R4) is independent of $u$ and the perturbed state. Thus this is a Fréchet derivative on the full traceless plane. In a spin-flip invariant family such as the free states, it identifies the actual derivative of every atom of every fixed marginal. In general it identifies the spin-flip symmetrized marginal.

## 1. Summable shell increments

For $F$ supported on $Q_n$, use
$$
 F-\mu F=(F-P_n F)+\sum_{s=n,2n,4n,\ldots}(P_s F-P_{2s} F). \tag{R5}
$$
Convergence is uniform by (R1). The first term is centered under the critical kernel in $Q_n$. If $F$ is a shell test as above, (R2) bounds its perturbed expectation by $C\min(1,mn)\|F\|_\infty$. Each subsequent increment is centered under the critical kernel in $Q_{2s}$ by the tower property. This holds for every exterior assignment by locality and finite energy. Its only varying part in that cube is $P_s F-\mu F$, supported on the outer neighbor boundary of $Q_s$. Thus (R1)–(R2) bound its perturbed expectation in absolute value by
$$
 C \min(1,ms)(n/s)^{1+\delta}\|F\|_\infty .
$$
The dyadic sum is at most $Cmn\|F\|_\infty$, proving (R3). For any fixed $F$ the same tail estimate applies, regardless of whether the first term is a shell test.

## 2. The derivative as a series of finite kernel responses

For the initial term set $R=n$, $U=F-\mu F$. For the other terms take $R=2s$, $U=P_s F-\mu F$. In both cases the increment is $U-P_R U$. Put
$$
 C_{R,u}(U)=P_R(U B_{R+1,u})-(P_R U)(P_R B_{R+1,u}).
$$
This covariance depends only on the outer neighbor boundary of $Q_R$. Indeed $B_{R+1,u}$ includes each bond incident to $Q_R$ with full coefficient, and the remaining bonds are constant in the kernel and cancel. The same observation gives the conditional density at the new couplings by tilting with $m B_{R+1,u}$. Taylor expansion of the finite kernel at each fixed exterior gives
$$
 \nu_h(U-P_R U)
   =m\,\nu_h C_{R,u}(U)+O(m^2 R^6\|U\|_\infty).
$$
For this uniform bound the second derivative is a third joint cumulant with two insertions of $B_{R+1,u}$, bounded by $C R^6\|U\|_\infty$ at every intermediate parameter. The covariance is spin-even and bounded by $C R^3\|U\|_\infty$. Applying (R3) to this shell function, with the observation cube enlarged to $Q_{R+1}$, therefore gives
$$
 \nu_h(U-P_R U)=m\,c_{R,u}(U)+O(m^2 R^6\|U\|_\infty),\qquad
 c_{R,u}(U)=\mu[(U-P_R U)B_{R+1,u}].
 \tag{R6}
$$

For $R=2s$, divide the increment estimate in §1 by $m$ and let $m\downarrow0$ in (R6). This bounds the absolute value of the coefficient by $C s(n/s)^{1+\delta}\|F\|_\infty$. Hence the series of the coefficients is absolutely convergent, with tail after scale $r\ge n$ bounded by $C n^{1+\delta}r^{-\delta}\|F\|_\infty$. To see the error in (R4), take $r$ in the progression $n,2n,\ldots$ comparable to $m^{-1/5}$ for sufficiently small $m$ at fixed $n$. The two tails in (R5) and in its linear approximation together cost at most $C_F m r^{-\delta}$. For the remaining increments, use $\|U\|_\infty\le C(n/s)^{1+\delta}\|F\|_\infty$ in (R6). Their errors and the initial error sum to at most $C_F m^2 r^{5-\delta}$. Both bounds are $O_F(m^{1+\delta/5})$.

## 3. Identification with the covariance operator

For $|y|_\infty=d\ge 10n$, project successively near zero and near $y$ in disjoint cubes of radius $\lfloor d/3\rfloor$. The first conditional mean is supported outside the other cube. Since $\mu D_u(y)=0$, (R1) yields
$$
 |\mu[F D_u(y)]|\le C n^{1+\delta} d^{-3-2\delta}\|F\|_\infty.
 \tag{R7}
$$
This proves absolute convergence of the spatial series. To identify it with the coefficient series one must also control the boundary term in summing (R6).

The necessary surface estimate is
$$
 \|P_r B_{r+1,u}\|_2\le Cr. \tag{R8}
$$
For dyadic $a\ge2$ put $f_{a,y}=\mu[D_u(y)\mid Q_a(y)^c]$, and use $f_{1,y}=D_u(y)$. Then
$$
 \sup_y\sum_z |\mu[f_{a,y}f_{a,z}]|\le C a^{-1-2\delta}.
$$
Indeed the $O(a^3)$ near sites cost $C a^{-4-2\delta}$ each by (R1). At distance $d>10a$ use two disjoint projections as in (R7), now with the tower property at both ends to get $C d^{-4-2\delta}$. Partition $Q_{r+1}$ by depth from $Q_r^c$. The sites of depth less than four, including those outside $Q_r$, number $O(r^2)$ and their sum has $L^2$ norm at most $Cr$ by the $a=1$ estimate. For $2a\le\operatorname{dist}_\infty(y,Q_r^c)<4a$, dyadic $a\ge2$, the layer contains at most $C r^2a$ sites. Since $Q_a(y)\subset Q_r$, one may replace $D_u(y)$ by $f_{a,y}$ before applying $P_r$. By contraction the projected layer sum has $L^2$ norm at most $C(r^2a\,a^{-1-2\delta})^{1/2}=Cr a^{-\delta}$. Summing the layers proves (R8).

In the partial sum of the coefficients of (R6) ending with the increment to radius $r$, every $B_{R+1,u}$ may be replaced by $B_{r+1,u}$. All additional terms are exterior measurable at $Q_R$ and pair to zero with the centered increment. The coefficients therefore sum to
$$
 \mu[(F-P_r F)B_{r+1,u}].
$$
Since $\mu B_{r+1,u}=0$, (R1) and (R8) bound the omitted term by
$$
 |\mu[(P_r F)B_{r+1,u}]|
 \le \|P_r F-\mu F\|_2\,\|P_r B_{r+1,u}\|_2
 \le C n^{1+\delta}r^{-\delta}\|F\|_\infty .
$$
It vanishes. Thus the coefficient is exactly the spatial sum in (R4).

## 4. The actual critical marginal score

For a finite set $A$, write $p_h^A$ for the marginal under a spin-flip invariant choice of $\nu_h$, or the symmetrized marginal otherwise. The critical atom probabilities $p_0^A(\omega)$ are positive. Apply (R4) to $F=(\mathbf1_{\sigma_A=\omega}+\mathbf1_{\sigma_A=-\omega})/2$. By spin symmetry at zero and the evenness of $D_u$,
$$
 p_h^A(\omega)=p_0^A(\omega)\big(1+S_{A,h}(\omega)\big)+O_A(m^{1+\delta/5}),\qquad
 S_{A,u}=\sum_y\mu[D_u(y)\mid\sigma_A].
 \tag{R9}
$$
For fixed $A$ the sum converges absolutely on every atom by (R7), hence also in $L^2$. For a cube the permutation average cancels the linear term by equivariance, since the average of the permuted vectors $h$ is zero. This settles the invariant component left undifferentiated in [#14757, (13)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/consequences.md). For $A=Q_n$ the score is exactly the cutoff score of [#13269, part 2](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md). Consequently the actual Fisher information along $u$ at criticality is its squared norm, equal to $\kappa|Q_n|+O(n^2)$ for unit $u$ by that result. The differentiation is at fixed $n$ before the size asymptotic.

## 5. Fisher information on observed sheets

If $A\subset Q_n$ lies on at most $k$ coordinate planes, then for every unit traceless $u$,
$$
 I_A(u)=\mu[S_{A,u}^2]\le C k n^2. \tag{R10}
$$
Indeed (R9) gives $S_{A,u}=\mu[S_{Q_n,u}\mid\sigma_A]$. By [#13269, (9)](https://github.com/Greyyy-HJC/ising-3d/blob/de23f3ca2b1cf73fba112132325b00977650e82d/B6-critical/proof.md), $S_{Q_n,u}=B_{n-1,u}+O_{L^2}(n)$. For the projection of $B_{n-1,u}$ use the layer proof of (R8) with distance to $A$ in place of depth. At each scale $a$, including the first layer, there are at most $C k n^2 a$ centers. The replacement by $f_{a,y}$ is permitted for $a\ge2$ because $Q_a(y)$ misses $A$. Thus the projected norm is at most $C\sqrt{k}\, n\sum_a a^{-\delta}$ with the sum dyadic. This proves (R10).

For the union of $k$ three-plane slabs in the detection argument, $I_A(u)\asymp k n^2$. To see the lower bound, use the same separated grid $S$ of $\asymp k n^2$ centers with all neighbors observed. Write $N_{x,i}=\sigma_{x+e_i}+\sigma_{x-e_i}$, $a_x=\beta_c\sum_i N_{x,i}$, $b_x=u\cdot N_x$. The exact conditional score of $\sigma_S$ given $\sigma_{A\setminus S}$ is
$$
 \sum_{x\in S} b_x(\sigma_x-\tanh a_x).
$$
The Gibbs kernel factors into single-site kernels with fields $a_x+m b_x$, also after symmetrizing the state. This conditional score is the full score minus its conditional mean given the non-centers, so its second moment is at most $I_A(u)$. By conditional independence that moment equals $\sum_{x\in S}\mu[b_x^2\operatorname{sech}^2 a_x]\ge c |S|$. Indeed at an axis $j$ maximizing $|u_j|$, both neighbors can be positive and the pairs on the other axes opposite, with probability bounded below by finite energy. On this pattern $b_x^2\ge4/3$.

## 6. An unconditional surface entropy bound

Let $\bar\nu$ be the spin-flip symmetrization of $\nu_h$. For the union $A\subset Q_n$ of $k$ observed sheets as in §5, or $k$ cube surfaces, write $p=\bar\nu|_A$, $p_0=\mu|_A$. With the conditional entropy estimate (17) and the initial relative mixing bound, one gets
$$
 H(p\mid p_0)\le C k m^2 n^2 \qquad (mn\le c). \tag{R11}
$$
In particular this is valid for the free states without symmetrization. Take $R=\lceil Tn\rceil$ at a sufficiently large fixed ratio $T$, and let $q$ be the law on $A$ obtained by averaging the critical kernel in $Q_R$ over the exterior under $\bar\nu$. Convexity and (17) give $H(p\mid q)\le C(k m^2 R^2+m^3R^3)$, since the symmetrized state is also a translation-invariant Gibbs state.

For each atom $\omega$ use the spin-even indicator average $F_\omega$ from §4. The initial relative mixing bound gives $\|P_R F_\omega\|_\infty\le C p_0(\omega)$. This predictor is a function of one shell, so (R3) gives
$$
 |q(\omega)-p_0(\omega)|=|(\bar\nu-\mu)P_R F_\omega|
 \le Cmn\,p_0(\omega).
$$
By the entropy inequality applied to $\log(q/p_0)$,
$$
 H(p\mid p_0)\le 2H(p\mid q)+\log\sum_\omega q(\omega)^2/p_0(\omega).
$$
The sum is $1+\sum_\omega(q(\omega)-p_0(\omega))^2/p_0(\omega)\le1+C m^2n^2$. This proves (R11). In particular the total variation bound for the observed sheets is $C\min(1,mn\sqrt k)$ for symmetrized states.

For the same symmetrized laws, (14) has an $O(mn)$ error in $L^1$ when $mn\le c$. Apply (R11) to the six faces of $\Gamma$ and use the explicit bounds in (15)–(17) in the interior entropy cancellation. They give $H(\bar\nu|_\Lambda\mid\widetilde\mu_\Lambda)\le C(m^2 n^2+m^3n^3)$. The change of log normalizer has the same bound, and Pinsker gives the assertion.
