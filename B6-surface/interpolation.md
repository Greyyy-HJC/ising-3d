# A local interpolation with a quadratic correction

## 1. Critical estimates and notation

Write $Q_r(x)=x+([-r,r]^3\cap\mathbb Z^3)$ and use maximum distance. Let $\mu$ be the isotropic critical state of the nearest-neighbor zero-field Ising model on $\mathbb Z^3$. Fix a unit vector $u$ with $\sum_i u_i=0$. Write
$$
 D(x)=\tfrac12\sum_i u_i\sigma_x(\sigma_{x+e_i}+\sigma_{x-e_i}),\qquad
 P_{s,x}U=\mu[U\mid\sigma_{Q_s(x)^c}].
$$
The point contrast has zero mean. Write $\mu U$ for the expectation of $U$. A spin-even function is invariant under simultaneous reversal of all spins. For dyadic integers $r\ge2$ let $f_{r,x}=P_{r,x}D(x)$, and set $f_{1,x}=D(x)$ as a convention. The two critical estimates used here are
$$
 \|f_{r,x}\|_\infty\le C r^{-2}, \tag{A}
$$
and, for a fixed $q\ge0$ and any spin-even $U$ supported on $Q_l(x)$,
$$
 \|P_{s,x}U-\mu U\|_\infty\le C(l/s)(1+\log_2(s/l))^q\|U\|_\infty,
 \qquad s\ge l\ge1. \tag{E}
$$
Both estimates refer to the **unperturbed** kernel. The nearest-neighbor property makes the conditional functions of interior observations depend only on the outer neighbor boundary. Finite energy makes the bounds valid for every boundary assignment. Throughout, conditional kernels may have arbitrary fixed exterior spins. No version of (A) or (E) in the changed couplings is assumed.

Set $J_{r,x}=f_{r,x}-f_{2r,x}$. It has mean zero given the exterior of $Q_{2r}(x)$ and is bounded by $C/r^2$. Two consequences used below are
$$
 \sup_x \sum_y |\mu(f_{r,x}f_{r,y})|\le C/r,\qquad
 \log\mu\exp\left(\sum_x b_x f_{r,x}\right)
 \le (C/r)\sum_x b_x^2 \tag{1}
$$
for all finitely supported real coefficients. For the first, distances up to $10r$ cost $Cr^3 r^{-4}$. At distance $d>10r$, project successively in disjoint cubes of radius $\lfloor d/3\rfloor$ about the two sites. The tower property and (A) give $C d^{-4}$ (for nondyadic radii condition again from the preceding dyadic scale). For the second, split each layer $J_{s,x}$ into residue classes of centers modulo $4s+3$ on each axis. Given all spins outside the contributing $Q_{2s}(x)$ in one class, the kernels factor, each jump is centered and the conditional Hoeffding bound applies. Hölder and Cauchy–Schwarz over classes give a subgaussian scale $C s^{-1/2}\|b\|_2$ for the full layer. Sum the scales for $s=r,2r,\ldots$ by Hölder. The series telescopes uniformly by (A). This is the dyadic argument of [#14757, operator estimate §1](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/proof.md).

## 2. An estimate uniform over terminal radii and pins

Let $B$ be any finite set of centers. For each $x\in B$ choose a dyadic terminal radius $d_x$ in $[1,L]$, where $L$ is dyadic, and $|c_x|\le1$. Take $\rho$ equal to $\mu$ or to the critical Gibbs kernel in any finite domain $\Omega$ containing $Q_{100d_x}(x)$ for every $x\in B$. Put
$$
 X=m\sum_{x\in B}(D(x)+c_x f_{d_x,x}),\quad
 \ell=(1+\log_2 L)^{1+q},\qquad W_B=\sum_{x\in B} d_x^{-1}.
$$
Here $m\ge0$ and $mL\ell\le c$ for a sufficiently small absolute $c$. Then
$$
 \left|\log\rho(e^X)-\tfrac12m^2\mu\!\left[\left(\sum_{x\in B} D(x)\right)^2\right]\right|
 \le C\big(m^2\ell\, W_B+m^3\ell^3 |B|\big) \tag{2}
$$
in either of the following cases.

* **Conditional version.** All $c_x=-1$. The pins off $\Omega$ are arbitrary.
* **Bulk version.** $\rho=\mu$ and all $d_x=L$, with arbitrary $|c_x|\le1$.

The case $L=1$ follows directly from (1). In the conditional version centers with $d_x=1$ contribute zero. Deleting them from the variance costs at most $C m^2$ each by (1), so we may assume $d_x\ge2$.

The proof passes through a sequence of interpolations under a fixed base law $\rho$. Every use of exact conditional centering is in a cube contained in the unpinned domain. For any one of the tilted laws $\pi$ arising below, write its log weight relative to $\rho$ as $Z$ up to an additive constant. If $U$ is centered under the critical conditional kernel in a cube $Q$ and $Z-T$ is measurable off $Q$, then
$$
 \pi[U e^{-T}]=0. \tag{3}
$$
Indeed the unnormalized expectation reduces to $\rho[U e^{Z-T}]$. It is permissible to include extra summands in $T$.

## 3. The two interpolations at a scale

At dyadic $r=1,2,4,\ldots,L/2$ use $B_r=\{x\in B:d_x>r\}$. At the start of the step the linear part is
$$
 m\sum_{x\in B_r}(f_{r,x}+c_x f_{d_x,x}).
$$
The quadratic part is $m^2\sum_{x\in B_r} C_{r,x}$. Initially $C_{1,x}=0$. Below we construct $C_{r,x}$ as a centered spin-even function supported on $Q_{16r+1}(x)$ with norm $\le C\ell/r$.

In the first interpolation put $g_{t,y}=(1-t)f_{r,y}+t f_{2r,y}$, and define
$$
 U_{t,x}=J_{r,x}\sum_{y\in B_r\cap Q_{6r}(x)}g_{t,y},
 \qquad V_{t,x}=\int_0^t U_{v,x}\,dv .
$$
These functions are spin-even, supported in $Q_{9r}(x)$, with norm at most $C/r$. Use the log weight
$$
 Z_t=m\sum_{x\in B_r}(g_{t,x}+c_x f_{d_x,x})
       +m^2\sum_{x\in B_r}(C_{r,x}+V_{t,x}),\qquad 0\le t\le1. \tag{4}
$$
The added integral will cancel the leading derivative. Denote the tilted law by $\pi_t$.

**Local cost.** To apply (3) to $J_{r,x}$ take for $T$ the sum of the following terms of $Z_t$.

1. Include all $m g_{t,y}$ with $|x-y|_\infty\le6r$. Their total absolute size is at most $Cmr$.
2. Include $m c_y f_{d_y,y}$ if the outer neighbor boundary of $Q_{d_y}(y)$ meets $Q_{2r}(x)$. At fixed $d_y=d\ge2r$ there are at most $C d^2 r$ such centers, by counting lattice points in a thickened cube surface. There are at most $1+\log_2 L$ radii. The total cost over all radii is at most $Cmr\ell$.
3. Include every quadratic term whose supporting cube meets $Q_{2r}(x)$. These cost at most $C m^2 r^2\ell$.

The same bounds hold with changed constants for any deletion cube of radius at most $32r$, enlarging the first neighborhood accordingly. The second count still holds when $d$ is comparable with $r$. The total is $O(mr\ell)$, small by hypothesis.

Expand (3) through first order. The quadratic terms inside $T$ and the Taylor remainder together cost $O(m^2\ell^2)$ after multiplication by $\|J_{r,x}\|_\infty$. Write $A_y=\{x\in B_r:Q_{2r}(x)\text{ meets the outer boundary of }Q_{d_y}(y)\}$. Summing and differentiating (4) therefore gives
$$
 \frac{d}{dt}\log\rho(e^{Z_t})
 =-m^2\sum_{y\in B_r}c_y\,
 \pi_t\left[f_{d_y,y}\sum_{x\in A_y}J_{r,x}\right]
 +O(m^3\ell^2|B_r|). \tag{5}
$$

**The terminal shells.** A separate supremum bound on every product in (5) would lose a factor $d_y/r$. Instead let $d=d_y$ and $Y=\sum_{x\in A_y}J_{r,x}$. Tilt $\pi_t$ further by $bY$, $|b|\le1/d$. Deleting at $Q_{2r}(x)$ costs an additional $C |b|r$ because only $O(r^3)$ jumps can intersect that cube. The total deletion size is bounded by a constant. By (3) and $|1-e^{-T}|\le C|T|$ in this range,
$$
 \left|\frac{d}{db}\log\pi_t(e^{bY})\right|
 \le C |A_y|(m\ell+|b|)/r
 \le C d^2(m\ell+|b|).
$$
Integrate to $b=\pm1/d$ and use $\exp(|Y|/d)\le\exp(Y/d)+\exp(-Y/d)$. Jensen gives
$$
 \pi_t|Y|\le C(d+m\ell d^2).
$$
Thus (A) bounds the sum on the right of (5), including its prefactor, by $C m^2 W_B+C m^3\ell |B|$. This proves that the log normalizer changes by at most $C(m^2 W_B+m^3\ell^2|B|)$ in this first interpolation.

**Carry the centered correction forward.** At the end of this step denote the integral at time one by $V^{[r]}_x$. Extract the scalar $m^2\sum_{x\in B_r}\mu V^{[r]}_x$. For $d_x=2r$ the remaining linear term vanishes in the conditional version. In the bulk version such centers occur only in the last step, when we keep the final linear term for separate evaluation. Drop the remaining centered quadratic terms at all these terminating centers at cost at most
$$
 C m^2(\ell/r)\,|B_r\setminus B_{2r}|.
$$
For each continuing center replace
$$
 W_x=C_{r,x}+ V^{[r]}_x-\mu V^{[r]}_x
 \quad\text{by}\quad C_{2r,x}=P_{32r,x}W_x .
$$
Inductively, $C_{r,x}$ is the sum over earlier dyadic $s<r$ of $P_{16r,x}(V^{[s]}_x-\mu V^{[s]}_x)$ by the tower property. Each summand is bounded by $C(1+\log_2 L)^q/r$ by (E) applied to its **original** support $Q_{9s}(x)$ and its bound $C/s$. Thus the total is bounded by $C\ell/r$ with no iteration of mixing constants.

Interpolate the replacement linearly, keeping the linear part fixed. Each difference $W_x-P_{32r,x}W_x$ has critical conditional mean zero given the exterior of $Q_{32r}(x)$. All quadratic supports during this interpolation lie within radius $32r+1$ of their centers. The local cost bound above remains valid. By (3), each difference has tilted mean at most $C(\ell/r)(m r\ell)$ in absolute value. Including the prefactor $m^2$, this changes the log normalizer by at most $C m^3\ell^2 |B|$. This proves the induction step.

## 4. Scalar telescoping

By critical centering, $\mu[J_{r,x}g_{t,y}]=0$ for $|x-y|_\infty>6r$. Thus
$$
 \sum_{x\in B_r}\mu V^{[r]}_x
 =\tfrac12\left(\mu[(\sum_{B_r} f_{r,x})^2]
                -\mu[(\sum_{B_r} f_{2r,x})^2]\right). \tag{6}
$$
This follows by differentiating the variance of the sum of the $g_{t,x}$. Passing from $B_r$ to $B_{2r}$ in the second variance costs at most $C|B_r\setminus B_{2r}|/r$ by (1). Consequently the sum of the extracted scalars equals the variance term in (2) up to $O(m^2 W_B)$. The final log normalizer is zero in the conditional case. In the bulk case the remaining linear tilt is $m\sum_{B}(1+c_x) f_{L,x}$, whose log normalizer is between zero and $Cm^2|B|/L$ by (1).

Each step expresses the starting log normalizer as the extracted scalar plus the next log normalizer up to the two interpolation errors and the cost of dropping the terminating terms. Summing over the at most $\ell$ steps and counting each terminating center just once proves (2).
