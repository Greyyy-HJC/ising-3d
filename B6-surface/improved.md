# Strict powers from a strict two-point ratio

Use the critical isotropic model and the inputs of [initial.md](initial.md). Use the strict estimate (S1) from [the collinear-test proof](strict.md). In this chapter only, write $q$ for the improved pair exponent, so that for some $\eta>0$ and $C_g<\infty$,
$$
 \frac{g(R)}{g(r)}\le C_g(r/R)^q,\qquad q=1+\eta,\qquad 1\le r\le R. \tag{S}
$$
Here $g(r)=\mu(\sigma_0\sigma_{re_1})$. We derive the consequences of (S). A one-scale upper bound on $g(R)$ alone does not suffice for the mixing step.

Take any fixed $0<\delta<\eta$, for example $\delta=\eta/2$. With the notation of the interpolation lemma one has, for all $s\ge l\ge1$ and spin-even $V$ supported on $Q_l(x)$,
$$
 \|P_{s,x}V-\mu V\|_\infty\le C(l/s)^{1+\delta}\|V\|_\infty. \tag{E+}
$$
For $D(x)=\sum_i u_i\sigma_x(\sigma_{x+e_i}+\sigma_{x-e_i})/2$ with $\sum_i u_i=0$ and $|u|=1$,
$$
 \|P_{s,x}D(x)\|_\infty\le C s^{-2-\eta}\le C s^{-2-\delta},\qquad s\ge1. \tag{A+}
$$
Both bounds hold uniformly in the exterior assignment. Here $P_{s,x}$ uses the original critical Gibbs kernel, including when employed in a finite domain containing $Q_s(x)$ with arbitrary off-domain pins. The comparison mean is the unpinned critical mean. Constants can depend on the scale-estimate constants, $\eta$ and $\delta$, and are uniform in location, radii and direction.

## 1. A finite iteration for (E+)

The proof of [initial.md](initial.md) applies unchanged because (S) implies its weaker ratio assumption. Fix an integer $C_*\ge4$ at least its starting ratio. For the all-plus events $A$ on $Q_r$ and $B$ on $S_R$ define $D(r,R)=\mu(A\cap B)/(\mu(A)\mu(B))-1$ as in [optimal.md](optimal.md). At $X=R/r\ge C_*$ the initial estimate gives
$$
 0\le D(r,R)\le C_0 X^{-d_0},\qquad 0<d_0\le1/4 .
$$
Use the separator $S_{4u}$ of [optimal.md, §1](optimal.md) at any integer $u$ with both $u/r$ and $R/u$ at least $K$. The mean due to $A$ on this separator is at most $C D(r,u)\sqrt{g(u)}$ by the assignment comparison and projection of a spin onto its own radius-$u$ boundary. The outer pins give at most $C\sqrt{g(R)}\le C\sqrt{g(u)}(u/R)^{q/2}$ by (S). As before GHS bounds the joint mean by their sum. Fix $K\ge\max(C_*,16)$ large enough that $C_0K^{-d_0}\le1/2$ and $C(C_0K^{-d_0}+K^{-q/2})$ is below the fixed smallness threshold for the diameter-$8u$ patch in [initial.md, (3)](initial.md). The separator inequality gives
$$
 D(r,R)\le C_1\big[D(r,u)^2+(u/R)^q\big]. \tag{M7}
$$
The same $K,C_1$ work at every step.

If $D(r,R)\le C_j' X^{-d_j}$ for $X\ge C_*$, set
$$
 \theta_j=\frac{q}{q+2d_j},\quad
 u=\lceil r X^{\theta_j}\rceil,\quad
 d_{j+1}=2d_j\theta_j=q(1-\theta_j).
$$
For $X\ge X_j=\max\{C_*,K^{1/\theta_j},(2K)^{1/(1-\theta_j)}\}$ the inequalities $X^{\theta_j}\le u/r\le2X^{\theta_j}$ permit (M7). It yields the next bound with constant $C_1[(C_j')^2+2^q]$. To cover $C_*\le X<X_j$ increase this to at least $C_0 X_j^{d_{j+1}}$ by the initial estimate. Starting with $C_0'=C_0$, only finitely many steps are needed since
$$
 \frac1{d_j}=\frac2q+2^{-j}\left(\frac1{d_0}-\frac2q\right).
$$
Stop once $2^{-j}(1/d_0-2/q)\le 2/(1+\delta)-2/q$, so $2d_j\ge1+\delta$. This does not claim the endpoint $2d_j=q$.

At sufficiently large ratios the assignment comparison of [optimal.md, §1](optimal.md) gives ordinary relative mixing with exponent $d_j$. At the remaining bounded ratios above $C_*$ enlarge the constant using the initial estimate. The two-copy argument of [optimal.md, §3](optimal.md) squares this bound for spin-even interior tests. Indeed each wired common-sign correlation is $O(X^{-d_j})$ and the two crossings cost their product. The same two fixed buffers convert the sup norms to first moments at large ratios. Thus the even relative estimate has power $2d_j$ for $X\ge C_*$. Take $r=l$, $R=s+1$, and use $2\|V\|_\infty$ when $s+1<C_*l$. This proves (E+).

## 2. The two factors in (A+)

By (S) at $r=1$, the pair comparison and the plus-boundary estimate, $G(z)\le C(1+|z|_\infty)^{-q}$ and the plus mean at radius $R$ is at most $C R^{-q/2}$. In the transfer argument of [diagonal.md, §1](diagonal.md) use the initial mixing exponent $d_0$ and replace its $M$ by
$$
 M=R^{-q/2}(s/R)^{d_0/2}.
$$
Here $s$ denotes the patch radius enlarged to at least one. The squared reflected norm of the spin is now $O(R^{-q})$, while that of the centered patch stays $O((s/R)^{d_0})$. The transfer bounds of orders zero through three and the short-projection argument are linear in $M$, so the cost per patch at depth $u$ remains $C M u/R^2$. The patch normalizations in §3 use only the initial relative mixing estimate, with the same sufficiently small patch constant.

At dyadic depth $U\le2R$, summing at most $C R/U$ patches with $U\le u<2U$ costs at most
$$
 C(R/U) R^{-q/2}(U/R)^{d_0/2} U/R^2
 = C R^{-1-q/2}(U/R)^{d_0/2}.
$$
Since $d_0>0$, the folded difference system has crossing probability $O(R^{-1-q/2})$. The folded sum system costs $O(R^{-q/2})$ by the improved plus mean. Multiplication in [diagonal.md, (4)](diagonal.md) gives an $L^1$ projection bound $C R^{-1-q}$ for $E_1-E_2$. The final fixed-ratio buffer in that proof uses only initial mixing and preserves this power, giving the bound for every shell assignment. Translate, permute the axes and use $D=u_1(E_1-E_3)+u_2(E_2-E_3)$ with $R=s+1$ to obtain (A+). The same improvement applies to each fixed local probe of [diagonal.md, §4](diagonal.md), with constants depending on its support.

In both arguments the finite outer neighbor boundary determines the conditional kernel and every such boundary assignment has positive probability. This gives the stated uniformity over pins without requiring a mixing estimate in any perturbed measure.
