# The likelihood on a growing cube

The boundary estimate also gives the actual likelihood, including when the two measures are nearly disjoint. Write $\Lambda=Q_n$, $I=Q_{n-1}$, $\Gamma=Q_n\setminus I$, $X=m\sum_{x\in I}D(x)$ and use subscripts for marginals. If $w_n\to0$, then
$$
 \left\|\frac{d\nu_\Lambda}{d\mu_\Lambda}
  -\exp\{X-\kappa m^2|\Lambda|/2\}\right\|_{L^1(\mu_\Lambda)}
 \longrightarrow 0 . \tag{14}
$$
The same argument works with $w_n=mn$ once the sharpened estimates below are used. Here $X$ is observable in $\Lambda$. No boundary field or auxiliary random variable enters the statistic.

**Entropy of the outer layer.** Use (9) on $Q_N$ with $A=\Gamma$, $N=\lceil Tn\rceil$ for a large fixed $T$. For every exterior assignment, the reference kernel on $\Gamma$ has density relative to $\mu_\Gamma$ at most $1+C T^{-\delta}$ by the *relative* form of (M), equation (1) in the initial mixing proof, applied to each atom. By convexity in the first argument of relative entropy and then splitting the log density,
$$
 H(\nu_\Gamma\mid\mu_\Gamma)
 \le \mathcal D_\Gamma+C T^{-\delta}
 \le C(w_N^2+w_N^3+T^{-\delta}).
$$
Send $n$ to infinity and then $T$ to infinity. This gives $o(1)$, uniformly in the states. The same proof yields a power saving when $m\le C_*n^{-1-\varepsilon}$, using the choice of $N$ after (12).

**Cancellation in the interior.** Given $\Gamma$, the conditional laws on $I$ are precisely the Gibbs kernels there. The chain rule and the tiling estimate before (10) imply
$$
 H(\nu_\Lambda\mid\mu_\Lambda)\le o(1)+(2n)^3\mathcal H .
$$
Let $\widetilde\mu_\Lambda=e^X\mu_\Lambda/\mu(e^X)$. In the bulk case of (2) take $B=I$, $c_x=0$ and $L$ comparable with $n$. The same covariance summation as in (10) gives
$$
 \log\mu(e^X)=\tfrac12\kappa m^2|I|+O(w_n^2+w_n^3).
$$
Consequently
$$
 \begin{aligned}
 H(\nu_\Lambda\mid\widetilde\mu_\Lambda)
 &\le o(1)+|I|\mathcal H+O(m^2 n^2)-|I|m\,\nu D(0)+\log\mu(e^X)\\
 &\le o(1)+O(w_n^2+w_n^3)
 \end{aligned}
$$
by the entropy identity and (7) with $d=L$. Pinsker and the replacement of $|I|$ by $|\Lambda|$ in the log normalizer prove (14). In particular no error proportional to the full volume times a pressure *derivative* remainder has to tend to zero. This shortens the annular argument of [#14757, (14)–(19)](https://github.com/Greyyy-HJC/ising-3d/blob/f054294eb8ce3ae060891533cb0664f3861a4d3d/B6-window/experiment.md).
