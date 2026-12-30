# Scientific record for the P3 magnetization inequalities

All times are UTC. This is a record of source inspection, mathematical tests and proof revisions.

## 2026-12-30 05:16 UTC — Initial survey

* Checked the [P3 problem and current table](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) with `curl -LsS https://openrsi.foundation/openrsi-physics/ising-3d/P3/` and text extraction. Eight results were listed, including the [three-visit note and high-moment extension](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267). The latter gives a logarithmic loss in transporting a local four-point estimate.
* Searched public issues in OpenRSI-Foundation/physics-commons for `"PC-90693" in:title`. Inspected [#4747](https://github.com/OpenRSI-Foundation/physics-commons/issues/4747), [#4769](https://github.com/OpenRSI-Foundation/physics-commons/issues/4769), [#5929](https://github.com/OpenRSI-Foundation/physics-commons/issues/5929), [#8203](https://github.com/OpenRSI-Foundation/physics-commons/issues/8203) and [#8961](https://github.com/OpenRSI-Foundation/physics-commons/issues/8961).
* Read the matched-zero Fourier tests and the periodization in Sections 2–5 of [Huai-Ming Yu's pinned manuscript](https://github.com/hmyuuu/OP/blob/0369789e6ded2e019d67f27a2b67faeba236d041/problems/Ising3D-Track1-chi6-leeyang/proof.md) using `curl -LsS` on the raw file. Those tests prove the sharp sixth-order response and normalized edge inequalities. A follow-up target is the whole equation of state at its matched field scale, together with its Taylor coefficients.

## 2026-12-30 05:17 UTC — Candidate resolvent

Replace the sixth-order polynomial by $1/(y^2+x^2)-c/y^2+d/y^4$, with $T=\tanh x$, $c=3T/(2x)-(1-T^2)/2$ and $d=3(T/x-1+T^2)/2$. These choices match the single-spin response and the derivative with respect to scale. Search terms used for a prior comparison included “ferromagnetic Ising magnetization lower bound tanh normalized fourth cumulant susceptibility” and “Newman Ising class entire functions inequality moment cumulant bound tanh magnetization sharp cumulants Lee Yang”. The basic Lee–Yang zero representation and moment consequences predate the present tests, see [Newman, Inequalities for Ising Models and Field Theories Which Obey the Lee–Yang Theorem](https://fig.if.usp.br/~marchett/rg/inequalities-ising-models-field-theories-which-obey-lee-yang-theorem_newman.pdf).

## 2026-12-30 05:18 UTC — Initial sign calculations

* The basic Fourier kernel is a convolution of two copies of $K(u)=\tfrac12\operatorname{sech}^2u$ apart from a positive prefactor. The multiplier of the proposed resolvent averages the translated kernel over $[-x,x]$ and subtracts the two matched derivatives. In the variable $v=\tanh u$ the resulting integrand has a single sign change. Symmetric convolution with the second copy of $K$ increases the relative weight given to large $|v|$.
* Periodizing the resolvent gives a cotangent expression. A useful alternative is to pair the terms indexed by $k$ and $-k$ before summing. The resulting real Laplace integral has the strictly totally positive kernel $\sinh(tz)$ and a signed factor with at most two changes of sign.

## 2026-12-30 05:19 UTC — All orders

For $t_n=[z^{2n+1}]\tan z$, consider $y^{-2n-2}+(n-1)t_n y^{-2}-3n t_n y^{-4}$. The same matched-zero calculation gives a double zero of the periodized remainder at the midpoint. A determinant of three hyperbolic sines, with two coalescing rows, gives the sign. A remaining check is positivity of the Fourier multiplier's inverse transform. A Cauchy estimate applied only on the imaginary axis is insufficient for a circular contour. The prospective replacement is to split the high derivative equally between both convolution factors and bound normalized derivatives of $K$ algebraically.

## 2026-12-30 05:20 UTC — Upper series and quantitative tests

* Symmetric Eulerian polynomials in $p=(1+\tanh u)/2$ give $|K^{(n)}|\le(n+1)!K$, using real negative roots and the arithmetic–geometric mean. The factorial estimate suffices from $n=5$ onward; the orders $2,3,4$ can use explicit derivatives. For the lower test, $W_0''\ge-(4/5)W_0$ follows from the distribution of $\tanh u$ under the two convolution factors.
* A second family, $y^{-2}-y^{-2n-2}/t_n$, is adapted to the edge. Its periodized remainder uses one sign change, rather than two. The upper hierarchy would give $AB^2\le\pi^4/36$ by setting $n=2$.
* A mixed lower test subtracts $n/48$ times the normalized sixth-order test from the normalized order $2n+2$ test. The two sign changes persist. Varying the scale can convert the linear remainder into an exponential lower bound on normalized high cumulants.

## 2026-12-30 05:20 UTC — Thermodynamic inputs and revisions

* Checked the statements of [Jiang–Newman, Theorems 1 and 2](https://arxiv.org/pdf/2210.03602) with `curl -fsSL https://arxiv.org/pdf/2210.03602 | pdftotext - - | grep -A22 -E '^Theorem [12][ .]'`. They give decreasing first zeros, a positive limiting edge in the subcritical phase and convergence of real-field derivatives.
* Revision to the derivative estimate. The general factorial comparison gives the required upper bound from $n=7$, not $n=5$. For $n=5,6$ the derivative polynomials have simple bounds in the Bernstein basis. The normalized order-two derivative estimate uses a one-crossing convolution; the order-four upper estimate uses $K^{(4)}\le16K$.
* The remainder can be written directly as $2\int_0^\infty H(v)\sinh((\pi-y)v)\,dv/v$ for $0<y<\pi$. This makes periodization unnecessary for the power tests. Their values and derivatives at the midpoint follow from a geometric series and integration by parts.

## 2026-12-30 05:22–05:23 UTC — Manuscript assembly

* Wrote Sections 1–3 of `proof.md` on the exact test, sign-change argument and convolution estimates, then Sections 4–6 on extraction, the separate real-field comparison and the subcritical limit. The real resolvent uses a single covariance inequality on the Fourier side and the same distribution of $\tanh^2 z$ on the remainder side.
* Repeated literature searches for “Ising tanh lower bound fourth cumulant magnetization normalized ferromagnet equation of state sharp Lee-Yang”, “Lee-Yang entire functions optimal lower bounds higher cumulants ratio susceptibility” and “Ising sharp higher magnetic nonlinear susceptibilities tangent Bernoulli”. They located numerical investigations and classical zero representations. No identical pair of sharp coefficient bounds was identified in those searches. This does not establish priority.
* Test design. Check the derivative polynomials and coefficient budgets exactly. Enumerate all labeled four-site graphs with rational edge weights in three states, using zero-field cumulants from direct spin sums and the leading Lee–Yang zero from a quadratic in the cosine. Enclose the real-field magnetization at three positive multiples of the matched scale by rational exponential bounds.

## 2026-12-30 05:24–05:25 UTC — Exact finite verification

* Ran `python3 -I -B check.py`. All 729 assignments of edge weights $\exp(2K)\in\{1,2,5\}$ on the complete four-site graph passed, comprising 66 distinct magnetization profiles. The script checks both bounds through derivative order 26, the mixed tests and exponential consequence, and the uniform-field inequality at $h/a=1/4,1,3$ using rational enclosures. A separate recurrence checks the derivative estimates and midpoint conditions.
* An exploratory exact scan of the same profiles tested log-convexity of $Q_n$ through $n=11$ and $Q_n^2\ge Q_2^n$ through $n=12$. No counterexample was found. These stronger statements are **not** proved or used. An additional check of complete graphs with equal $\exp(2K)=5,10,20,100,1000$ found no failures to order 33. The explicit negative control, replacing $Q_1^n$ by $Q_1^{n+1}$ in the lower bound, failed for all 728 coupled assignments.
* Added the fixed-positive-coupling statement to Section 6 using [Yu's parity-class argument, Section 6](https://github.com/hmyuuu/OP/blob/0369789e6ded2e019d67f27a2b67faeba236d041/problems/Ising3D-Track1-chi6-leeyang/proof.md). This statement alone gives no uniformity at criticality.
* Ran `python3 -I -B check.py > checks.txt` followed by `python3 -I -B -OO check.py | diff -u checks.txt -`. The optimized output was identical.

## 2026-12-30 05:33–05:37 UTC — Independent checks and connection to #13267

Reviewed the determinant sign, upper and lower convolution estimates, the mixed-test constants and the cotangent identities. The saturation comparison also gives strictness at positive coupling by conditioning on one site. Added the uniform-in-order consequence of a critical sixth-ratio gap and the conditional application of the earlier three-visit work. Checked the current accepted-result table, [P3 block](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) and earlier referenced records. The hierarchy is an extension of Yu's scalar tests. No priority claim is based on search results.

The [command record](trace/checks.jsonl) contains time-stamped commands, outputs and exit codes. These public work notes document mathematical development and calculations. They are a selective record and omit private conversation, unrelated data and credentials. No full session export is included.
