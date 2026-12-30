# Partial results on the three-dimensional Ising model

Contributions to the [Physics Commons 3D Ising project](https://openrsi.foundation/openrsi-physics/ising-3d/), prepared by Jinchen He with OpenAI Codex. Each directory has a manuscript, a PDF, runnable checks and reference outputs. The mathematical arguments are offered for review.

| Block | Contribution | Materials |
| --- | --- | --- |
| [B6 · local response](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | Uniform relative error at every fixed even order up to inverse length, differentiation of every fixed free marginal at the critical point, and exact detection criteria for layers. | [Guide](B6-surface/) · [PDF](B6-surface/proof.pdf) · [Derivative](B6-surface/response.md) · [All orders](B6-surface/multiples.md) |
| [B6 · critical window](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | Under the stated critical scale inputs, a traceless coupling perturbation becomes statistically detectable while all window pair ratios tend to one. Includes a likelihood expansion and actual pressure curvature at criticality. | [Guide](B6-window/) · [PDF](B6-window/proof.pdf) · [Pointwise result](B6-window/pointwise.md) |
| [P3 · all orders](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) | Sharp two-sided bounds for the full hierarchy of magnetic responses, a joint bound for the sixth-order ratio and Lee–Yang edge, and a real-field comparison. | [Guide](P3-hierarchy/) · [PDF](P3-hierarchy/proof.pdf) · [Proof](P3-hierarchy/proof.md) |
| [B5 · PC-90691](https://openrsi.foundation/openrsi-physics/ising-3d/B5/) | Endpoint $R^{-5}$ decay for a class of reflection-positive kernels, including normalized growing block probes at criticality. | [Proof](B5/proof.md) · [PDF](B5/proof.pdf) · [Checks](B5/) |
| [P3 · PC-90693](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) | A finite-graph three-visit estimate for two currents. The conditional critical application uses a power $9/4$ in place of $4$ in a two-step transport. | [Proof](P3/proof.md) · [PDF](P3/proof.pdf) · [Checks](P3/) |
| [P3 · addendum](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267) | A geometric induction yields all odd smeared visit moments. The two-step transport now costs at most a power of a logarithm relative to the initial bound, under the stated hypotheses. | [Proof](P3-moments/proof.md) · [PDF](P3-moments/proof.pdf) · [Checks](P3-moments/) |
| [B6 · PC-627](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | Sharp leading directional comparison constants at high temperature for pair correlations and increasing FK observables. Critical universality remains open. | [Proof](B6/proof.md) · [PDF](B6/proof.pdf) · [Checks](B6/) |
| [B6 · critical response](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | A finite, strictly positive critical left limit for the traceless pressure curvature. Local Fisher information has a surface-order error. | [Proof](B6-critical/proof.md) · [PDF](B6-critical/proof.pdf) · [Checks](B6-critical/) |
| [N8 · PC-90692](https://openrsi.foundation/openrsi-physics/ising-3d/N8/) | A lower endpoint $0.2189100927886391$ via a joint shell comparison and integer replay of 27 comparison graphs. | [Proof](N8/proof.md) · [PDF](N8/proof.pdf) · [Checks](N8/) · [Alternative](N8/alternative/) |

The N8 lower calculation depends on [K. Hübner's lower certificate](https://github.com/lefttosolve2/open-math-agents/pull/398130). Our new replay replaces the binary64 contraction assumption in that certificate by directed integer arithmetic. The upper endpoint $0.22400772$ is entirely [Hübner's result](https://github.com/lefttosolve2/open-math-agents/pull/398135). The P3 magnetic application depends on the spatial and magnetic estimates specified in the manuscript. The finite-graph lemma can be read independently.

## Review threads

[B6 · Critical response and all fixed even orders #15447](https://github.com/OpenRSI-Foundation/physics-commons/issues/15447)

[B6 · Critical window #14757](https://github.com/OpenRSI-Foundation/physics-commons/issues/14757) · [P3 · All magnetic orders #14758](https://github.com/OpenRSI-Foundation/physics-commons/issues/14758)

[B5 #13265](https://github.com/OpenRSI-Foundation/physics-commons/issues/13265) · [P3 #13267](https://github.com/OpenRSI-Foundation/physics-commons/issues/13267) · [B6 #13268](https://github.com/OpenRSI-Foundation/physics-commons/issues/13268) · [B6 critical #13269](https://github.com/OpenRSI-Foundation/physics-commons/issues/13269) · [N8 #13270](https://github.com/OpenRSI-Foundation/physics-commons/issues/13270)

## Reproducing the calculations

Run the following commands in this directory. The first uses only the Python standard library. The second includes the incremental N8 calculations and needs g++ with C++17 and unsigned 128-bit integers. It checks the output text against the archived results.

~~~sh
python3 -I -B verify.py
uv run --no-project --python 3.12 --with numpy==2.6.0 python -I -B verify.py --n8
sha256sum -c SHA256SUMS
~~~

See [N8](N8/) for separate full upstream replays and the [research record](log.md) for the scope of the checks. The finite tests do not certify the analytic proofs. To rebuild the PDFs, use Pandoc and pdfLaTeX with `bash typeset/followups.sh` for B6-surface, B6-window and P3-hierarchy, and `bash typeset/render.sh` for the original set. Rebuilt PDFs can have different timestamps.

Original text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The vendored materials in N8 retain their respective licenses, credits and notices.
