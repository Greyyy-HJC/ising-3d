# Partial results on the three-dimensional Ising model

Five contributions to the [Physics Commons 3D Ising project](https://openrsi.foundation/openrsi-physics/ising-3d/), prepared by Jinchen He with OpenAI Codex. Each directory has a manuscript, a PDF, runnable checks and reference outputs. The mathematical arguments are offered for review.

| Block | Contribution | Materials |
| --- | --- | --- |
| [B5 · PC-90691](https://openrsi.foundation/openrsi-physics/ising-3d/B5/) | Endpoint $R^{-5}$ decay for a class of reflection-positive kernels, including normalized growing block probes at criticality. | [Proof](B5/proof.md) · [PDF](B5/proof.pdf) · [Checks](B5/) |
| [P3 · PC-90693](https://openrsi.foundation/openrsi-physics/ising-3d/P3/) | A finite-graph three-visit estimate for two currents. The conditional critical application uses a power $9/4$ in place of $4$ in a two-step transport. | [Proof](P3/proof.md) · [PDF](P3/proof.pdf) · [Checks](P3/) |
| [B6 · PC-627](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | Sharp leading directional comparison constants at high temperature for pair correlations and increasing FK observables. Critical universality remains open. | [Proof](B6/proof.md) · [PDF](B6/proof.pdf) · [Checks](B6/) |
| [B6 · critical response](https://openrsi.foundation/openrsi-physics/ising-3d/B6/) | A finite, strictly positive critical left limit for the traceless pressure curvature. Local Fisher information has a surface-order error. | [Proof](B6-critical/proof.md) · [PDF](B6-critical/proof.pdf) · [Checks](B6-critical/) |
| [N8 · PC-90692](https://openrsi.foundation/openrsi-physics/ising-3d/N8/) | A conditional lower endpoint $0.2189100917004669$ using a positive shell correction and a 252-site cylinder. The alternative calculation avoids the newer floating-point assumptions. | [Proof](N8/proof.md) · [PDF](N8/proof.pdf) · [Checks](N8/) · [Alternative](N8/alternative/) |

The N8 lower calculation depends on [K. Hübner's lower certificate](https://github.com/lefttosolve2/open-math-agents/pull/398130), including the binary64 premises of its Appendix D. The upper endpoint $0.22400772$ is entirely [Hübner's result](https://github.com/lefttosolve2/open-math-agents/pull/398135). The P3 magnetic application depends on the spatial and magnetic estimates specified in the manuscript. The finite-graph lemma can be read independently.

## Reproducing the calculations

Run the following commands in this directory. The first uses only the Python standard library. The second includes the incremental N8 calculations and needs g++ with C++17 and unsigned 128-bit integers. It checks the output text against the archived results.

~~~sh
python3 -I -B verify.py
uv run --no-project --python 3.12 --with numpy==2.6.0 python -I -B verify.py --n8
sha256sum -c SHA256SUMS
~~~

See [N8](N8/) for separate full upstream replays and the [research record](log.md) for the scope of the checks. The finite tests do not certify the analytic proofs. To rebuild the PDFs, use Pandoc and pdfLaTeX with `bash typeset/render.sh`. Rebuilt PDFs can have different timestamps.

Original text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The vendored materials in N8 retain their respective licenses, credits and notices.
