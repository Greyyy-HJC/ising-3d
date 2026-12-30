# Research and verification record

30 December 2026, UTC. The following work records overlap because separate parts were developed and checked in parallel. Their preliminary arguments and estimates may be superseded by those in the [manuscript](proof.pdf).

* [Time-stamped mathematical work notes](trace/events.jsonl) and the first drafts of the [interpolation](trace/interpolation-v1.md), [entropy](trace/entropy-v1.md) and [detection](trace/detection-v1.md) arguments describe the varying terminal radii, the auxiliary tilt, the cancellation in the entropy chain and the passage from a score test to affinity.
* [Critical spatial estimates](trace/bubble-log.md) record the source work, finite-current reductions, and an alternative to four-point analyticity using three collinear tests. The recursion described at the end of that record is in the final [strict powers chapter](improved.md).
* [Mixing estimates](trace/mixing-log.md) and [two snapshots](trace/snapshots/) include the correction of the admissible range of scale ratios. The final statements distinguish the preliminary result with logarithms and the strict gain.
* [One-arm and multi-point notes](trace/arm-log.md) cover the literature and the transfer to finite-range free pair estimates. The later [fixed-marginal proof](response.md) uses the strict powers to sum the derivatives of the conditional shell increments. Its surface projection bound identifies the actual derivative with the previously studied cutoff score.

## Replay

[Recorded commands and outputs](trace/checks.jsonl) give start and finish times, command arguments, exit status and output for all five checks. The root verifier compares the output with the named reference files.

| Program | Scope |
| --- | --- |
| [Window](check_window.py) | A free eleven-site path with rational weights, two interpolation scales, deletion, nonconstant stopping radii, half-variance terms and wrong-sign controls. All 64 neighbor patterns for the conditional affinity. |
| [Response](check_response.py) | All 256 observation masks and 6,561 atoms on a free eight-site cube. Comparison of the score with the edge-weight derivative, Fisher monotonicity and a rational check of the exponent recursion. |
| [Bubble](check_bubble.py) | Direct spin enumeration and independently summed currents on a six-site ladder. Includes repeated marks, deletion, coupling derivatives and two reflected pairs. |
| [Arm](check_arm.py) | Walsh identities, shell geometry and the gap construction. |
| [Recursion](check_optimal.py) | The preliminary logarithmic induction and the starting thresholds for a range of parameters. |

The public [pc-trace/1 log](trace/session.jsonl) and [manifest](trace/manifest.json) use the original notes and recorded checks above. [The formatter](trace/format_log.py) retains the note text, commands and outputs, orders them by their original times, and converts UTC timestamps to whole seconds. The two original JSONL files retain their original precision. The log is explicitly marked incomplete. Private context, raw conversations and interactions outside the recorded work are excluded. The separate source notes and draft artifacts accompany the log. The Physics Commons format check recognizes this as a work log. Acceptance of the evidence and mathematical assessment are up to the reviewers.
