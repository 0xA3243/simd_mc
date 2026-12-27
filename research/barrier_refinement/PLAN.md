# Barrier refinement research plan and recovery ledger

User delegates research and implementation choices; use cheaper agents for routine setup and mechanical work. No publication or external messages are authorized. Preserve existing source changes. All new research artifacts live in this persistent directory, not exclusively in /tmp.

## Current state, 2026-10-16

The previous `/tmp/simd_mc-barrier-research` worktree disappeared during an environment transition. Git research branch still points to base 74a35e9, so it contains no recoverable research commits. The previous temporary files, environment results, and agent conclusions cannot be treated as current verified evidence. Earlier notes remain at `out/analysis/gpu_literature_notes.md`. No prior benchmark result is carried forward.

The previous turn made progress: it derived a constructive reflected-bridge sampler, checked primary literature, and established a working Windows smoke command. This turn must make that derivation persistent and executable and revalidate the environment.

## Ownership

- Root: PLAN.md, GATES.md, DESIGN.md, experiment specification and integration.
- Environment agent: environment/ only, including its gate/report.
- Literature agent: PRIOR_ART.md and prior_art_gate.md only.
- Mathematical reviewer: THEORY_REVIEW.md only.
- Implementation agent, when assigned: core.hpp, test_core.cpp, probe.cpp, CMakeLists.txt and code_gate.md only. No production-file edits.
- No nested agent spawning; no unapproved external communication; no destructive git operations. Current sandbox forbids escalation, so report restricted capabilities and choose available authorized alternatives.

## Phase 1: executable falsification

1. Recheck Windows CPU tools and GPU capabilities. Prefer configured Windows GCC; if unavailable in this permission context, document and use installed Linux tools for the standalone probe.
2. Independently verify reflection/conditioning derivation in DESIGN.md and examine nearest primary prior art.
3. Implement exact-transition GBM discrete baseline, terminal-conditioned bridge baseline, full-grid continuous-price control residual, reflected crossing-conditioned residual, and Rao-Blackwellized reflected residual.
4. Deterministic tests: standard Philox known-answer; open uniforms; bridge means/covariance; exact supplied-normal skeletons; equality and zero-volatility rules; reflection weighting fixtures; one/two-monitor conditional expectations; continuous analytic reference versus numerical quadrature.
5. Fixed-budget independent-replicate comparisons: mean agreement, variance, actual random draws/steps, elapsed time, variance times cost. Log raw results, seed, compiler/precision/hardware; keep pilot tuning separate.

## Later phases

Choose extension only after comparing actual evidence: coarse-interval decomposition/selection, conditioned sign-pattern smoothing for Greeks, correlated multi-asset barriers, or GPU persistent/refinement kernels. Scalar GBM results need deterministic/PDE/COS context; beating a weak MC baseline does not establish field-level significance.

## Status

- 2026-10-16: Inspected live filesystem, git refs, and agent registry. Temporary checkout absent; only root agent live. Persistent research ledger created. Goal remains active.
- 2026-10-16: Rebuilt five strict-FP64 methods and independent tests; mathematical review passed within declared scope. Fixed 18-case pilot persisted, showing strong far-barrier but mixed near-barrier efficiency versus unshifted full-grid control. Author dissertation exposed a stronger shifted-barrier comparator; that and coarse last-hit family are being implemented separately. No significant-advancement claim yet.
