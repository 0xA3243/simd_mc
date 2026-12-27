# Barrier research acceptance ledger

Scope: The active user goal is a significant, evidence-backed computational-finance contribution. A working toy or a positive preliminary benchmark alone does not complete it.

- [ ] G1: Closest primary-source methods examined; precise contribution and novelty uncertainty documented.
  EVIDENCE: pending
- [x] G2: Target contract, reflected estimator, coupling, and numerical assumptions independently verified.
  EVIDENCE: THEORY_REVIEW.md independently derives the reflected prefix weight, exact two-date moments and coarse last-hit mixture. Scope is scalar constant-volatility GBM, deterministic monitoring and terminal-only payoff; code_gate.md records finite-range limitations. No novelty or full-grid variance dominance follows from this gate.
- [x] G3: Executable reference passes deterministic, distributional, boundary, and statistical tests.
  EVIDENCE: core.hpp/test_core.cpp and code_gate.md; root strict -Werror build passed 611137 checks before additional seed-separation tests. Known-answer Philox, two-date quadrature, continuous-price density integration and paired six-SE tests passed. Later extensions require their own gates and independent review.
- [ ] G4: Repeated experiments compare strong methods at equal targets/accuracy and preserve raw results and costs.
  EVIDENCE: results/pilot_20261016_01 has all 270 pilot rows, 90 pooled summaries, commands/seeds and interpretation. Shifted-control, deterministic/QMC and confirmatory comparisons remain outstanding; exploratory variance-cost ratios alone do not close this gate.
- [ ] G5: Strongest candidate evaluated beyond a trivial one-dimensional GBM price case, including risk/portfolio or richer models and relevant acceleration.
  EVIDENCE: pending
- [ ] G6: Independent review reproduces deciding results and resolves correctness/inference issues.
  EVIDENCE: pending
- [ ] G7: Runnable artifact and paper-style report state results, limitations, negative findings, and reproducibility.
  EVIDENCE: pending
- [ ] G8: Significant advancement is supported against relevant prior methods; otherwise goal remains active with the next evidence-based experiment.
  EVIDENCE: pending
