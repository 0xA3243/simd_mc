# Prior-art gate: reflected discrete-barrier correction

Status: **open; targeted primary-source check only.** No novelty claim is cleared.

## Claim boundary

It is safe to describe reflection principle, Brownian-bridge crossing probabilities, continuous-price control variates, survival conditioning, barrier-conditioned QMC, COS, and recursive quadrature as established methods. The accessible 2013 author dissertation for Dingeç–Hörmann was read: Chapter 4 equations (4.14)–(4.15) give the per-interval conditional Brownian-bridge survival product for the continuous barrier control. Its implemented control uses a shifted barrier and early-stop handling (eq. (4.16), Figure 4.5). The exact estimator in [PRIOR_ART.md](PRIOR_ART.md), including the last-coarse-hit mixture, may be described only as the *candidate estimator under investigation*.

Do not claim that the reflection principle itself is new, that the candidate is equivalent to the Dingeç–Hörmann full-grid residual, or that `g*q` is the discrete-minus-continuous correction for multiple contractual dates. For fixed endpoints the required residual expectation is `g*(r-s)`, with `r=P(A|a,b)` and `s=1-q`; the hidden-date discrete survival event remains part of the crossing-conditioned estimator.

## Evidence needed to close

- The journal paper itself remains paywalled; the author dissertation is an accessible chapter-level reproduction, not verified line-by-line against the journal version. If a novelty claim is contemplated, obtain the journal version or an author manuscript and compare all barrier algorithms, citations, and any differences from Chapter 4.
- Follow the dissertation/paper citations and later citing work for bridge crossing-conditioned path simulation, reflected-terminal bridges, bridge extrema/first-passage conditioning, last-hit interval mixtures, and discretely monitored residual estimators. Search exact algorithm phrases and mathematical forms; abstracts alone cannot settle equivalence.
- Compare equations and conditional laws, not just names. In particular, verify whether any source samples a path conditional on continuous crossing, transforms it by first-hit reflection, integrates hidden crossing coins on the positive prefix, and uses a one-sign-change indicator to estimate the discrete-survival/continuous-hit event.
- The targeted search did not find an exact published match for either the reflected `g*q*W_prefix` estimator or the coarse last-coarse-hit mixture. This is not proof of absence. Retain the bounded language in [PRIOR_ART.md](PRIOR_ART.md): “not found in the targeted primary sources reviewed,” never “first,” “novel,” or “unpublished.”

## Empirical gate, independent of novelty

For a contribution/performance claim, establish unbiasedness against an independent reference and compare at fixed target confidence with the full-grid continuous control residual. Include multiple hidden contractual dates, the one-date limit, exact barrier equality semantics, nonnegative-weight numerical stability, cost, variance-times-cost, and Greek behavior. Include COS/quadrature and conditional-sampling QMC whenever their model assumptions match. A lower conditional second moment against a plain conditional-hit indicator does not prove dominance over the full-grid control estimator or computational efficiency.
