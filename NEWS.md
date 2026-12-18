# ppmWass 0.0.3

- Added a publication-diagnostic Sinkhorn path that executes exactly the
  requested epsilon and iteration count once, with no retry or exact fallback,
  and records plan residuals, raw failures, orientation, and solver provenance.
- Kept constant-ground-cost distances mathematically exact while preserving
  any raw approximate-solver failure as a separate diagnostic observation.
- Made supplementary aggregation retain intentional inactive-setting `NA`
  groups and require complete replicate coverage for Sinkhorn retrieval
  summaries.
- Added full-library, tie-aware first-pass Top-1 and MRR baselines to the
  end-to-end reranking benchmark and its serial/parallel equivalence audit.

# ppmWass 0.0.2

- Changed the default ppm-Wasserstein backend to exact unregularized optimal
  transport through `transport::transport()`.
- Made exact-backend requests fail closed instead of silently substituting a
  finite-iteration approximate solver or Hellinger distance.
- Made matrix symmetry handling solver-aware: exact ppm-Wasserstein is safely
  mirrored, whereas explicitly requested Sinkhorn and Greenkhorn calculations
  are evaluated in both query/library orientations.
- Added publication stress tests for exact symmetry, square-versus-rectangular
  agreement, and finite-iteration Sinkhorn direction dependence.
