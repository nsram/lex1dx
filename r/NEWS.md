# lex1dx 0.1.7

- Two numerical guards (an extreme endpoint gap; a zero weight or positive weights spanning a
  factor of 1e6 or more). When neither fires, the 0.1.6 path runs unchanged.
- The result has new fields `guarded` and `candidate`.
- When the value guard fires at full precision, a local-origin DP (and, outside `mode = "exact"`,
  Collapse to k) is tried after the usual fit and kept only if its SSE is lower than the
  incumbent's by more than a relative 1e-12.
- When the weight guard fires, reported means and SSE use positive weights only. A positive
  weight that scales to zero or a subnormal value when divided by the largest weight still adds
  its term.

# lex1dx 0.1.6

- Faster batch Collapse and significant-digit grouping in the shared C++ core, with fewer allocations.
- The documentation describes 0.01% relative excess SSE as an empirical target for the default pipeline.

# lex1dx 0.1.5

* Serial bug-fix release (same C++ core as the Python package). Refine no
  longer undoes a unique exact-DP optimum on mixed-scale inputs in
  full-precision Exact mode; tie moves are re-checked in bin-local
  coordinates.
* Reported means and SSE are computed from the raw observations with a
  bin-local origin, so mixed-scale and overflow cases no longer return 0
  or NaN.
* Sig5 grouping at a vanishing decimal quantum always advances and groups
  by exact equality.

# lex1dx 0.1.4

* When the default Wilber solver's λ search fails (an empty interval, typically
  on collinear SSE*(k), for example a regular grid or `cluster(c(0,1,2,3), 3)`),
  lex1dx falls back to the Fisher / Ckmeans DP instead of throwing. If that
  fallback's back-pointer table would exceed 2 GiB, the table is not allocated
  and a clear error is raised. The result now includes `solver_used`, which is
  `"wilber"` or `"ckmeans"` and records which DP ran (when the DP is skipped,
  it mirrors the requested solver).
* The R `tolerance` argument is now checked to lie in (0, 1), matching the C++
  core (it previously accepted `tolerance >= 0` and then failed in C++).
* The maintainer ORCID is recorded in DESCRIPTION. Example output headers that
  still said "from lex1dx 0.1.1" now say 0.1.4.
