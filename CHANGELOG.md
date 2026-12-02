# Changelog

Dates are the GitHub tag dates, in America/New_York.

## 0.2.0 — unreleased

Multithreaded release. Every output field (bounds, centers, upper boundaries, SSE and counters) is the same bit pattern at every thread count, and on all tested inputs it equals the 0.1.5 serial result. All 0.1.5 fixes are included.

- New internal parallel layer (`cpp/src/par.hpp`): a thread pool, thread-local profiling hooks, and switches read from the environment (`LEX1DX_PAR_THREADS`, `LEX1DX_PAR_SORT`, `LEX1DX_PAR_COLLAPSE`, `LEX1DX_PAR_MISC`, `LEX1DX_PAR_AUTO` and related). With none set, the library runs serially as in 0.1.5.
- Parallel phases: sort (Boost.Sort when available), prelude, Atoms build, Sig5 grouping, Tuned Collapse (costs, exact radix-select threshold, chunked merge pass) and the bin summaries. Each bin's mean and SSE are computed by one thread with the 0.1.5 bin-local arithmetic and combined in bin order. The exact DP, Refine and the heap finish of Collapse stay serial.
- Sig5 grouping splits the sorted array at positions found by search and verifies every chunk start against the serial scan; if any check fails the call falls back to the serial scan.
- Refine skips bins whose neighbors cannot have changed (exact active-set skipping); the move trace is identical to the full sweep.
- Worker threads adopt the calling thread's floating-point environment at the start of each parallel region.
- The pool constructor releases its workers if starting a worker fails, and profiling state is thread-local, so concurrent `cluster()` calls do not mix counters.
- `cluster()` throws `std::overflow_error` when the range of the data (or, for weighted input, the total weight times the largest magnitude or squared range) is too large for binary64 sums, instead of returning infinite or NaN sums. The check is skipped when all values are equal or `k == 1`.
- New tests: `test_pool_ex`, `test_prof_isolation`, `test_weighted_guard`, `test_pool_ctor_fail` (Linux only) run under ctest; the long serial-versus-parallel programs in `cpp/stress` are built with `-DLEX1DX_BUILD_STRESS=ON`, and `cpp/stress/run_sanitizers.sh` runs the tests under ASan+UBSan or TSan.
- This branch also contains the 0.1.6 and 0.1.7 serial changes (merged from main at v0.1.7; entries below). Version strings in the packages stay at 0.1.5 until the 0.2.0 release step. The 0.1.5 identity statement above was measured before this merge. The guards of 0.1.7 run after the parallel steps on the reduced groups and on serially computed weight statistics, and the parallel code was not changed for them.
- `cluster()` still throws `std::overflow_error` when the data range (or range times total weight) overflows binary64 sums. This runs before the 0.1.7 guards, so a 0.1.7 stress input of that kind (`[0, 1, 4]` with weights `[1e308, 1, 1]`, k = 2) throws here instead of returning the 0.1.6 cut. `test_guarded` pin 12 expects the throw.

## 0.1.7 — Guarded numerical edge cases

Serial release based on 0.1.6 (`3b0b7df`). No parallel code.

- Two guards are checked on every fit. The value guard reads the raw endpoints of the first two and last two Collapse groups (six loads, no data pass). It fires when an endpoint gap exceeds 2^26 times the span of the rest, or, with at least four groups, the interior span. The weight guard fires on a zero weight, or on positive weights spanning a factor of at least 1e6. When neither fires, the 0.1.6 path runs unchanged.
- `Result.guarded` (a guard fired) and `Result.candidate` (0 = usual fit, 1 = local-origin DP, 2 = Collapse to k then Refine) are new in C++, Python, R, and Scala. `solver_used` keeps its 0.1.6 meaning.
- Value guard at full precision (`sig = 0`): the 0.1.6 result is Candidate 0. Candidate 1 is a new local-origin DP (a segment tree of Chan merges with normalized weights, O(k d log d)). Candidate 2, outside `mode = "exact"`, is Collapse to k followed by Refine. An extra candidate replaces the incumbent (Candidate 0, or Candidate 1 if it has already won) only if its two-pass raw SSE is finite and lower by more than a relative 1e-12. Candidate 1 is skipped, not thrown, if its table would exceed 2 GiB or if a positive weight divided by the largest weight scales to zero or a subnormal value.
- Weight guard: the solver path is unchanged. Reported means and SSE use positive weights only, with a two-pass residual about a positive-weight origin; a positive weight that scales to zero or a subnormal value still adds its term, computed unscaled. When only the weight guard fires, cuts are unchanged.
- In `mode = "exact"`, `[0, 1, 4, 1e10]` (k = 3), the six-point `[0, A, A+1, A+4, A+4.5, A+9]` at A = 1e10 (k = 4), `[0] + 1e12 + [4, 15, 16, 22, 23, 36]` (k = 3), and weighted `[0, 1, 3, 1e14]` (k = 3, Wilber) now return the optimum. The reported SSE of `[0, 5e7, 5e7+1]` with weights `[0, 1, 1]` (k = 1) is now 0.5, not 0.
- New stress pins in C++ (`cpp/tests/test_guarded.cpp`), Python, R, and Scala. Expected cuts and SSE come from exact rational enumeration. Regressions pinned with scaled weights (k = 3): `[-1e10, 7, 15, 18]`, weights `[1, 1e160, 1e-200, 1]`, exact ckmeans keeps `0, 1, 2, 4` and reports 9e-200 (0.1.6: 0); `[-1e14, 12, 15, 16, 19]`, weights `[2, 1, 3, 3, 1]` (a tie at SSE 12), full precision keeps the 0.1.6 cut `0, 1, 4, 5`, also with the weight on 12 one ulp below 1; `[-1e10, 7, 15, 22]`, weights `[1, 1e100, 7e-224, 1]` (7e-224 / 1e100 is subnormal), full precision and exact ckmeans keep `0, 1, 2, 4` and report 3.43e-222 (0.1.6: 0), with the bin SSEs 4.48e-222 for `[7, 15]` and 3.43e-222 for `[15, 22]` pinned. Tiny SSE checks are relative only.
- Not covered: interior gaps in `mode = "exact"`, binary64 square overflow (`[0, 1e154, 4e154]`), a second candidate under grouped precision, and a solver change on the weight guard alone. See the README section "Numerical edge cases".

## 0.1.6 — Performance update

This performance update is based on tag v0.1.5, commit `5ce6ecc`.

- C++ and Scala compute each active bin's weight and mean once per batch Collapse pass and reuse them for adjacent merge costs. The finishing heap sizes its keys and entries to the number of active edges.
- Batch Collapse uses exponent buckets to select the same 75th-percentile rank among finite, nonnegative costs. Other costs use the previous selection method. Scala also reuses primitive scratch arrays across passes.
- C++ transfers ownership of the sorted values and weights to the atoms on ungrouped fits. Scala shares read-only atom boundaries and copies them only before refinement needs to write to them.
- C++ and Scala use the first and last sorted values to scale final bin summaries. Both retain the existing summation order.
- Significant-digit grouping does less work per value. C++ omits unused moment arrays on fits and computes the same inward bound with a binary64 shortcut. Scala reuses the decimal quantum within each decade and skips repeated key calculations for duplicate values.
- Collapse targets, merge order, and precision settings use the 0.1.5 policy. In 12 Linux verification cases, both implementations matched all 1,075 interior cuts, with bit-for-bit agreement on bin centers and SSE.
- Documentation and package metadata describe 0.01% relative excess SSE as an empirical target. The solver documentation notes the effect of floating-point cancellation on wide-range inputs and highly unequal weights.

## 0.1.5 — 2026-11-28

Serial bug-fix release. No parallel code.

- Refine no longer undoes a unique exact-DP optimum on mixed-scale inputs such as `[1, 10, 11, 1e9]` with `k=3` in full-precision Exact mode. Ambiguous tie moves are re-evaluated in bin-local coordinates, and Refine is skipped when Exact already solved on the raw atoms.
- Reported bin means and SSE are computed from the raw observations with a bin-local origin and overflow-safe scaling. Cases such as `[1, 2, 1e18]`, `[DBL_MAX, DBL_MAX]`, and heavy weights no longer collapse to 0 or NaN.
- Sig5 grouping at a vanishing decimal quantum (including `Double.MIN_VALUE`) always consumes the first observation and groups by exact equality. The C++ reference and fast groupers, and the Scala port, share that rule.
- `assign(NaN)` is rejected in C++, Python, and Scala. Scala `defaultM` multiplies in `Long` and caps at `Int.MaxValue` when `32 * k` overflows; this is documented.
- C++/Scala agreement tests now include heap-only and batch Collapse fixtures (`M < D`), equal-cost plateaus, weighted duplicates, Sig5 precision escalation, and a forced Wilber fallback. Cuts and metadata are compared separately from floating summaries.
- The PyPI project page documents the release history (0.1.0–0.1.5) and links Changelog in `[project.urls]`. `CHANGELOG.md` is included in the sdist.

Finding 4 (Sig5 `long double` vs `double` accumulation on near-ties) is unchanged.

## 0.1.4 — 2026-11-27

DOI: https://doi.org/10.5281/zenodo.24607940

When the default Wilber solver's λ search fails (an empty interval, typically on collinear SSE*(k), for example a regular grid or `cluster([0, 1, 2, 3], 3)`), lex1dx falls back to the Fisher / Ckmeans DP instead of throwing. If that fallback's back-pointer table would exceed 2 GiB, the table is not allocated and a clear error is raised. The result now includes `solver_used` (`"wilber"` or `"ckmeans"`), which records which DP ran (when the DP is skipped, it mirrors the requested solver).

The R `tolerance` argument is now checked to lie in (0, 1), matching the C++ core. The maintainer ORCID is recorded. Example output headers that still said "from lex1dx 0.1.1" now say 0.1.4. The main README now uses absolute URL links.

## 0.1.3 — 2026-11-26

DOI: https://doi.org/10.5281/zenodo.24572680

Search keywords and k-means descriptions; no code changes.

## 0.1.2 — 2026-11-26

DOI: https://doi.org/10.5281/zenodo.24571810

`histogram()` in Python no longer writes a file by default; R and Python now match.

## 0.1.1 — 2026-11-26

DOI: https://doi.org/10.5281/zenodo.24571093

First release on PyPI (`pip install lex1dx`; add `[plot]` for histograms).

- `histogram()`: bin chart in the style of the original audio output (blue background, one yellow bar per bin, with n, percent and mean per row; r² and MSE in the header). `theme="light"` for print.
- `bin_table()`: per-bin lo, hi, n, percent and mean, in Python and R.
- Sample histogram PNGs in `docs/img` and the R vignette.
- README rewritten: C++ core with Python and R bindings and a Scala port, solver options, weights, histogram usage, citation.
- R histogram draws bars with `rect()`, so it works on any PNG device and locale (fixes macOS R CMD check).
- Builds on older toolchains: removed `std::to_chars(double)`; marked overriding methods in `kmeans.h`.
- Scala agreement test tolerates 1-ulp differences and CRLF dumps from Windows.
- Wheels for Python 3.10–3.13 on Linux (manylinux_2_28), macOS 10.15+ (Intel and Apple Silicon) and Windows, published by trusted publishing.
- Cites Sriram, N. (2026). LEX: Fast scalar quantization by grouping and local exchanges. https://doi.org/10.5281/zenodo.24543220
- Author name N. Sriram in R and PyPI metadata.

## 0.1.0 — 2026-11-25

DOI: https://doi.org/10.5281/zenodo.24544282

First public release of lex1dx, a fast least-squares scalar quantizer (1D k-means) using grouping and local exchanges.

- C++ core with Python and R bindings, plus the table-free exact reference solver used for benchmarking.
- Full-precision and precision-grouped (sig5) modes; precision-grouped mode keeps peak memory near 0.1 GiB on ~8M values at k = 512.
- Tests for C++, Python and R; CI on all three.
- Fixes the Python `Result` dataclass field order that broke import in the previous commit.

Companion paper and replication package: https://github.com/nsram/lex1dx-paper
