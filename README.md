# lex1dx

lex1dx is a fast 1-D k-means clustering library for scalar quantization, binning and histogram design. It partitions sorted values into k contiguous bins with low within-bin squared error.

The default tuned pipeline has an empirical target of 0.01% relative excess SSE (REE). Measured REE can exceed 0.01% even with the default settings.

It has a C++17 core, Python and R bindings to that core, and a Scala port:

- **C++**: the core library and a command-line tool (`lex1dx_dump`).
- **Python**: the `lex1dx` package for PyPI, which wraps the C++ core.
- **R**: the `lex1dx` package for CRAN, which compiles the same C++ core.
- **Scala**: a JVM port of the same algorithm with the same options, in `scala/`.

All four share one API: `cluster(x, k)` with optional `mode`, `sig`, `M`, `weights` and `solver`. Python, R and Scala bundle two example datasets. Python and R also have `histogram()` and `bin_table()`.

The method is described in the paper [LEX: Fast scalar quantization by grouping and local exchanges](https://doi.org/10.5281/zenodo.24543220) (Sriram, 2026).

Full API docs with examples are in [python/README.md](https://github.com/nsram/lex1dx/blob/main/python/README.md) (the PyPI page), [r/README.md](https://github.com/nsram/lex1dx/blob/main/r/README.md) and the R vignette, and [scala/README.md](https://github.com/nsram/lex1dx/blob/main/scala/README.md).

## Defaults

The default method is the tuned pipeline.

It sorts the data (and canonicalizes `-0` to `+0`).

Optional significant-digit grouping can be turned on with `sig`, an integer in 0..9. `sig = 0` (the default) keeps full precision, so only exact ties are merged. `mode = "sig5"` is an alias for `sig = 5`.

If grouping leaves fewer than k groups while the data have at least k distinct values, lex1dx adds one digit at a time, up to 15, and then falls back to the raw atoms. `Result.sig` reports the digit count actually used.

`mode = "exact"` skips Collapse and runs the chosen solver on all atoms.

Optional `weights` give each value a nonnegative weight. Unique values with their counts as weights give the same bins, SSE and centers as the expanded data.

Collapse uses a 0.75-quantile batch rule and finishes with a heap once at most 16384 merges remain.

The Collapse target is `M = max(4096, 32k)`.

The dynamic program on those M groups uses one of two solvers, chosen with `solver`:

- `"wilber"` (default) is a weighted wilber-interp DP, derived from Grønlund's kmeans1d (commit `585386d`) with a weighted interval-cost patch. It runs in roughly O(kN) time.
- `"ckmeans"` is the original LEX Fisher DP with divide and conquer, roughly O(kN log N). It follows the conventions of Ckmeans.1d.dp but is independent code.

Both dynamic programs are exact in exact arithmetic on the atoms supplied to them. In floating-point arithmetic, wide value ranges or highly unequal weights can affect the selected cuts and reported SSE. On some inputs Wilber's λ search can fail (an empty interval). The cause is collinear SSE*(k), e.g. regular grids or equally spaced values with equal counts, not ties. lex1dx then uses the Fisher / ckmeans solver. If that fallback's back-pointer table would exceed 2 GiB (possible in mode="exact" when D is large), lex1dx does not allocate the table and raises an error suggesting mode="tuned" or a smaller k. `Result.solver_used` is `"wilber"` or `"ckmeans"` and records which DP actually ran (when the DP is skipped, it mirrors the requested solver). Use the default. Use `"ckmeans"` as a cross-check, or when you want the classic Fisher DP. A CI test checks that both give the same partition on athletics20 at k = 5.

Refine is unchanged in role: it locally improves the cuts.

k larger than the number of atoms is clamped to that number.

## Numerical edge cases

Since 0.1.7, two guards are checked on every fit. When neither fires, the fit runs the 0.1.6 code path and `Result.guarded` is false.

- **Value guard.** After the M groups exist, lex1dx reads the raw first and last values of the first two and last two groups. That is six loads and a few divisions, with no extra pass over the data. The guard fires when an endpoint gap is more than 2^26 times the span of the remaining groups. With at least four groups, it also fires when the larger endpoint gap is more than 2^26 times the interior span. Under grouped precision (`sig > 0`), group bounds are first mapped to raw elements.
- **Weight guard.** It fires on weighted input that has a zero weight, or whose largest positive weight is at least 1e6 times the smallest.

`Result.guarded` is true when either guard fired. A true value does not mean the result differs from 0.1.6. `Result.solver_used` still names the 0.1.6 DP (`"wilber"` or `"ckmeans"`). `Result.candidate` tells which result was returned: 0 for the usual fit, 1 for the local-origin DP below, and 2 for Collapse to k followed by Refine.

When the value guard fires at full precision (`sig = 0`) and the DP runs, the usual result is Candidate 0. lex1dx then tries extra candidates:

- Candidate 1 is a Fisher-style DP whose interval costs come from a segment tree of Chan merges. Each node stores its raw left value, normalized weight, mean offset, and squared deviations, so costs never subtract large prefix sums. Weights are divided by the largest weight first. In `mode = "exact"` it is not refined. Otherwise Refine runs after it.
- Candidate 2 is Collapse to k followed by Refine. It is skipped in `mode = "exact"`.

All candidates are scored by a two-pass raw SSE. An extra candidate is returned only if its SSE is finite and lower by more than a relative 1e-12, so ties and rounding-level differences keep the incumbent: Candidate 0, or Candidate 1 if it has already won, in which case Candidate 2 is compared with Candidate 1. Candidate 1 is skipped, and nothing is thrown, if its back-pointer table would exceed the 2 GiB cap or if a positive weight divided by the largest weight scales to zero or a subnormal value. The 0.1.6 error on a Wilber-to-ckmeans fallback over 2 GiB is unchanged.

When the weight guard fires, the solver path is unchanged. Bin means and the reported SSE use positive weights only: a two-pass residual about a positive-weight origin. A positive weight that scales to zero or a subnormal value when divided by the bin's largest weight still adds its term, computed unscaled. Zero-weight rows stay in their bins, and a bin whose total weight is 0 reports SSE 0. When only the weight guard fires, the cuts are the 0.1.6 cuts.

Examples covered by the tests, with the expected cuts and SSE from exact rational enumeration of all partitions:

- `mode = "exact"`: `[0, 1, 4, 1e10]` with k = 3 now gives SSE 0.5, not 4.5, with either solver. `[0, 1, 4, 1e9]` with k = 3 gives 0.5 with Wilber, not 4.5. `[0, 1e10, 1e10+1, 1e10+4, 1e10+4.5, 1e10+9]` with k = 4 gives 5/8, not 26/3. `[0] + 1e12 + [4, 15, 16, 22, 23, 36]` with k = 3 gives 632/3, not 273.25 (Wilber) or 230 (ckmeans). `[0, 1, 3, 1e14]` with weights `[1e4, 1e-4, 1e-4, 1e4]` and k = 3 gives the cut with SSE about 1e-4 with Wilber, not 2e-4. Full precision already returned these cuts with the default Wilber solver. With `solver = "ckmeans"` at full precision, the 1e12 example now gives 632/3 instead of 230.
- Weight guard: `[0, 5e7, 5e7+1]` with weights `[0, 1, 1]` and k = 1 reports SSE 0.5, not 0. `[0, 1e8, 1e8+1, 2e8, 2e8+1]` with weights `[0, 1, 1, 1, 1]` and k = 2 reports 1.0, not 0.5. With weights `[1e-24, 1, 1]` on `[0, 5e7, 5e7+1]`, k = 1 reports 0.5000000025, not 0. The cuts did not change.
- Scaled weights: `[-1e10, 7, 15, 18]` with weights `[1, 1e160, 1e-200, 1]` and k = 3 in `mode = "exact"` with ckmeans keeps the cut `0, 1, 2, 4` and now reports SSE 9e-200, not 0. Exact Wilber and full precision still return the 0.1.6 cut `0, 1, 3, 4`, now reported as 6.4e-199. `[-1e14, 12, 15, 16, 19]` with weights `[2, 1, 3, 3, 1]` and k = 3 has a tie at SSE 12 between `0, 1, 2, 5` and `0, 1, 4, 5`; full precision keeps the 0.1.6 cut `0, 1, 4, 5`, also when the weight on 12 is one ulp below 1 (then `0, 1, 4, 5` is the unique optimum). `[-1e10, 7, 15, 22]` with weights `[1, 1e100, 7e-224, 1]` and k = 3: 7e-224 / 1e100 is the smallest subnormal. The two-pass SSE of the bin `[7, 15]` is 4.48e-222 and of `[15, 22]` is 3.43e-222. Full precision and exact mode with ckmeans keep the 0.1.6 cut `0, 1, 2, 4` and report 3.43e-222 (0.1.6 reported 0). Wilber still returns the 0.1.6 cut `0, 1, 3, 4`, now reported as 4.48e-222.

Not covered in 0.1.7, and still not covered here:

- Interior gaps in `mode = "exact"`, such as `[0, 1, 4, 1e10, 1e10+2]` with k = 3. Exact returns 6.5 (Wilber) or 26/3 (ckmeans). The optimum is 2.5. Detecting this interior-gap case would require an additional trigger, which is outside 0.1.7; default full precision already reaches the optimal 2.5.
- A second candidate under grouped precision (`sig > 0`). The value guard is still checked and `guarded` is reported, and the weight guard still changes the reported SSE.

On this branch, which keeps the 0.2.0 range checks, an input with k >= 2 whose `n * span^2` or `W * span^2` overflows binary64 throws `std::overflow_error`. The throw is the same at every thread count. Two examples: `[0, 1e154, 4e154]` with k = 2, and `[0, 1, 4]` with weights `[1e308, 1, 1]` and k = 2. (0.1.7 itself reported SSE `inf` for the first, and in exact mode with Wilber returned bounds `0, 1, 3` and SSE 4.5 for the second.)

## Build and use (C++)

From the repository root, with CMake 3.21+ and a C++17 compiler:

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

Link the `lex1dx` library and include `<lex1dx/lex1dx.hpp>`:

```cpp
#include <lex1dx/lex1dx.hpp>
lex1dx::Result r = lex1dx::cluster(values, 64);                 // tuned, default M
lex1dx::Options o;
o.sig = 5;
lex1dx::Result s = lex1dx::cluster(values, 64, o);              // 5-significant-digit grouping
o.mode = lex1dx::Mode::Exact;
o.solver = lex1dx::Solver::Ckmeans;
lex1dx::Result e = lex1dx::cluster(values, 64, o);
```

`Result` holds `bounds`, `sizes`, `centers`, `upper`, `sse`, `D`, `Dprime`, and `assign(x)`.

The `lex1dx_dump` tool prints bounds, centers, and SSE for a little-endian float64 file:

```
./build/lex1dx_dump tuned data.f64 64
```

## Build and use (Scala)

Scala 3.3 and sbt 1.10, from the `scala/` directory:

```
sbt test
```

```scala
import lex1dx.{Lex, Options, Mode, Solver, Datasets}
val x = Datasets.load("athletics20")
val r = Lex.cluster(x, 4)
val s = Lex.cluster(x, 4, Options(sig = 5))
val e = Lex.cluster(x, 4, Options(mode = Mode.Exact, solver = Solver.Ckmeans))
```

## Build and use (Python)

From the `python/` directory, with a C++17 compiler and CMake 3.21+:

```
pip install .
pip install pytest
pytest
```

```python
import numpy as np
import lex1dx
x = lex1dx.datasets.load("athletics20")
r = lex1dx.cluster(x, 4)                          # tuned, default M
s = lex1dx.cluster(x, 4, sig=5)                   # group to 5 significant digits
e = lex1dx.cluster(x, 4, mode="exact", solver="ckmeans")
w = lex1dx.cluster(vals, 4, weights=counts)
```

`mode="sig5"` is an alias for `sig=5`. `sig` is an integer in 0..9. 0 is full precision.
`M=None` (the default) uses `default_M(k) = max(4096, 32 * k)`.
`solver` is `"wilber"` (default) or `"ckmeans"`.

## Build and use (R)

From the `r/` directory, with a C++17 compiler. `configure` copies the C++ core into `src/`. Run `sh tools/sync_core.sh` before `R CMD build` as well:

```
sh tools/sync_core.sh
R CMD build .
R CMD check --no-manual --no-vignettes lex1dx_0.1.5.tar.gz
```

```r
library(lex1dx)
x <- load_dataset("athletics20")
r <- cluster(x, 4L)                               # tuned, default M
s <- cluster(x, 4L, sig = 5L)                     # group to 5 significant digits
e <- cluster(x, 4L, mode = "exact", solver = "ckmeans")
w <- cluster(vals, 4L, weights = counts)
```

`mode = "sig5"` is an alias for `sig = 5`. `sig` is an integer in 0..9. 0 is full precision.
`M = NULL` (the default) uses `default_M(k) = max(4096, 32 * k)`.
`solver` is `"wilber"` (default) or `"ckmeans"`.

## Parallel run-time settings

This branch adds a multithreaded path, controlled by environment variables. The C++ `Options` struct, and the Python, R and Scala bindings, have no threads argument.

The four switches that turn the path on are:

- `LEX1DX_PAR_THREADS`: worker count. A positive integer. The default is 1. A missing, non-numeric, or non-positive value is read as 1.
- `LEX1DX_PAR_SORT`: a non-zero integer turns on the parallel sort (Boost.Sort when those headers were found at build time, otherwise `std::sort`). The default is off (unset or 0).
- `LEX1DX_PAR_COLLAPSE`: a non-zero integer turns on the parallel Tuned Collapse. The default is off.
- `LEX1DX_PAR_MISC`: a non-zero integer turns on the parallel prelude, Atoms build and bin summaries. The default is off.

`LEX1DX_PAR_THREADS` alone does not run any phase in parallel. Set the three phase switches as well.

The variables are read once, on the first `cluster()` call in the process. Later changes to the environment have no effect.

The other variables in `cpp/src/par.hpp` are tuning knobs. `LEX1DX_PAR_AUTO`, `LEX1DX_PAR_MAXTHREADS`, `LEX1DX_PAR_MINCHUNK` and `LEX1DX_PAR_SERIALBELOW` select a size-based thread rule, which overrides `LEX1DX_PAR_THREADS` when auto mode is on. `LEX1DX_PAR_MINPAR` is the smallest region that is split across threads (default 32,768). `LEX1DX_REFINE_ACTIVE` turns exact active-set skipping in Refine on or off (default on). The public results stay the same when these knobs change.

In the shell, set the variables in the environment of the program:

```
LEX1DX_PAR_THREADS=8 LEX1DX_PAR_SORT=1 LEX1DX_PAR_COLLAPSE=1 LEX1DX_PAR_MISC=1 ./my_program
```

In Python, set them before `import lex1dx`, or at least before the first `cluster()` call:

```python
import os
os.environ["LEX1DX_PAR_THREADS"] = "8"
os.environ["LEX1DX_PAR_SORT"] = "1"
os.environ["LEX1DX_PAR_COLLAPSE"] = "1"
os.environ["LEX1DX_PAR_MISC"] = "1"
import lex1dx
```

In R, set them before `library(lex1dx)`, or at least before the first `cluster()` call:

```r
Sys.setenv(
  LEX1DX_PAR_THREADS = "8",
  LEX1DX_PAR_SORT = "1",
  LEX1DX_PAR_COLLAPSE = "1",
  LEX1DX_PAR_MISC = "1"
)
library(lex1dx)
```

A manually triggered GitHub Action builds the serial-versus-parallel stress programs and runs them with Boost.Sort installed. Once `.github/workflows/stress.yml` is on main, open Actions, choose "Stress (manual)", click Run workflow, paste a commit SHA such as `b5ae34f` into `ref`, and leave Boost on. The workflow is at https://github.com/nsram/lex1dx/actions/workflows/stress.yml.

## Histogram

`histogram()` in Python and R draws the fitted bins as a horizontal table, one row per bin, from the lowest bin at the top.

Each row shows the bin's range, a bar proportional to its count (or weight), and `[n, pct%, mean]`. The header gives r² and MSE for the k-bin model.

```python
r = lex1dx.cluster(x, 5)
lex1dx.histogram(r, x, title="athletics20")       # draw only; no file
lex1dx.histogram(r, x, file="lex1dx_histogram.png", title="athletics20")
rows = lex1dx.bin_table(r, x)                     # (lo, hi, n, pct, mean) per bin
```

Python needs matplotlib for `histogram()` (`pip install lex1dx[plot]`). R uses base graphics. `theme = "light"` gives grey bars on white. The default blue theme follows the 2024 Scala audio figures. `bin_table()` returns the same rows as data (a data frame in R).

athletics20, k = 5, Python:

![athletics20, k=5 (Python)](docs/img/histogram_athletics20_k5.png)

athletics20, k = 5, R:

![athletics20, k=5 (R)](docs/img/histogram_athletics20_k5_r.png)

Lognormal sample, n = 10000, k = 32, Python:

![Lognormal, n=10000, k=32 (Python)](docs/img/histogram_lognormal_k32.png)

## Results (v7 Mac pack)

On the v7 scaling pack, a post-sort comparison against Grønlund wilber-interp on the raw points gave speedups up to 156× (sig5) and 37× (tuned), with REE at most 0.0056% on all 270/270 cells.

Those times exclude the sort, because both methods need the same sorted input.

Those figures come from the `bot_v7_scaling_mac_pack` Mac run (270 cells, all ok).

## Example data

Two men's 100 m timing samples are bundled for tests and examples:
`athletics20` (20 times) and `worldathletics-mens-100m-2379` (2,379 times).

Source: World Athletics 100m all-time lists, retrieved January 2024.

Only the time column is kept. Athlete names and other fields are not included.

Sample Data Attribution: The sample 100m timing datasets (top 20 performances and 2379 all time bests) contain historical athletic performance records compiled from publicly available statistics published by World Athletics (https://worldathletics.org/). These datasets are provided strictly as static benchmark/example inputs for testing and demonstrating the algorithms in this package. This project is not affiliated with, endorsed by, or sponsored by World Athletics.

The precision examples use synthetic lognormal data generated in code with a fixed seed. See the Python and R READMEs.

Worked outputs are in `examples/cluster_athletics.py`, `r/inst/examples/cluster_athletics.R`,
and `docs/examples_output.md` / `docs/examples_output_r.md`.

## Citation

If you use lex1dx, please cite the paper:

- Sriram, N. (2026). LEX: Fast scalar quantization by grouping and local exchanges. Preprint, Zenodo. https://doi.org/10.5281/zenodo.24543220

Software and data:

- lex1dx (all versions): https://doi.org/10.5281/zenodo.24544281
- lex1dx v0.1.4: https://doi.org/10.5281/zenodo.24607940
- lex1dx v0.1.3: https://doi.org/10.5281/zenodo.24572680
- lex1dx-paper v1.0.0 (scripts, data, figures and tables for the paper): https://doi.org/10.5281/zenodo.24544241

The earlier [lex1d](https://github.com/nsram/lex1d) package uses different defaults and algorithms to prioritize agreement with the exact reference.

## Attribution

lex1dx is MIT licensed (see `LICENSE`).

The wilber DP is derived from kmeans1d by Allan Grønlund, commit `585386d4678000691706acdb954911be8fea1c5c`, also MIT. See `NOTICE` and `third_party/kmeans1d/`.

The `ckmeans` solver is our own implementation of the Fisher (1958) dynamic program in the form described by Wang and Song (2011) for Ckmeans.1d.dp. No Ckmeans.1d.dp code is included.

- Fisher, W. D. (1958). On grouping for maximum homogeneity. *Journal of the American Statistical Association*, 53(284), 789–798.
- Wang, H. and Song, M. (2011). Ckmeans.1d.dp: Optimal k-means clustering in one dimension by dynamic programming. *The R Journal*, 3(2), 29–33.
