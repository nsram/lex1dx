"""0.1.7 guarded numerical edge cases. Expected bounds and SSE are the optimum from exact
rational (Fraction) enumeration of all partitions of the binary64 inputs."""
import numpy as np
import pytest

import lex1dx

EXACT = [dict(mode="exact", solver="wilber"), dict(mode="exact", solver="ckmeans")]
FULL = [dict(mode="tuned", sig=0, solver="wilber"), dict(mode="tuned", sig=0, solver="ckmeans")]
E10, E12, E16 = 1e10, 1e12, 1e16

# (name, x, weights, k, option sets, bounds, sse, guarded)
PINS = [
    ("1e20", [0, 1, 11, 1e20], None, 3, EXACT + FULL, [0, 2, 3, 4], 0.5, True),
    ("1e10", [0, 1, 4, 1e10], None, 3, EXACT + FULL, [0, 2, 3, 4], 0.5, True),
    ("1e9", [0, 1, 4, 1e9], None, 3, EXACT + FULL, [0, 2, 3, 4], 0.5, True),
    ("six-point", [0, E10, E10 + 1, E10 + 4, E10 + 4.5, E10 + 9], None, 4, EXACT + FULL,
     [0, 1, 3, 5, 6], 0.625, True),
    ("two-sided", [-1e10, 0, 1, 4, 1e10], None, 4, EXACT + FULL, [0, 1, 3, 4, 5], 0.5, True),
    ("eight-point", [0, 15, 19, 22, 23, 30, 43, 1e10], None, 3, FULL, [0, 5, 7, 8], 435.3, True),
    ("e12", [0] + [E12 + t for t in (4, 15, 16, 22, 23, 36)], None, 3, EXACT + FULL,
     [0, 1, 4, 7], 632 / 3, True),
    ("w1e14", [0, 1, 3, 1e14], [1e4, 1e-4, 1e-4, 1e4], 3, EXACT + FULL, [0, 2, 3, 4],
     9.999999900000001e-05, True),
    ("zero k=1", [0, 5e7, 5e7 + 1], [0, 1, 1], 1, EXACT + FULL, [0, 3], 0.5, True),
    ("zero k=2", [0, 1e8, 1e8 + 1, 2e8, 2e8 + 1], [0, 1, 1, 1, 1], 2, EXACT + FULL,
     [0, 3, 5], 1.0, True),
    ("tiny k=1", [0, 5e7, 5e7 + 1], [1e-24, 1, 1], 1, EXACT + FULL, [0, 3],
     0.5000000025000001, True),
    ("tiny k=2", [0, 5e7, 5e7 + 1], [1e-24, 1, 1], 2, EXACT + FULL, [0, 2, 3],
     2.4999999999999996e-09, True),
    ("1e16", [E16, E16 + 2, E16 + 4, E16 + 8], None, 2, EXACT + FULL, [0, 3, 4], 8.0, False),
    ("012", [0, 1, 2], None, 2, [EXACT[1]] + FULL, [0, 2, 3], 0.5, False),
]


@pytest.mark.parametrize("name,x,w,k,opts,bounds,sse,guarded", PINS, ids=[p[0] for p in PINS])
def test_guarded_pins(name, x, w, k, opts, bounds, sse, guarded):
    for o in opts:
        r = lex1dx.cluster(np.array(x, dtype=float), k,
                           weights=None if w is None else np.array(w, dtype=float), **o)
        assert list(r.bounds) == bounds, (name, o)
        assert r.sse == pytest.approx(sse, rel=1e-12, abs=0), (name, o)
        assert r.guarded is guarded, (name, o)
        assert r.solver_used in ("wilber", "ckmeans")


def test_regression_underflowing_weight():
    x = np.array([-1e10, 7, 15, 18.0])
    w = np.array([1, 1e160, 1e-200, 1])
    r = lex1dx.cluster(x, 3, mode="exact", solver="ckmeans", weights=w)
    assert r.candidate == 0 and r.guarded
    assert list(r.bounds) == [0, 1, 2, 4]
    assert r.sse != 0 and r.sse == pytest.approx(8.999999999999999e-200, rel=1e-12, abs=0)


def test_regression_subnormal_scaled_weight():
    # 7e-224 / 1e100 is the smallest subnormal. Rational: b=0,1,2,4 3.43e-222, b=0,1,3,4 4.48e-222.
    x = np.array([-1e10, 7, 15, 22.0])
    w = np.array([1, 1e100, 7e-224, 1])
    # scorer, no DP: k=1 on one bin (weight guard fires, SSE from the stable two-pass residual)
    for xb, wb, sse in (([7, 15.0], [1e100, 7e-224], 4.48e-222), ([15, 22.0], [7e-224, 1], 3.43e-222)):
        r = lex1dx.cluster(np.array(xb), 1, weights=np.array(wb))
        assert r.guarded and r.sse == pytest.approx(sse, rel=1e-12, abs=0)
    for o in (dict(solver="ckmeans"), dict(mode="exact", solver="ckmeans")):
        r = lex1dx.cluster(x, 3, weights=w, **o)
        assert r.guarded and r.candidate == 0, o
        assert list(r.bounds) == [0, 1, 2, 4], o
        assert r.sse == pytest.approx(3.43e-222, rel=1e-12, abs=0), o
    for o in (dict(solver="wilber"), dict(mode="exact", solver="wilber")):
        r = lex1dx.cluster(x, 3, weights=w, **o)
        assert r.candidate == 0 and list(r.bounds) == [0, 1, 3, 4], o
        assert r.sse == pytest.approx(4.48e-222, rel=1e-12, abs=0), o


def test_tiny_sse_tolerance_is_relative():
    # with abs=0 a wrong tiny SSE cannot pass on an absolute tolerance
    assert 3.162020133383978e-222 != pytest.approx(3.43e-222, rel=1e-12, abs=0)
    assert 0.0 != pytest.approx(8.999999999999999e-200, rel=1e-12, abs=0)
    assert 3.43e-222 == pytest.approx(3.43e-222, rel=1e-12, abs=0)


def test_regression_equal_sse_tie():
    x = np.array([-1e14, 12, 15, 16, 19.0])
    for w, sse in ([2, 1, 3, 3, 1], 12.0), ([2, np.nextafter(1.0, 0.0), 3, 3, 1], 11.999999999999998):
        for solver in ("wilber", "ckmeans"):
            r = lex1dx.cluster(x, 3, solver=solver, weights=np.array(w, dtype=float))
            assert r.candidate == 0
            assert list(r.bounds) == [0, 1, 4, 5]
            assert r.sse == pytest.approx(sse, rel=1e-12, abs=0)


def test_candidate_reporting():
    x = np.array([0, E10, E10 + 1, E10 + 4, E10 + 4.5, E10 + 9])
    assert lex1dx.cluster(x, 4, mode="exact").candidate == 1   # exact_local replaced 26/3
    assert lex1dx.cluster(x, 4).candidate == 0                 # full precision already 5/8
    r = lex1dx.cluster(np.array([0, 5e7, 5e7 + 1]), 1, weights=np.array([0.0, 1, 1]))
    assert r.guarded and r.candidate == 0                      # weight guard: SSE only


def test_unguarded_default():
    x = np.sin(np.arange(2000) * 0.37) * 100
    for o in [dict(), dict(mode="exact"), dict(sig=5)]:
        r = lex1dx.cluster(x, 16, **o)
        assert r.guarded is False and r.candidate == 0
