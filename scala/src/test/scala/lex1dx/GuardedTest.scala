package lex1dx

/** 0.1.7 guarded pins; expected bounds and SSE from exact rational enumeration of all
  * partitions of the binary64 inputs (same pins as cpp/tests/test_guarded.cpp).
  */
class GuardedTest extends munit.FunSuite:
  private val exactW = Options(mode = Mode.Exact, solver = Solver.Wilber)
  private val exactC = Options(mode = Mode.Exact, solver = Solver.Ckmeans)
  private val fullW = Options(mode = Mode.Tuned, sig = 0, solver = Solver.Wilber)
  private val fullC = Options(mode = Mode.Tuned, sig = 0, solver = Solver.Ckmeans)
  private val all4 = List(exactW, exactC, fullW, fullC)

  private def pin(x: Array[Double], w: Array[Double], k: Int, opts: List[Options],
                  bounds: List[Int], sse: Double, guarded: Boolean, candidate: Int = -1): Unit =
    for o <- opts do
      val r = if w == null then Lex.cluster(x, k, o) else Lex.cluster(x, k, w, o)
      assertEquals(r.bounds.toList, bounds, clue(o))
      assert(math.abs(r.sse - sse) <= 1e-12 * math.abs(sse), clue((o, r.sse, sse)))
      assertEquals(r.guarded, guarded, clue(o))
      if candidate >= 0 then assertEquals(r.candidate, candidate, clue(o))
      assert(r.solverUsed == "wilber" || r.solverUsed == "ckmeans")

  private def iota(n: Int): Array[Int] = Array.tabulate(n + 1)(identity)

  test("pins 1-3: 1e20, 1e10, 1e9 at k=3"):
    pin(Array(0.0, 1, 11, 1e20), null, 3, all4, List(0, 2, 3, 4), 0.5, true, 0)
    pin(Array(0.0, 1, 4, 1e10), null, 3, List(exactW, exactC), List(0, 2, 3, 4), 0.5, true, 1)
    pin(Array(0.0, 1, 4, 1e10), null, 3, List(fullW, fullC), List(0, 2, 3, 4), 0.5, true, 0)
    pin(Array(0.0, 1, 4, 1e9), null, 3, all4, List(0, 2, 3, 4), 0.5, true)

  test("pin 4: six-point, A=1e10, k=4: 5/8"):
    val A = 1e10
    pin(Array(0.0, A, A + 1, A + 4, A + 4.5, A + 9), null, 4, all4, List(0, 1, 3, 5, 6), 0.625, true)

  test("pins 5-7: two-sided, eight-point, e12"):
    pin(Array(-1e10, 0, 1, 4, 1e10), null, 4, all4, List(0, 1, 3, 4, 5), 0.5, true, 0)
    pin(Array(0.0, 15, 19, 22, 23, 30, 43, 1e10), null, 3, List(fullW, fullC), List(0, 5, 7, 8), 435.3, true, 0)
    val e12 = Array(0.0) ++ Array(4.0, 15, 16, 22, 23, 36).map(_ + 1e12)
    pin(e12, null, 3, List(fullW), List(0, 1, 4, 7), 632.0 / 3.0, true, 0)
    pin(e12, null, 3, List(exactW, exactC, fullC), List(0, 1, 4, 7), 632.0 / 3.0, true, 1)

  test("pin 8: w1e14, both guards"):
    pin(Array(0.0, 1, 3, 1e14), Array(1e4, 1e-4, 1e-4, 1e4), 3, all4, List(0, 2, 3, 4),
      9.999999900000001e-05, true)

  test("pins 9-11: zero and tiny weights, weight guard only"):
    assert(!Guarded.valueGuardFires(Array(0.0, 5e7, 5e7 + 1), iota(3), null))
    pin(Array(0.0, 5e7, 5e7 + 1), Array(0.0, 1, 1), 1, all4, List(0, 3), 0.5, true, 0)
    pin(Array(0.0, 1e8, 1e8 + 1, 2e8, 2e8 + 1), Array(0.0, 1, 1, 1, 1), 2, all4, List(0, 3, 5), 1.0, true, 0)
    pin(Array(0.0, 5e7, 5e7 + 1), Array(1e-24, 1, 1), 1, all4, List(0, 3), 0.5000000025000001, true, 0)
    pin(Array(0.0, 5e7, 5e7 + 1), Array(1e-24, 1, 1), 2, all4, List(0, 2, 3), 2.4999999999999996e-09, true, 0)

  test("pin 12 deferred: exactLocal alone on [0,1,4] w=[1e308,1,1]"):
    val b = Guarded.exactLocal(Array(0.0, 1, 4), Array(1e308, 1, 1), 1e308, iota(3), 2)
    assertEquals(b.toList, List(0, 2, 3))

  test("pins 13-14: no guard"):
    val x = Array(0.0, 2, 4, 8).map(_ + 1e16)
    pin(x, null, 2, all4, List(0, 3, 4), 8.0, false, 0)
    assertEquals(Guarded.exactLocal(x, null, 1.0, iota(4), 2).toList, List(0, 3, 4))
    assertEquals(Guarded.valueGuardRatio(Array(0.0, 1, 2), iota(3), null), 1.0)
    pin(Array(0.0, 1, 2), null, 2, List(exactC, fullW, fullC), List(0, 2, 3), 0.5, false, 0)

  test("regression A: underflowing scaled weight, exact ckmeans keeps the 0.1.6 optimum"):
    val x = Array(-1e10, 7.0, 15.0, 18.0)
    val w = Array(1.0, 1e160, 1e-200, 1.0)
    pin(x, w, 3, List(exactC), List(0, 1, 2, 4), 8.999999999999999e-200, true, 0)
    assert(Lex.cluster(x, 3, w, exactC).sse != 0.0)
    val s13 = Guarded.stableSse(x, w, Array(0, 1, 3, 4))
    assert(math.abs(s13 - 6.4e-199) <= 1e-12 * 6.4e-199, clue(s13))
    pin(x, w, 3, List(exactW, fullW, fullC), List(0, 1, 3, 4), 6.4e-199, true, 0)
    val st = Guarded.WeightStats()
    st.record(1e160); st.record(1e-200)
    assert(!Guarded.weightsNormalize(true, st))
    assert(Guarded.weightsNormalize(false, st))

  test("regression B: equal-SSE tie and a 1-ulp weight keep Candidate 0"):
    val x = Array(-1e14, 12.0, 15.0, 16.0, 19.0)
    pin(x, Array(2.0, 1, 3, 3, 1), 3, List(fullW, fullC, exactC), List(0, 1, 4, 5), 12.0, true, 0)
    val wu = Array(2.0, Math.nextDown(1.0), 3, 3, 1)
    pin(x, wu, 3, List(fullW, fullC), List(0, 1, 4, 5), 11.999999999999998, true, 0)
    assert(!Guarded.strictlyBetter(11.999999999999998, 12.0))
    assert(Guarded.strictlyBetter(11.9, 12.0))
    assert(!Guarded.strictlyBetter(Double.PositiveInfinity, 12.0))
    assert(Guarded.strictlyBetter(1.0, Double.PositiveInfinity))

  test("regression C: subnormal scaled weight, full ckmeans keeps Candidate 0"):
    // 7e-224 / 1e100 is the smallest subnormal. Rational: b=0,1,2,4 3.43e-222, b=0,1,3,4 4.48e-222.
    val x = Array(-1e10, 7.0, 15.0, 22.0)
    val w = Array(1.0, 1e100, 7e-224, 1.0)
    def rel(got: Double, want: Double) = math.abs(got - want) <= 1e-12 * math.abs(want)
    val s713 = Guarded.binMomentsStable(x, w, 1, 3)._2
    assert(rel(s713, 4.48e-222), clue(s713))
    val s1522 = Guarded.binMomentsStable(x, w, 2, 4)._2
    assert(rel(s1522, 3.43e-222), clue(s1522))
    assert(rel(Guarded.stableSse(x, w, Array(0, 1, 2, 4)), 3.43e-222))
    assert(rel(Guarded.stableSse(x, w, Array(0, 1, 3, 4)), 4.48e-222))
    pin(x, w, 3, List(fullC, exactC), List(0, 1, 2, 4), 3.43e-222, true, 0)
    pin(x, w, 3, List(fullW, exactW), List(0, 1, 3, 4), 4.48e-222, true, 0)
    val st = Guarded.WeightStats()
    st.record(1e100); st.record(7e-224)
    assert(!Guarded.weightsNormalize(true, st))
    assert(Guarded.weightsNormalize(false, st))
    val sn = Guarded.WeightStats()
    sn.record(1.0); sn.record(java.lang.Double.MIN_NORMAL)
    assert(Guarded.weightsNormalize(true, sn))
    assert(!Guarded.isNormal(0.0) && !Guarded.isNormal(java.lang.Double.MIN_VALUE))
    assert(Guarded.isNormal(java.lang.Double.MIN_NORMAL) && !Guarded.isNormal(Double.PositiveInfinity))

  test("unguarded data: guarded false"):
    val x = Array.tabulate(2000)(i => math.sin(i * 0.37) * 100)
    for o <- List(exactW, fullW, Options(sig = 5)) do
      val r = Lex.cluster(x, 16, o)
      assertEquals(r.guarded, false)
      assertEquals(r.candidate, 0)
