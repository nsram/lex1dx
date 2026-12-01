package lex1dx

/** 5-significant-digit grouping of an already-sorted array.
  * The key is nearbyint(x / 10^(e-s+1)) * 10^(e-s+1), the same rule as the C++ `siggroup`.
  * Group means are accumulated in IEEE-754 double. The C++ pack uses `long double` for the
  * running sum, which may differ on some platforms; see the README.
  */
private[lex1dx] object SigGroup:
  def sigKey(x: Double, s: Int): Double =
    if x == 0.0 then 0.0
    else
      val e = math.floor(math.log10(math.abs(x))).toInt
      val q = math.pow(10.0, (e - s + 1).toDouble)
      keyAtQuantum(x, q)

  private def keyAtQuantum(x: Double, q: Double): Double =
    // A vanishing quantum (near Double.MIN_VALUE) groups by exact equality.
    if !(q > 0.0) || q.isInfinite || q.isNaN then x
    else
      val key = math.rint(x / q) * q
      if key.isNaN || key.isInfinite then x else key

  final case class Groups(start: Array[Int], mean: Array[Double], w: Array[Double])

  def group(sorted: Array[Double], sig: Int): Groups =
    val n = sorted.length
    val startB = Array.newBuilder[Int]
    val meanB = Array.newBuilder[Double]
    val wB = Array.newBuilder[Double]
    var decade = Int.MinValue
    var quantum = 0.0
    def key(x: Double): Double =
      if x == 0.0 then 0.0
      else
        val e = math.floor(math.log10(math.abs(x))).toInt
        if e != decade then
          decade = e
          quantum = math.pow(10.0, (e - sig + 1).toDouble)
        keyAtQuantum(x, quantum)

    def append(lo: Int, hi: Int, sum: Double): Unit =
      startB += lo
      meanB += sum / (hi - lo).toDouble
      wB += (hi - lo).toDouble

    if n > 0 then
      var previous = sorted(0)
      var groupKey = key(previous)
      var sum = previous
      var start = 0
      var i = 1
      while i < n do
        val x = sorted(i)
        val nextKey = if x == previous then groupKey else key(x)
        if nextKey == groupKey then sum += x
        else
          append(start, i, sum)
          start = i
          groupKey = nextKey
          sum = x
        previous = x
        i += 1
      append(start, n, sum)
    startB += n
    Groups(startB.result(), meanB.result(), wB.result())
end SigGroup
