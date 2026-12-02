package lex1dx

/** Guarded numerical edge-case path (0.1.7); mirrors cpp/src/guarded.hpp.
  *
  * Value guard: an endpoint group is more than 2^26 times the span of the rest away (raw group
  * endpoints, never centred means). Weight guard: weighted input with a zero weight, or positive
  * weights spanning a factor >= 1e6. When neither fires, Lex runs the 0.1.6 path unchanged.
  * exactLocal is a Fisher-style DP whose interval costs come from a segment tree of Chan-merge
  * nodes in local coordinates. It is only an extra candidate.
  */
private[lex1dx] object Guarded:
  final class WeightStats:
    var hasZero = false
    var minPos = Double.PositiveInfinity
    var maxPos = 0.0
    def record(w: Double): Unit =
      if w == 0.0 then hasZero = true
      else
        if w < minPos then minPos = w
        if w > maxPos then maxPos = w

  def weightGuardFires(weighted: Boolean, s: WeightStats): Boolean =
    weighted && (s.hasZero || (s.maxPos > 0 && s.maxPos >= 1e6 * s.minPos))

  val ValueGuardRatio: Double = 67108864.0 // 2^26

  /** Endpoint-gap ratio over the groups with element bounds g on raw sorted values. If elemStart
    * is not null, g indexes grouped atoms and elemStart maps a group bound to a raw element bound.
    */
  def valueGuardRatio(sorted: Array[Double], g: Array[Int], elemStart: Array[Int]): Double =
    if g.length < 4 then 0.0
    else
      val m = g.length - 1
      def at(j: Int): Int = if elemStart != null then elemStart(g(j)) else g(j)
      val lo0 = sorted(at(0))
      val hi0 = sorted(at(1) - 1)
      val lo1 = sorted(at(1))
      val him2 = sorted(at(m - 1) - 1)
      val lom1 = sorted(at(m - 1))
      val him1 = sorted(at(m) - 1)
      val inf = Double.PositiveInfinity
      val dLeft = him1 - lo1
      val left = if lo1 > hi0 then (if dLeft > 0.0 then (lo1 - hi0) / dLeft else inf) else 0.0
      val dRight = him2 - lo0
      val right = if lom1 > him2 then (if dRight > 0.0 then (lom1 - him2) / dRight else inf) else 0.0
      var ratio = math.max(left, right)
      if m >= 4 then
        val interior = him2 - lo1
        if interior > 0.0 then
          val both = math.max(lo1 - hi0, lom1 - him2) / interior
          ratio = math.max(ratio, both)
      ratio

  /** As C++ std::isnormal: finite, nonzero, and not subnormal. */
  def isNormal(v: Double): Boolean =
    !v.isNaN && !v.isInfinite && math.abs(v) >= java.lang.Double.MIN_NORMAL

  /** Candidate 1 needs every positive weight divided by the largest weight to stay a normal
    * double, not zero or a subnormal value; the smallest quotient is minPos / maxPos, so this
    * O(1) test is exact. Unweighted always passes.
    */
  def weightsNormalize(weighted: Boolean, s: WeightStats): Boolean =
    !weighted || isNormal(s.minPos / s.maxPos)

  /** Accept rule for a guarded extra candidate: finite, and lower by more than a relative 1e-12,
    * so ties and rounding-level differences keep the incumbent.
    */
  def strictlyBetter(cand: Double, best: Double): Boolean =
    if cand.isNaN || cand.isInfinite then false
    else if best.isNaN || best.isInfinite then true
    else cand < best * (1.0 - 1e-12)

  def valueGuardFires(sorted: Array[Double], g: Array[Int], elemStart: Array[Int]): Boolean =
    valueGuardRatio(sorted, g, elemStart) > ValueGuardRatio

  /** C++ (k-1)*(G+1)*4 back-pointer bytes against the 2 GiB cap. */
  def extraCandidateFits(k: Int, G: Int): Boolean =
    val bytes =
      if k <= 1 || G < 0 then 0L
      else
        val rows = k.toLong - 1L
        val cols = G.toLong + 1L
        if cols != 0 && rows > Long.MaxValue / cols then Long.MaxValue
        else
          val cells = rows * cols
          if cells > Long.MaxValue / 4L then Long.MaxValue else cells * 4L
    bytes <= 2L * 1024L * 1024L * 1024L

  /** Interval summary: raw left value, normalized weight, mean offset from origin, weighted M2. */
  final case class Node(origin: Double, W: Double, off: Double, M2: Double)
  val Identity: Node = Node(0.0, 0.0, 0.0, 0.0)

  def chanMerge(A: Node, B: Node): Node =
    if A.W == 0.0 then B
    else if B.W == 0.0 then A
    else
      val shift = B.origin - A.origin
      val delta = (shift + B.off) - A.off
      if A.W >= B.W then
        val r = B.W / A.W
        val inv = 1.0 / (1.0 + r)
        val wEff = B.W * inv
        Node(A.origin, A.W + B.W, A.off + (r * inv) * delta, A.M2 + B.M2 + wEff * delta * delta)
      else
        val r = A.W / B.W
        val inv = 1.0 / (1.0 + r)
        val wEff = A.W * inv
        Node(A.origin, A.W + B.W, (shift + B.off) - (r * inv) * delta, A.M2 + B.M2 + wEff * delta * delta)

  final class ChanTree(leaves: Array[Node]):
    private val n = leaves.length
    private val p = { var q = 1; while q < n do q <<= 1; q }
    private val t = Array.fill[Node](2 * p)(Identity)
    locally {
      var i = 0
      while i < n do { t(p + i) = leaves(i); i += 1 }
      i = p - 1
      while i >= 1 do { t(i) = chanMerge(t(2 * i), t(2 * i + 1)); i -= 1 }
    }
    def query(l0: Int, r0: Int): Node =
      var L = Identity
      var R = Identity
      var l = l0 + p
      var r = r0 + p
      while l < r do
        if (l & 1) == 1 then { L = chanMerge(L, t(l)); l += 1 }
        if (r & 1) == 1 then { r -= 1; R = chanMerge(t(r), R) }
        l >>= 1
        r >>= 1
      chanMerge(L, R)
    def leaf(i: Int): Node = t(p + i)

  def groupLeaves(x: Array[Double], w: Array[Double], wScale: Double, groups: Array[Int]): Array[Node] =
    val G = groups.length - 1
    Array.tabulate(G) { j =>
      var acc = Identity
      var e = groups(j)
      while e < groups(j + 1) do
        val we = if w != null then w(e) / wScale else 1.0
        if we > 0 then acc = chanMerge(acc, Node(x(e), we, 0.0, 0.0))
        e += 1
      acc
    }

  /** Optimal k-partition of the groups (2 <= k <= G); same tie rule as Exact (largest split). */
  def exactLocal(x: Array[Double], w: Array[Double], wScale: Double, groups: Array[Int], k: Int): Array[Int] =
    val G = groups.length - 1
    val leaves = groupLeaves(x, w, wScale, groups)
    val tree = ChanTree(leaves)
    var prev = new Array[Double](G + 1)
    var cur = new Array[Double](G + 1)
    locally {
      var acc = Identity
      var j = 1
      while j <= G do { acc = chanMerge(acc, leaves(j - 1)); prev(j) = acc.M2; j += 1 }
    }
    val row = G + 1
    val from = new Array[Int](if k > 1 then (k - 1) * row else 0)
    def fill(lo: Int, hi: Int, optLo: Int, optHi: Int, base: Int): Unit =
      if lo <= hi then
        val mid = (lo + hi) >>> 1
        val last = math.min(optHi, mid - 1)
        var best = Double.PositiveInfinity
        var arg = last
        if last >= optLo then
          var acc = tree.query(last, mid)
          var i = last
          var go = true
          while go do
            val c = prev(i) + acc.M2
            if c < best then { best = c; arg = i }
            if i == optLo then go = false
            else
              acc = chanMerge(tree.leaf(i - 1), acc)
              i -= 1
        cur(mid) = best
        from(base + mid) = arg
        fill(lo, mid - 1, optLo, arg, base)
        fill(mid + 1, hi, arg, optHi, base)
    var b = 2
    while b <= k do
      fill(b, G, b - 1, G - 1, (b - 2) * row)
      val tmp = prev; prev = cur; cur = tmp
      b += 1
    val bounds = new Array[Int](k + 1)
    bounds(k) = groups(G)
    var end = G
    b = k
    while b >= 2 do
      end = from((b - 2) * row + end)
      bounds(b - 1) = groups(end)
      b -= 1
    bounds

  /** (mean, sse) over positive-weight elements lo until hi (w null = all 1), two passes, origin at
    * the heaviest positive-weight element. A bin of total weight 0 reports (sorted(lo), 0).
    */
  def binMomentsStable(x: Array[Double], w: Array[Double], lo: Int, hi: Int): (Double, Double) =
    if hi <= lo then (0.0, 0.0)
    else
      var wscale = 0.0
      var heavy = -1
      var e = lo
      while e < hi do
        val we = if w != null then w(e) else 1.0
        if we > wscale then { wscale = we; heavy = e }
        e += 1
      if heavy < 0 then (x(lo), 0.0)
      else
        val origin = x(heavy)
        var xscale = 0.0
        e = lo
        while e < hi do
          if w == null || w(e) > 0 then
            val ad = math.abs(x(e) - origin)
            if ad > xscale then xscale = ad
          e += 1
        if !(xscale > 0) || xscale.isInfinite then (origin, 0.0)
        else
          var W = 0.0
          var S = 0.0
          e = lo
          while e < hi do
            val we = if w != null then w(e) else 1.0
            if we > 0 then
              val wt = we / wscale
              W += wt
              S += wt * ((x(e) - origin) / xscale)
            e += 1
          val tmu = S / W
          var Q = 0.0
          var sseDirect = 0.0
          e = lo
          while e < hi do
            val we = if w != null then w(e) else 1.0
            if we > 0 then
              val wt = we / wscale
              if !isNormal(wt) then
                // scaled weight is zero or subnormal: keep the term, unscaled, as (w * d) * d
                val dRaw = (x(e) - origin) - xscale * tmu
                sseDirect += (we * dRaw) * dRaw
              else
                val d = (x(e) - origin) / xscale - tmu
                Q += wt * d * d
            e += 1
          (origin + xscale * tmu, wscale * xscale * xscale * Q + sseDirect)

  def stableSse(x: Array[Double], w: Array[Double], b: Array[Int]): Double =
    var total = 0.0
    var i = 0
    while i + 1 < b.length do
      total += binMomentsStable(x, w, b(i), b(i + 1))._2
      i += 1
    total
end Guarded
