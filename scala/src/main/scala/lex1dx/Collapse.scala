package lex1dx

import java.util.Arrays

/** Tuned batch Collapse: 0.75-quantile threshold per pass, heap finish once
  * (bins - target) <= 16384. Mirrors cpp/src/tuned_collapse.hpp.
  */
private[lex1dx] object Collapse:
  private val Cutover = 16384
  private val Q = 0.75
  private val ExponentBuckets = 2048

  private def exponentBucket(cost: Double): Int =
    (java.lang.Double.doubleToRawLongBits(cost) >>> 52).toInt

  /** Select a rank in the occupied prefix of a finite, nonnegative bucket. */
  private def selectRank(costs: Array[Double], length: Int, rank: Int): Double =
    var lo = 0
    var hi = length - 1
    var remaining = 2 * (32 - Integer.numberOfLeadingZeros(length))
    while lo < hi && remaining > 0 do
      val pivot = costs(lo + (hi - lo) / 2)
      var left = lo
      var right = hi
      while left <= right do
        while costs(left) < pivot do left += 1
        while costs(right) > pivot do right -= 1
        if left <= right then
          val swap = costs(left)
          costs(left) = costs(right)
          costs(right) = swap
          left += 1
          right -= 1
      if rank <= right then hi = right
      else if rank >= left then lo = left
      else return costs(rank)
      remaining -= 1
    if lo < hi then Arrays.sort(costs, lo, hi + 1)
    costs(rank)

  def apply(a: Atoms, target: Int): Array[Int] =
    val d = a.d
    if target >= d then return a.start.clone()
    val prev = Array.tabulate(d)(j => j - 1)
    val next = Array.tabulate(d)(j => j + 1)
    def cost(x: Int): Double = a.mergeCost(a.start(prev(x)), a.start(x), a.start(next(x)))
    def weight(lo: Int, hi: Int): Double =
      if a.weighted then a.wsum(lo, hi) else (hi - lo).toDouble
    def mean(lo: Int, hi: Int, w: Double): Double =
      if !a.weighted then a.mean(lo, hi)
      else if w == 0 then 0.0
      else a.wS(lo, hi) / w

    val batchCapacity = if d - target > Cutover then d - 1 else 0
    val ids = new Array[Int](batchCapacity)
    val costs = new Array[Double](batchCapacity)
    val counts = new Array[Int](if batchCapacity > 0 then ExponentBuckets else 0)
    var selection = Array.emptyDoubleArray

    var bins = d

    def heapFinish(): Unit =
      val heap = MinHeapDir(bins - 1, d)
      var x = next(0)
      while x < d do
        heap.append(x, cost(x))
        x = next(x)
      heap.heapify()
      while bins > target && heap.size > 0 do
        val y = heap.pop()
        if prev(y) >= 0 && next(prev(y)) == y then
          val p = prev(y)
          val q = next(y)
          next(p) = q
          if q < d then prev(q) = p
          bins -= 1
          if p > 0 && heap.has(p) then heap.update(p, cost(p))
          if q < d && heap.has(q) then heap.update(q, cost(q))

    var done = false
    while bins > target && !done do
      val need = bins - target
      if need <= Cutover then
        heapFinish()
        done = true
      else
        Arrays.fill(counts, 0)
        var useBuckets = true
        var size = 0
        var x = next(0)
        var leftWeight = weight(a.start(0), a.start(x))
        var leftMean = mean(a.start(0), a.start(x), leftWeight)
        while x < d do
          val right = next(x)
          val rightWeight = weight(a.start(x), a.start(right))
          val rightMean = mean(a.start(x), a.start(right), rightWeight)
          val diff = leftMean - rightMean
          val c = if leftWeight == 0 || rightWeight == 0 then 0.0
            else leftWeight * rightWeight / (leftWeight + rightWeight) * diff * diff
          ids(size) = x
          costs(size) = c
          if useBuckets then
            val bucket = exponentBucket(c)
            if bucket < ExponentBuckets - 1 then counts(bucket) += 1
            else useBuckets = false
          size += 1
          leftWeight = rightWeight
          leftMean = rightMean
          x = right
        if size == 0 then done = true
        else
          val rank = math.min(size - 1, (Q * size.toDouble).toInt)
          val thr =
            if useBuckets then
              // Exponents order disjoint ranges of nonnegative finite doubles.
              // Translate the original rank into its bucket before selecting.
              var bucket = 0
              var index = rank
              while counts(bucket) <= index do
                index -= counts(bucket)
                bucket += 1
              val count = counts(bucket)
              if selection.length < count then selection = new Array[Double](count)
              var written = 0
              var i = 0
              while i < size do
                val c = costs(i)
                if exponentBucket(c) == bucket then
                  selection(written) = c
                  written += 1
                i += 1
              selectRank(selection, count, index)
            else
              if selection.length < size then selection = new Array[Double](size)
              System.arraycopy(costs, 0, selection, 0, size)
              Arrays.sort(selection, 0, size)
              selection(rank)
          var merged = 0
          var skip = false
          var i = 0
          while i < size && bins > target do
            if skip then skip = false
            else
              val y = ids(i)
              if prev(y) >= 0 && next(prev(y)) == y && costs(i) <= thr then
                val p = prev(y)
                val qq = next(y)
                next(p) = qq
                if qq < d then prev(qq) = p
                bins -= 1
                merged += 1
                skip = true
            i += 1
          if merged == 0 then
            heapFinish()
            done = true

    val b = new Array[Int](target + 1)
    var j = 0
    var bin = 0
    while bin < d && j < target do
      b(j) = a.start(bin)
      j += 1
      bin = next(bin)
    b(target) = a.n
    b

  /** Binary min-heap with decrease/increase key, same tie-break as the C++ MinHeapDir. */
  private final class MinHeapDir(capacity: Int, idCapacity: Int):
    private val key = new Array[Double](capacity)
    private val heap = new Array[Int](capacity)
    private val pos = Array.fill(idCapacity)(-1)
    private var sz = 0
    def size: Int = sz
    def has(id: Int): Boolean = id >= 0 && id < pos.length && pos(id) >= 0
    def append(id: Int, k: Double): Unit = { put(id, k, sz); sz += 1 }
    def heapify(): Unit =
      var i = sz / 2 - 1
      while i >= 0 do { down(i); i -= 1 }
    def pop(): Int =
      val top = heap(0)
      sz -= 1
      if sz > 0 then { put(heap(sz), key(sz), 0); down(0) }
      pos(top) = -1
      top
    def update(id: Int, k: Double): Unit =
      val i = pos(id)
      val old = key(i)
      key(i) = k
      if k < old then up(i)
      else if k > old then down(i)
    private def put(id: Int, k: Double, i: Int): Unit =
      heap(i) = id; key(i) = k; pos(id) = i
    private def less(ka: Double, a: Int, kb: Double, b: Int): Boolean =
      ka < kb || (ka == kb && a < b)
    private def up(i0: Int): Unit =
      var i = i0
      val id = heap(i)
      val k = key(i)
      while i > 0 && less(k, id, key((i - 1) / 2), heap((i - 1) / 2)) do
        val p = (i - 1) / 2
        put(heap(p), key(p), i)
        i = p
      put(id, k, i)
    private def down(i0: Int): Unit =
      var i = i0
      val id = heap(i)
      val k = key(i)
      var cont = true
      while cont do
        val l = 2 * i + 1
        val c =
          if l + 1 < sz && less(key(l + 1), heap(l + 1), key(l), heap(l)) then l + 1 else l
        if c < sz && less(key(c), heap(c), k, id) then { put(heap(c), key(c), i); i = c }
        else cont = false
      put(id, k, i)
end Collapse
