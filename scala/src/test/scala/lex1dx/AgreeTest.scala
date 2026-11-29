package lex1dx

import java.nio.charset.StandardCharsets
import java.nio.file.{Files, Path, Paths}
import scala.jdk.CollectionConverters.*

class AgreeTest extends munit.FunSuite:

  private def builtin: Array[Double] =
    Array.tabulate(800)(i => math.sin(0.31 * i) + 0.05 * (i % 17) + ((i % 5) - 2) * 0.2)

  private def loadF64(path: Path): Option[Array[Double]] =
    if !Files.isRegularFile(path) then None
    else
      val bytes = Files.readAllBytes(path)
      if bytes.length == 0 || bytes.length % 8 != 0 then None
      else
        val n = bytes.length / 8
        val bb = java.nio.ByteBuffer.wrap(bytes).order(java.nio.ByteOrder.LITTLE_ENDIAN)
        val a = new Array[Double](n)
        var i = 0
        while i < n do { a(i) = bb.getDouble(); i += 1 }
        Some(a)

  private def formatResult(name: String, mode: String, kreq: Int, r: Result): String =
    val bounds = r.bounds.mkString(",")
    val centers = r.means.map(m => f"$m%.17g").mkString(",")
    s"case=$name mode=$mode k=$kreq k_eff=${r.k} D=${r.D} Dprime=${r.Dprime} sig=${r.sig} solver_used=${r.solverUsed} sse=${f"${r.sse}%.17g"}\nbounds=$bounds\ncenters=$centers\n"

  test("write Scala dumps for the fixed set; compare to C++ if agree_cpp.txt is present"):
    val dir = Option(System.getenv("LEX1DX_AGREE_DIR")).map(Paths.get(_)).getOrElse(Paths.get("."))
    Files.createDirectories(dir)
    val out = new StringBuilder
    def modeName(o: Options): String =
      if o.mode == Mode.Exact then "exact"
      else if o.mode == Mode.Sig5 || o.sig == 5 then "sig5"
      else "tuned"
    def run(name: String, xs: Array[Double], k: Int, options: Options, weights: Array[Double] = null): Result =
      val r =
        if weights == null then Lex.cluster(xs, k, options)
        else Lex.cluster(xs, k, weights, options)
      out ++= formatResult(name, modeName(options), k, r)
      out ++= "---\n"
      r
    def runMode(name: String, xs: Array[Double], k: Int, mode: Mode): Result =
      run(name, xs, k, Options(mode = mode))

    val xs = builtin
    for k <- List(4, 8, 16, 64); mode <- List(Mode.Tuned, Mode.Sig5) do
      val r = runMode("builtin", xs, k, mode)
      assertEquals(r.k, k)

    // Heap-only Collapse: D - M = 968 <= 16384 remaining-merges cutover.
    val heapXs = Array.tabulate(1000)(i => i * 0.01 + ((i * 17) % 9) * 0.001)
    val heapR = run("heap_collapse", heapXs, 8, Options(mode = Mode.Tuned, coarseGroups = 32))
    assertEquals(heapR.k, 8)
    assertEquals(heapR.D, 1000)
    assertEquals(heapR.Dprime, 1000)

    // Batch Collapse: D - M = 19968 > 16384.
    val batchXs = Array.tabulate(20000)(i => i * 0.01 + ((i * 17) % 9) * 0.001)
    val batchR = run("batch_collapse", batchXs, 8, Options(mode = Mode.Tuned, coarseGroups = 32))
    assertEquals(batchR.k, 8)
    assertEquals(batchR.D, 20000)

    // Equal-cost plateau: arithmetic sequence, M < D.
    val plateau = Array.tabulate(200)(_.toDouble)
    val platR = run("equal_cost_plateau", plateau, 4, Options(mode = Mode.Tuned, coarseGroups = 16))
    assertEquals(platR.k, 4)
    assertEquals(platR.D, 200)

    // Weighted duplicate values.
    val wxs = Array(1.0, 1, 1, 2, 2, 3, 5, 5, 5, 5, 8, 9)
    val ww  = Array(3.0, 1, 2, 4, 1, 2, 1, 1, 1, 5, 2, 1)
    val wr = run("weighted_duplicates", wxs, 3, Options(mode = Mode.Exact), ww)
    assertEquals(wr.k, 3)
    assertEquals(wr.D, 6)

    // Sig5 precision escalation: four tight groups need more than 5 digits for k=4.
    val esc = Array.tabulate(50)(_ => 0.0) ++
      Array.tabulate(50)(i => 1.000012 + 1e-10 * (i - 25)) ++
      Array.tabulate(50)(i => 1.000017 + 1e-10 * (i - 25)) ++
      Array.tabulate(50)(_ => 2.0)
    val er = run("sig5_escalation", esc, 4, Options(mode = Mode.Sig5))
    assertEquals(er.k, 4)
    assertEquals(er.sig, 6)
    assertEquals(er.Dprime, 4)

    // Forced Wilber fallback: collinear SSE*(k) on {0,1,2,3}, k=3.
    val fb = run("wilber_fallback", Array(0.0, 1, 2, 3), 3, Options(mode = Mode.Exact, solver = Solver.Wilber))
    assertEquals(fb.k, 3)
    assertEquals(fb.solverUsed, "ckmeans")

    val data = Option(System.getenv("LEX1DX_DATA")).map(Paths.get(_))
    data.foreach { root =>
      for fam <- List("uniform", "normal", "lognormal") do
        loadF64(root.resolve(s"synth/${fam}_n65536.f64")).filter(_.length == 65536).foreach { arr =>
          for k <- List(64, 256, 512); mode <- List(Mode.Tuned, Mode.Sig5) do
            runMode(s"${fam}_n65536", arr, k, mode)
        }
      loadF64(root.resolve("audio_s0.raw.f64")).filter(_.length >= 65536).foreach { arr =>
        val slice = arr.take(65536)
        for k <- List(64, 256, 512); mode <- List(Mode.Tuned, Mode.Sig5) do
          runMode("audio_slice65536", slice, k, mode)
      }
    }

    Files.writeString(dir.resolve("agree_scala.txt"), out.toString, StandardCharsets.US_ASCII)

    val cppPath = dir.resolve("agree_cpp.txt")
    if Files.isRegularFile(cppPath) then
      val cpp = Files.readString(cppPath, StandardCharsets.US_ASCII)
      val diff = AgreeTest.compare(cpp, out.toString)
      assert(diff.isEmpty, diff.mkString("\n"))
end AgreeTest

object AgreeTest:
  val RelTol = 1e-12

  final case class Cell(name: String, mode: String, k: String, kEff: String, D: String, Dp: String, sig: String, solverUsed: String, sse: String, bounds: String, centers: String)

  def parse(s: String): List[Cell] =
    // Windows C++ writes CRLF line endings; normalize before splitting.
    s.replace("\r\n", "\n").split("---\n").toList.map(_.trim).filter(_.nonEmpty).flatMap { block =>
      val lines = block.split("\n").map(_.trim)
      if lines.length < 3 then None
      else
        val m = lines(0).split(" ").flatMap { tok =>
          tok.split("=", 2) match
            case Array(k, v) => Some(k -> v)
            case _           => None
        }.toMap
        val bounds = lines.find(_.startsWith("bounds=")).map(_.stripPrefix("bounds=")).getOrElse("")
        val centers = lines.find(_.startsWith("centers=")).map(_.stripPrefix("centers=")).getOrElse("")
        Some(Cell(m.getOrElse("case", ""), m.getOrElse("mode", ""), m.getOrElse("k", ""),
          m.getOrElse("k_eff", ""), m.getOrElse("D", ""), m.getOrElse("Dprime", ""),
          m.getOrElse("sig", ""), m.getOrElse("solver_used", ""),
          m.getOrElse("sse", ""), bounds, centers))
    }

  def compare(cpp: String, sca: String): List[String] =
    val a = parse(cpp).map(c => (c.name, c.mode, c.k) -> c).toMap
    val b = parse(sca).map(c => (c.name, c.mode, c.k) -> c).toMap
    val keys = (a.keySet ++ b.keySet).toList.sorted
    keys.flatMap { k =>
      (a.get(k), b.get(k)) match
        case (None, _) => Some(s"missing in C++: $k")
        case (_, None) => Some(s"missing in Scala: $k")
        case (Some(x), Some(y)) =>
          // Partitions (bounds, D, D') must match exactly. SSE and centers may differ
          // by a few ulps across compilers, JVMs and CPUs (FMA, summation order),
          // so they are compared with a relative tolerance.
          def close(a: Double, b: Double): Boolean =
            math.abs(a - b) <= AgreeTest.RelTol * math.max(1.0, math.max(math.abs(a), math.abs(b)))
          def sameD(a: String, b: String): Boolean =
            val xa = a.split(",").toList.map(_.toDouble)
            val xb = b.split(",").toList.map(_.toDouble)
            xa.length == xb.length && xa.zip(xb).forall(close)
          // Cuts and exact metadata are compared first and independently of
          // the floating summaries (SSE and centers), which allow 1e-12 relative slop.
          val diffs = List(
            (if x.bounds != y.bounds then Some(s"$k bounds\n  C++   ${x.bounds}\n  Scala ${y.bounds}") else None),
            (if x.D != y.D || x.Dp != y.Dp then Some(s"$k D/D' C++=${x.D}/${x.Dp} Scala=${y.D}/${y.Dp}") else None),
            (if x.sig != y.sig then Some(s"$k sig C++=${x.sig} Scala=${y.sig}") else None),
            (if x.solverUsed != y.solverUsed then Some(s"$k solver_used C++=${x.solverUsed} Scala=${y.solverUsed}") else None),
            (if x.kEff != y.kEff then Some(s"$k k_eff C++=${x.kEff} Scala=${y.kEff}") else None),
            (if !close(x.sse.toDouble, y.sse.toDouble) then Some(s"$k sse C++=${x.sse} Scala=${y.sse}") else None),
            (if !sameD(x.centers, y.centers) then Some(s"$k centers differ\n  C++   ${x.centers}\n  Scala ${y.centers}") else None)
          ).flatten
          diffs
    }
