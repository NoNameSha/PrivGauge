// Release the wPINQ counts of one TLC table for every mask in a plan file.
// Arguments: table prefix, mask file, report file, epsilon, call limit (0 for all), prepared or fresh.
import java.io._
import java.nio.{ByteBuffer, ByteOrder}
import java.sql.DriverManager
import scala.io.Source
import chorus.schema.Schema
import chorus.sql.QueryParser
import chorus.rewriting.differential_privacy.{WPINQConfig, WPINQRewriter}
object TlcRows {
  def rows(f: String) = Source.fromFile(f).getLines.map(_.split(',').map(_.toInt)).toArray
  def main(a: Array[String]): Unit = {
    val Array(prefix, plan, outF, epsS, limitS, mode) = a; val eps = epsS.toDouble; val G = 128
    val table = rows(prefix + "_table.csv"); val lo = rows(prefix + "_low.csv"); val hi = rows(prefix + "_high.csv"); val W = lo.length
    require(table.length == 6912 && hi.length == W && (0 until W).forall(j => lo(j)(0) == hi(j)(0) && lo(j)(3) == hi(j)(3)))
    val query = "SELECT a.time_bin, COUNT(*) FROM trips a JOIN trips b ON a.dropoff_key = b.pickup_key GROUP BY a.time_bin"
    val db = Schema.getDatabase("audit").withDialect("hive")
    def emit() = new WPINQRewriter(new WPINQConfig(eps, db)).run(QueryParser.parseToRelTree(query, db)).toSql()
    val sql = emit(); val pw = new PrintWriter(outF + ".sql"); pw.println(sql); pw.close()
    val c = DriverManager.getConnection("jdbc:h2:mem:tlc;MODE=PostgreSQL"); val stmt = c.createStatement()
    stmt.execute("CREATE TABLE trips(slot INT PRIMARY KEY, pickup_key INT NOT NULL, dropoff_key INT NOT NULL, time_bin INT NOT NULL)")
    stmt.execute("CREATE TABLE bins(label INT PRIMARY KEY)"); c.setAutoCommit(false)
    for (g <- 0 until G) stmt.executeUpdate(s"INSERT INTO bins VALUES($g)")
    val load = c.prepareStatement("INSERT INTO trips VALUES(?,?,?,?)"); table.foreach { r => for (i <- 0 to 3) load.setInt(i + 1, r(i)); load.addBatch() }; load.executeBatch()
    for (col <- List("pickup_key", "dropoff_key", "time_bin")) stmt.execute(s"CREATE INDEX ix_$col ON trips($col)"); c.commit()
    val upd = c.prepareStatement("UPDATE trips SET pickup_key=?, dropoff_key=? WHERE slot=? AND time_bin=? AND pickup_key=? AND dropoff_key=?")
    val state = Array.fill(W)(1) // all varied slots start in the high state
    val count = c.prepareStatement("SELECT COUNT(*) FROM trips"); var report = c.prepareStatement(sql)
    val bits = java.nio.file.Files.readAllBytes(new File(plan).toPath); require(bits.length % W == 0)
    val n = math.min(bits.length / W, if (limitS.toInt > 0) limitS.toInt else Int.MaxValue)
    val out = new BufferedOutputStream(new FileOutputStream(outF)); val bb = ByteBuffer.allocate(8 * G).order(ByteOrder.LITTLE_ENDIAN); val times = new Array[Double](n); var changes = 0L
    for (i <- 0 until n) {
      val t0 = System.nanoTime()
      for (j <- 0 until W) { val b = bits(i * W + j).toInt; if (b != state(j)) { val (o, r) = if (b == 1) (lo(j), hi(j)) else (hi(j), lo(j))
        upd.setInt(1, r(1)); upd.setInt(2, r(2)); upd.setInt(3, r(0)); upd.setInt(4, r(3)); upd.setInt(5, o(1)); upd.setInt(6, o(2)); require(upd.executeUpdate() == 1); state(j) = b; changes += 1 } }
      c.commit()
      if (mode == "fresh") { report.close(); report = c.prepareStatement(emit()) }
      val rs = report.executeQuery(); val y = Array.fill(G)(Double.NaN)
      while (rs.next()) { val g = rs.getInt(1); require(!rs.wasNull() && g >= 0 && g < G && y(g).isNaN); y(g) = rs.getDouble(2) }; rs.close(); c.commit(); times(i) = (System.nanoTime() - t0) / 1e6
      require(y.forall(v => !v.isNaN && !v.isInfinite)); bb.clear(); y.foreach(bb.putDouble); out.write(bb.array)
      if (i % 256 == 0) { val r = count.executeQuery(); r.next(); require(r.getInt(1) == 6912); r.close() }
    }
    out.close(); val s = times.drop(math.min(24, n / 4)).sorted; println(f"n=$n W=$W eps=$eps changes=$changes median ms ${s(s.length / 2)}%.2f p95 ${s((s.length * .95).toInt)}%.2f")
  }
}
