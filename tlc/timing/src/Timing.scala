import java.io.PrintWriter

/**
 * Turns the recorded durations of one benchmark run into a row of the timing CSV.
 * Timestamps and durations are in nanoseconds. The CSV reports milliseconds.
 */
object Timing {
  final case class Arm(dataset: String, groups: Int, style: String) {
    require(dataset.nonEmpty && !dataset.exists(c => c == ',' || c == '\r' || c == '\n'))
    require(groups > 0)
    require(style == "prepared" || style == "rewrite")
  }

  def writeHeader(output: PrintWriter): Unit = {
    output.println("dataset,groups,path,n,warmup,measured,updates,calls,sql_hash,load_ms,init_rewrite_ms,init_prepare_ms,median_ms,p95_ms,mean_ms,calls_s,cpu_med_ms,cpu_mean_ms,update_mean_ms,rewrite_mean_ms,prepare_mean_ms,query_mean_ms,half1_med_ms,half2_med_ms,hist_100us")
  }

  /** Each row of stats has elapsed, thread CPU, update, rewrite, prepare,
   *  and result-consumption duration, in that order.
   */
  final class Series(
      val arm: Arm,
      val N: Int,
      val plan: String,
      val start: Long,
      val preSql: Long,
      val rtime: Long,
      val ptime: Long,
      val updates: Int,
      val requests: Int,
      val stats: Array[Array[Long]]) {
    private val total = stats.length
    require(N > 0 && start <= preSql && preSql <= rtime && rtime <= ptime)
    require(plan.nonEmpty && !plan.exists(c => c == ',' || c == '\r' || c == '\n'))
    require(stats.forall(a => a.length == 6 && a.forall(_ >= 0L) && a(0) > 0L))

    // Medians, percentiles and means over the calls after warm-up.
    def report(out:PrintWriter,warm:Int):Unit = {
      require(warm >= 0 && total - warm >= 2, "need at least two measured calls")
      require(updates==total && requests==total)
      val k=total-warm
      val r=stats.drop(warm)
      val ts=r.map(_(0)).sorted
      def pct(x:Double)=ts(math.ceil(x*k).toInt-1)/1e6
      def med(s:Array[Long])={val a=s.sorted; (a((a.length-1)/2)+a(a.length/2))/2e6}
      def av(index:Int)=r.map(_(index)).sum.toDouble/k/1e6
      val mea=av(0)
      val props=List(arm.dataset,arm.groups,arm.style,N,warm,k,updates,requests,plan,(preSql-start)/1e6,(rtime-preSql)/1e6,(ptime-rtime)/1e6,med(ts),pct(.95),mea,1000/av(0),med(r.map(_(1))),av(1),av(2),av(3),av(4),av(5),med(r.take(k/2).map(_(0))),med(r.drop(k/2).map(_(0))))
      val bucketed=ts.map(v=>(v+50000L)/100000L).groupBy(identity).toSeq.sortBy(_._1).map{case (v,r)=>v.toString+":"+r.length}.mkString("|")
      out.println((props :+ bucketed).mkString(","))
      out.flush()
      require(!out.checkError())
    }
  }
}
