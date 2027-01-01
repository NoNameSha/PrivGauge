import java.sql.DriverManager
import java.io.{File, PrintWriter}
import scala.io.Source
import chorus.schema.Schema
import chorus.sql.QueryParser
import chorus.rewriting.differential_privacy.{WPINQConfig, WPINQRewriter}

// Isolated in-memory compliance regression on synthetic tabular fixtures.
object GroupedRows {
 def main(args:Array[String]):Unit={
   val Array(argG,argK,arm,folder)=args
   val config="domain"; val task="fixed-blocks"
   require(Set("study","control")(arm))
   val G=argG.toInt; val K=argK.toInt
   require(Set(1,4)(G) && Set(1,4,16)(K))
   val root=new File(folder); require(root.isDirectory)
   def file(n:String)=new File(root,n)
   def dump(name:String,content:String):Unit={val f=file(name);require(f.createNewFile());val s=new PrintWriter(f);try s.println(content) finally s.close()}
   val scalar=false
   val blocks=16
   val W=G*K
   val rowCount=G*blocks*54
   val eps=if(arm=="study")1.0 else 0.5
   val domain=config=="domain"
   val query=if(scalar)"SELECT COUNT(*) FROM emp a JOIN emp b ON a.manager_id = b.emp_id" else
    "SELECT a.dept, COUNT(*) FROM emp a JOIN emp b ON a.manager_id = b.emp_id GROUP BY a.dept"
   System.setProperty("schema.config.path","wide.yaml")
   val db=Schema.getDatabase("hr").withDialect("hive")
   val cfg=if(domain)new WPINQConfig(eps,db) else new WPINQConfig(eps,db,false)
   require(cfg.fillMissingBins==domain)
   val sql=new WPINQRewriter(cfg).run(QueryParser.parseToRelTree(query,db)).toSql()
   dump("input.sql",query); dump("emitted.sql",sql)
   Class.forName("org.h2.Driver")
   val c=DriverManager.getConnection("jdbc:h2:mem:replacement;MODE=PostgreSQL")
   val stmt=c.createStatement()
   stmt.execute("CREATE TABLE emp(emp_id INT PRIMARY KEY,manager_id INT NOT NULL,dept INT NOT NULL)")
   if(domain)stmt.execute("CREATE TABLE departments(dept_id INT PRIMARY KEY)")
   c.setAutoCommit(false)
   val load=c.prepareStatement("INSERT INTO emp VALUES(?,?,?)")
   val fixed=Seq((2,0),(3,4),(4,0))++(100 until 150).map(i=>(i,1))
   def off(g:Int,b:Int)=1000*(1+blocks*g+b)
   def slot(x:Int)=if(x==0)(5,0) else (1,2)
   def base(b:Int)=if(b<K)0 else 1
   for(g<-0 until G){
     if(domain)stmt.executeUpdate(s"INSERT INTO departments VALUES($g)")
     for(b<-0 until blocks; (u,v)<-fixed:+slot(base(b))){
       load.setInt(1,off(g,b)+u);load.setInt(2,off(g,b)+v);load.setInt(3,g);load.addBatch()
     }
   }
   require(load.executeBatch().length==rowCount)
   for(col<-List("manager_id","dept"))stmt.execute("CREATE INDEX ix_"+col+" ON emp("+col+")")
   c.commit()
   val upd=c.prepareStatement("UPDATE emp SET emp_id=?, manager_id=? WHERE emp_id=? AND dept=? AND manager_id=?")
   val state=Array.fill(W)(0)
   def update(x:String):Int={
     require(x.length==W && x.forall(ch=>ch=='0'||ch=='1'))
     var k=0
     for(i<-0 until W){
       val g=i/K; val b=i%K
       val newBit=x.charAt(i)-'0'
       if(newBit!=state(i)){
         val (p,q)=slot(state(i));val (u,v)=slot(newBit)
         upd.setInt(1,off(g,b)+u);upd.setInt(2,off(g,b)+v)
         upd.setInt(3,off(g,b)+p);upd.setInt(4,g);upd.setInt(5,off(g,b)+q)
         require(upd.executeUpdate()==1)
         k+=1;state(i)=newBit
       }
     }
     c.commit();k
   }
   def verify():Unit={
     val rs=stmt.executeQuery("SELECT emp_id,manager_id,dept FROM emp")
     val obs=scala.collection.mutable.Set.empty[(Int,Int,Int)]
     while(rs.next()){obs+=((rs.getInt(1),rs.getInt(2),rs.getInt(3)))}
     rs.close()
     require(obs.size==rowCount)
     for(g<-0 until G;b<-0 until blocks;(u,v)<-fixed:+slot(if(b<K)state(g*K+b) else 1))
       require(obs.contains((off(g,b)+u,off(g,b)+v,g)))
   }
   val count=c.prepareStatement("SELECT COUNT(*) FROM emp")
   val report=c.prepareStatement(sql)
   println("db="+c.getMetaData.getDatabaseProductVersion+" task="+task+" cfg="+config+" rows="+rowCount+" width="+W+" fill="+cfg.fillMissingBins+" eps="+cfg.epsilon)
   val stream=Source.stdin; println("READY"); System.out.flush()
   val target=file("records.csv");require(target.createNewFile())
   val w=new PrintWriter(target)
   val start=System.nanoTime()
   var n=0;var changes=0L
   verify()
   try{
    for(x<-stream.getLines()){
      val t0=System.nanoTime()
      val k=update(x)
      val t1=System.nanoTime()
      val valRows=count.executeQuery(); require(valRows.next() && valRows.getInt(1)==rowCount);valRows.close()
      if(n<2 || n%2048==0)verify()
      val t2=System.nanoTime()
      val rs=report.executeQuery()
      require(rs.getMetaData.getColumnCount==(if(scalar)1 else 2))
      val y=Array.fill(G)(Double.NaN)
      while(rs.next()){
        val g=if(scalar)0 else rs.getInt(1)
        require((scalar || !rs.wasNull()) && g>=0 && g<G && y(g).isNaN)
        y(g)=rs.getDouble(if(scalar)1 else 2)
        require(!rs.wasNull() && java.lang.Double.isFinite(y(g)))
      }
      rs.close();require(y.forall(java.lang.Double.isFinite))
      val t3=System.nanoTime()
      w.println(s"$n,$x,$k,"+(t1-t0)+","+(t3-t2)+","+y.mkString(","))
      println("REPORT "+y.mkString(",")); System.out.flush()
      n+=1;changes+=k
      if(n%2048==0 || n==1){w.flush();require(!w.checkError());println("calls="+n+" elapsed="+(System.nanoTime()-start)/1e9)}
    }
    verify();require(!w.checkError())
   }finally{stream.close(); w.close(); c.close()}
   dump("done.txt",s"$config,$arm,$task,$n,$G,$W,"+rowCount+s",$changes")
 }
}
