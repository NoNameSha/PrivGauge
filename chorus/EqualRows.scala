import java.sql.DriverManager
import java.io.{File, PrintWriter}
import scala.io.Source
import chorus.schema.Schema
import chorus.sql.QueryParser
import chorus.rewriting.differential_privacy.{WPINQConfig, WPINQRewriter}

// Isolated in-memory compliance regression on synthetic tabular fixtures.
object EqualRows {
 def main(args:Array[String]):Unit={
   val Array(config,arm,task,folder)=args
   require(Set("domain","prior","scalar")(config) && Set("study","control")(arm))
   require(Set("check","one","many","pair")(task))
   val root=new File(folder); require(root.isDirectory)
   def file(n:String)=new File(root,n)
   def dump(name:String,content:String):Unit={val f=file(name);require(f.createNewFile());val s=new PrintWriter(f);try s.println(content) finally s.close()}
   val scalar=config=="scalar"
   val G=if(scalar)1 else 128
   val W=if(task=="many")G else 1
   val eps=if(arm=="study")1.0 else 0.5
   val domain=config=="domain"
   val query=if(scalar)"SELECT COUNT(*) FROM emp a JOIN emp b ON a.manager_id = b.emp_id" else
    "SELECT a.dept, COUNT(*) FROM emp a JOIN emp b ON a.manager_id = b.emp_id GROUP BY a.dept"
   System.setProperty("schema.config.path",if(domain)"public-domain.yaml" else "emp.yaml")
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
   def off(g:Int)=1000*(g+1)
   def slot(x:Int)=if(x==0)(5,0) else (1,2)
   def base(g:Int)=if(g<W)0 else 1
   for(g<-0 until G){
     if(domain)stmt.executeUpdate(s"INSERT INTO departments VALUES($g)")
     for((u,v)<-fixed:+slot(base(g))){
       load.setInt(1,off(g)+u);load.setInt(2,off(g)+v);load.setInt(3,g);load.addBatch()
     }
   }
   require(load.executeBatch().length==G*54)
   for(col<-List("manager_id","dept"))stmt.execute("CREATE INDEX ix_"+col+" ON emp("+col+")")
   c.commit()
   val upd=c.prepareStatement("UPDATE emp SET emp_id=?, manager_id=? WHERE emp_id=? AND dept=? AND manager_id=?")
   val state=Array.fill(W)(0)
   def update(x:String):Int={
     require(x.length==W && x.forall(ch=>ch=='0'||ch=='1'))
     var k=0
     for(g<-0 until W){
       val newBit=x.charAt(g)-'0'
       if(newBit!=state(g)){
         val (p,q)=slot(state(g));val (u,v)=slot(newBit)
         upd.setInt(1,off(g)+u);upd.setInt(2,off(g)+v)
         upd.setInt(3,off(g)+p);upd.setInt(4,g);upd.setInt(5,off(g)+q)
         require(upd.executeUpdate()==1)
         k+=1;state(g)=newBit
       }
     }
     c.commit();k
   }
   def verify():Unit={
     val rs=stmt.executeQuery("SELECT emp_id,manager_id,dept FROM emp")
     val obs=scala.collection.mutable.Set.empty[(Int,Int,Int)]
     while(rs.next()){obs+=((rs.getInt(1),rs.getInt(2),rs.getInt(3)))}
     rs.close()
     require(obs.size==G*54)
     for(g<-0 until G;(u,v)<-fixed:+slot(if(g<W)state(g) else base(g)))
       require(obs.contains((off(g)+u,off(g)+v,g)))
   }
   val count=c.prepareStatement("SELECT COUNT(*) FROM emp")
   val report=c.prepareStatement(sql)
   println("db="+c.getMetaData.getDatabaseProductVersion+" task="+task+" cfg="+config+" rows="+G*54+" width="+W+" fill="+cfg.fillMissingBins+" eps="+cfg.epsilon)
   val stream=Source.fromFile(file("plan.txt"))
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
      val valRows=count.executeQuery(); require(valRows.next() && valRows.getInt(1)==54*G);valRows.close()
      if(n<2 || n%256==0)verify()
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
      n+=1;changes+=k
      if(n%256==0 || n==1){w.flush();require(!w.checkError());println("calls="+n+" elapsed="+(System.nanoTime()-start)/1e9)}
    }
    verify();require(!w.checkError())
   }finally{stream.close(); w.close(); c.close()}
   dump("done.txt",s"$config,$arm,$task,$n,$G,$W,"+(G*54)+s",$changes")
 }
}
