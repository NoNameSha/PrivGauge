#include "count_planner.hpp"
int main(int argc,char** argv){
  map<string,vector<long long>> keys;
  ifstream cap("profiles.cfg"); string key;int g;
  while(cap>>key>>g){keys[key].resize(g);for(auto &m:keys[key])cap>>m;}
  vector<Run> tasks; vector<string> names;
  const vector<pair<int,string>> order={{0,"Retail_product"},{2,"TLC_route"},{6,"Chicago_payee"},{8,"Click_date"},{10,"Click_date-category"},{12,"Retail_hour"},{14,"Chicago_day"},{16,"Beijing_station"}};
  for(int claim=0;claim<=1;claim++)for(auto [offset,label]:order)for(int j:{0,1}){
    tasks.push_back({440000+100*claim+offset+j,j?4096:512,.5+.5*claim,keys.at(label)});
    names.push_back(label);
  }
  assert(tasks.size()==32);
  vector<int> widths={128,64,32,8,256};
  map<pair<int,int>,Intervals> models;
  for(int e:{1,2})for(int k:widths)models.emplace(make_pair(e,k),Intervals(k,.5*e));
  const auto &cache=models; double required=critical();
  cout<<"seed,key,quota,eps,policy,k,G,B,cpu_s,cells,validated"<<endl;
  bool check=argc>1;
  #pragma omp parallel for schedule(dynamic,1)
  for(int idx=0;idx<32;idx++){
    const Run &task=tasks[idx];
    if(check && idx!=0 && idx!=31)continue;
    for(int a=0;a<3;a++){
      double start=cpu();
      string name=a==0?"Fixed":a==1?"Nested":"Binary";
      int e=lround(2*task.eps);
      const auto [best,cells]=choose_width(task,widths,a,e,cache,required);
      double elapsed=cpu()-start;
      if(check){
        tuple<int,int,int> brute{33,0,0};
        for(int k:widths){
          if(!a && k!=128)continue;
          auto c=task.centers(k); double p[33]={};
          for(int i=0;i<512;i++)task.block(i,c,cache.at({e,k}),32,a==2,false,p);
          for(int j=1;j<=32;++j)if(p[j]>=required)brute=min(brute,make_tuple(j,k*int(c.size()),k));
        }
        assert(best==brute);
      }
      auto [B,rows,k]=best; double rate=-1;
      if(B<=32){
        auto c=task.centers(k);double p[33]={};
        for(int i=0;i<2048;i++)task.block(i,c,cache.at({e,k}),B,a==2,true,p);
        rate=p[B]/2048;
      }
      #pragma omp critical
      cout<<setprecision(15)<<task.id<<','<<names[idx]<<','<<task.R<<','<<task.eps<<','<<name<<','<<k<<','<<(k?rows/k:0)<<','<<B<<','<<elapsed<<','<<cells<<','<<rate<<endl;
    }
  }
}
