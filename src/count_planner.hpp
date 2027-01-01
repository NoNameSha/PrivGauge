// Search over a caller-supplied set of widths for a square-count experiment.
#pragma once
#include "legacy.hpp"
// Single-thread CPU time per policy. Different tasks may run concurrently.
inline double cpu(){
  timespec x;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&x);
  return x.tv_sec+x.tv_nsec*1e-9;
}
inline double critical(){
  double a=.8,b=.999;
  for(int i=0;i<70;i++){
    double m=(a+b)/2;
    if(512*(m*log(m/.8)+(1-m)*log((1-m)/.2))<log(2560/.05))a=m;
    else b=m;
  }
  return 512*b;
}
struct Run {
  int id,R; double eps; vector<long long> ms;
  vector<vector<long long>> centers(int k)const{
    vector<vector<long long>> c;
    for(auto m:ms)if(m>=k && int(c.size())<R/k){
      c.emplace_back(k+1);
      for(int j=0;j<=k;++j)c.back()[j]=(m-k+j)*(m-k+j);
    }
    return c;
  }
  void block(int n,const vector<vector<long long>>& c,const Intervals &model,int endB,
             bool binary,bool live,double* sum)const{
    int k=model.k;
    auto stream=(live?0x6821000000000000ULL:0x5371000000000000ULL) ^
      (uint64_t(id)<<24) ^ (uint64_t(k)<<12) ^ uint64_t(n);
    mt19937_64 gen(stream);
    double s=ms.front()/eps;
    geometric_distribution<long long> geom(-expm1(-1./s));
    array<Prob,4> ref; array<int,4> obs{}; Prob pred;
    int d=binary?0:3;
    for(int b=1;b<=endB;b++){
      for(const auto &v:c){
        int j=0;
        for(int u=k;u>0;u-=64){
          auto x=gen();
          j+=__builtin_popcountll(u<64?x&((1ULL<<u)-1):x);
        }
        auto y=v[j]+geom(gen); y-=geom(gen);
        model.score(v,y,s,j,ref,obs,!binary,live?nullptr:&pred,binary);
      }
      if(!live || b==endB){
        auto [cut,coin]=ref[d].threshold();
        sum[b]+=live?(obs[d]==cut?coin:double(obs[d]>cut)):pred.reject(cut,coin);
      }
    }
    ref[d].check();pred.check();
  }
};

using IntervalCache=map<pair<int,int>,Intervals>;
// Policy 0 fixes k=128, 1 uses Nested and 2 uses a single interval.
// The ranking breaks budget ties by rows varied and then by width.
inline pair<tuple<int,int,int>,long long> choose_width(
    const Run& task,const vector<int>& widths,int a,int e,
    const IntervalCache& cache,double required) {
  tuple<int,int,int> best{33,0,0}; long long cells=0;
  for(int stage:{8,16,32}){
    for(int k:widths){
      if(a==0 && k!=128)continue;
      auto c=task.centers(k); int G=c.size();
      if(!G)continue;
      auto &model=cache.at({e,k});
      auto rank=[&](int t){return make_tuple(t,k*G,k);};
      vector<int> open;
      for(int t=(stage==8?1:stage/2+1);t<=stage;t++)if(rank(t)<best)open.push_back(t);
      double sum[33]={};
      for(int i=0;i<512 && !open.empty();i+=16){
        int h=open.back();
        for(int n=i;n<i+16;n++)task.block(n,c,model,h,a==2,false,sum);
        cells+=16*h*G;
        vector<int> next;
        for(int t:open){
          if(rank(t)>=best)continue;
          if(sum[t]>=required)best=rank(t);
          else if(sum[t]+512-(i+16)>=required)next.push_back(t);
        }
        open.swap(next);
      }
    }
    if(get<0>(best)<=stage)break;
  }
  return {best,cells};
}
