#pragma once
#include <bits/stdc++.h>
using namespace std;
using Law=vector<pair<int,double>>;
struct Prob {
  int base=0;
  vector<double> p{1.0},scratch;
  void convolve(const Law &w){
    int lo=w.front().first,hi=lo;
    for(auto [v,m]:w)lo=min(lo,v),hi=max(hi,v);
    base+=lo;
    if(hi==lo) return;
    scratch.assign(p.size()+hi-lo,0.);
    for(auto [v,m]:w){
      double *out=scratch.data()+(v-lo);
      for(size_t i=0;i<p.size();++i)out[i]+=p[i]*m;
    }
    int a=0,b=(int)scratch.size()-1;
    while(a<b && scratch[a]<1e-24)++a;
    while(a<b && scratch[b]<1e-24)--b;
    p.assign(scratch.begin()+a,scratch.begin()+b+1); base+=a;
  }
  pair<int,double> threshold(double a=.05) const{
    for(int i=int(p.size())-1;i>=0;--i){
      if(p[i]>a)return {base+i,a/p[i]};
      a-=p[i];
    }
    throw runtime_error("empty reference");
  }
  double reject(int c,double tie) const{
    int i=c-base;
    if(i<0)return 1;
    if(i>=int(p.size()))return 0;
    return clamp(accumulate(p.begin()+i+1,p.end(),tie*p[i]),0.,1.);
  }
  void check() const{assert(abs(accumulate(p.begin(),p.end(),0.)-1)<1e-9);}
};
struct Interval { int l,h,d; double q,p; };

// For the two transformed models return the mass in the specified integer window.
// Width cancels on normalization for the convolution with uniform jitter.
static inline double m93lik(double diff,double scale,int rule,double h){
    if(!rule)return exp(-abs(diff)/scale);
    double lo=diff-h, hi=diff+h-(rule==1);
    double r=exp(-1./scale);
    if(lo>=0||hi<=0){
      double a=lo>=0 ? lo:-hi;
      return exp(-a/scale)*(-expm1(-(hi-lo+1)/scale))/(1+r);
    }
    return 1-(exp((lo-1)/scale)+exp(-(hi+1)/scale))/(1+r);
}
struct Intervals {
  int k;
  double eps;
  vector<double> prior,cap;
  Intervals(int K,double E):k(K),eps(E),prior(k+1),cap((k+2)*(k+2)){
    prior[0]=ldexp(1.,-k);
    for(int j=0;j<k;j++)prior[j+1]=prior[j]*(k-j)/(j+1);
    for(int v=0;v<=k;++v){
      vector<long double> P(k+2);
      for(int j=0;j<=k;++j)P[j+1]=P[j]+prior[j]*expl(-eps*abs(j-v));
      for(int l=0;l<=v;++l)for(int h=v+1;h<=k+1;++h)
        cap[l*(k+2)+h]=max(cap[l*(k+2)+h],min(1.,double((P[h]-P[l])/P.back())+3e-12));
    }
  }
  void split(Interval a,Interval b,const double* P,int d,vector<Interval>& items)const{
    if(b.h-b.l<=1 || b.q-a.q<1e-12)return;
    double t=(b.p-a.p)/(b.q-a.q),best=1e-8;
    Interval next{};
    for(int l=b.l;l<=(a.l<0?b.h-1:a.l);++l){
      const double *Q=&cap[l*(k+2)];
      for(int h=(a.l<0?l+1:a.h);h<=b.h;++h){
        double q=Q[h],p=P[h]-P[l],gain=p-a.p-t*(q-a.q);
        if(gain>best && q>a.q+1e-13 && q<b.q-1e-13){best=gain;next={l,h,d,q,p};}
      }
    }
    if(!next.h)return;
    split(a,next,P,d+1,items); items.push_back(next); split(next,b,P,d+1,items);
  }
  // Columns in output are Binary, depth 1, depth 2, unlimited.

  struct Cell {
    int8_t points[129]; Law ref;
  };
  void build(const vector<double>& c, double y, double s, int rule, double rad, Cell &saved)const{
    assert(k==128);
    double P[130]={};
    for (int i=0;i<=k;++i) P[i+1]=P[i]+prior[i]*m93lik(y-c[i],s,rule,rad);
    assert(P[k+1]>0);
    for (int i=1;i<=k+1;++i)P[i]/=P[k+1];
    Interval a{-1,-1,0,0,0},b{0,k+1,0,1,1};
    vector<Interval> items;
    split(a,b,P,1,items);items.push_back(b);
    int prev=72, l=-1,h=-1;double q=0,p=0;
    for (const auto &v:items){
        int w=clamp(int(nearbyint(12*log(max(v.p-p,1e-140)/(v.q-q)))),-72,prev);
        if(l<0){fill(saved.points+v.l,saved.points+v.h,w);}
        else{
          assert(v.l<=l && h<=v.h);
          fill(saved.points+v.l,saved.points+l,w);
          fill(saved.points+h,saved.points+v.h,w);
        }
        auto &mass=saved.ref;
        if(!mass.empty() && mass.back().first==w)mass.back().second+=v.q-q;
        else mass.emplace_back(w,v.q-q);
        prev=w;q=v.q;p=v.p;l=v.l;h=v.h;
    }
    assert(q==1 && l==0 && h==k+1);
  }
};
using Cell=Intervals::Cell;
struct GroupCache {
   int lo,hi;
   vector<unique_ptr<Cell>> entries;
};
static vector<GroupCache> memo;
static vector<int> belongs;
extern "C" void reset_cache(){
    memo.clear();belongs.clear();
}
extern "C" void run_custom(int k,int n,int b,int g,const double* c,const double* scales,int rule,double radius,double e,double a,
                           const double* y,const int* truth,double* res){
    Intervals scores(k,e);
    vector<vector<double>> centers;
    for(int j=0;j<g;++j)centers.emplace_back(c+j*(k+1),c+(j+1)*(k+1));
    if(memo.empty()){
        for(int j=0;j<g;j++){
            int u=0;
            for(;u<j;u++)if(centers[u]==centers[j] && scales[u]==scales[j])break;
            if(u<j){belongs.push_back(belongs[u]);continue;}
            belongs.push_back(memo.size());
            memo.emplace_back(); auto& z=memo.back();
            z.lo=(int)centers[j][0]-(int)(radius*3);
            z.hi=(int)centers[j][k]+(int)(radius*3);
            z.entries.resize(z.hi-z.lo+1);
        }
    }
    for(int i=0;i<n;++i){
        int sum=0;Prob w;
        for(int t=0;t<b;++t){
            for(int l=0;l<g;++l){
                long v=((long)i*b+t)*g+l;
                int j=truth[v]; auto &c=memo[belongs[l]];
                assert(isfinite(y[v]) && y[v]==floor(y[v]) && j>=0 && j<=k);
                int64_t iy=int64_t(y[v])-c.lo;
                Cell single;Cell* ent=&single;
                if(iy>=0 && iy<(int64_t)c.entries.size()){
                    auto &p=c.entries[iy];
                    if(!p){
                        p=make_unique<Cell>();
                        scores.build(centers[l],y[v],scales[l],rule,radius,*p);
                    }
                    ent=p.get();
                }else scores.build(centers[l],y[v],scales[l],rule,radius,*ent);
                sum+=ent->points[j];
                w.convolve(ent->ref);
            }
            auto [cut,p]=w.threshold(a);
            res[(i*b+t)*2]=sum==cut?p:double(sum>cut);
            auto [cut2,p2]=w.threshold(a/2); res[(i*b+t)*2+1]=sum==cut2?p2:double(sum>cut2);
        }
        w.check();
    }
}
extern "C" double point93(double d,double s,int f,double h){return m93lik(d,s,f,h);}
