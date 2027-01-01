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
  void score(const vector<double>& c,double y,double s, int j, array<Prob,4>& ref,array<int,4>& obs,bool full_only=false,Prob* forecast=nullptr,bool binary_only=false,int rule=0,double radius=0)const{
    double P[258]={}, modeMass=0; int mode=0;
    for(int i=0;i<=k;++i){
      double w=prior[i]*m93lik(y-c[i],s,rule,radius);
      P[i+1]=P[i]+w;
      if(w>modeMass)modeMass=w,mode=i;
    }
    assert(P[k+1]>0);
    for(int i=1;i<=k+1;++i)P[i]/=P[k+1];
    double best=0;
    Interval a{-1,-1,0,0,0},b{0,k+1,0,1,1},win{};
    if(!full_only)for(int w=1;w<=min(7,k+1);++w)for(int l=max(0,mode+1-w);l<=min(mode,k+1-w);++l){
      int h=l+w;
      double p=P[h]-P[l],q=cap[l*(k+2)+h];
      if(p>q){
        double diff=sqrt(p*(1-q))-sqrt(q*(1-p));
        if(diff*diff>best){win={l,h,0,q,p};best=diff*diff;}
      }
    }
    if(best>0){
      int w=max(1,int(nearbyint(16*log(win.p*(1-win.q)/(win.q*(1-win.p))))));
      ref[0].convolve({{w,win.q},{0,1-win.q}});
      if(forecast && binary_only)forecast->convolve({{w,win.p},{0,1-win.p}});
      if(win.l<=j && j<win.h)obs[0]+=w;
    }
    if(binary_only)return;
    vector<Interval> items;
    split(a,b,P,1,items);
    items.push_back(b);
    for(int d=full_only?3:1;d<=3;d++){
      Law mass,model; int prev=72; double q=0,p=0; bool seen=false;
      for(const auto &v:items){
        if(d<3 && v.d>d)continue;
        int w=clamp(int(nearbyint(12*log(max(v.p-p,1e-140)/(v.q-q)))),-72,prev);
        if(!seen && v.l<=j && j<v.h){obs[d]+=w;seen=true;}
        if(!mass.empty() && mass.back().first==w)mass.back().second+=v.q-q;
        else mass.emplace_back(w,v.q-q);
        if(forecast && d==3){
          if(!model.empty() && model.back().first==w)model.back().second+=v.p-p;
          else model.emplace_back(w,v.p-p);
        }
        prev=w;q=v.q;p=v.p;
      }
      assert(seen && q==1); ref[d].convolve(mass);
      if(forecast && d==3)forecast->convolve(model);
    }
  }
};
