// Single-core setup and scoring microbenchmark, independent of SQL.
// Masses are computed in long double for a timing comparison. For a
// fixed-point reference calculation see interval_caps.py.
#include "legacy.hpp"
#include <sys/resource.h>
using Clock=chrono::steady_clock;
static double elapsed(Clock::time_point start){
    return chrono::duration<double>(Clock::now()-start).count();
}
struct Table:Intervals{
    vector<long double> binom;
    Table(int width,bool sweep):Intervals(1,.5){
        k=width;binom.resize(k+1);
        cap.assign((k+2)*(k+2),0.);
        binom[k/2]=1;
        for(int i=k/2;i>0;--i)binom[i-1]=binom[i]*i/(k-i+1);
        for(int i=k/2;i<k;++i)binom[i+1]=binom[i]*(k-i)/(i+1);
        vector<long double> left(k+1),right(k+1),decay(k+2),den(k+1);
        decay[0]=1;
        for(int i=1;i<=k+1;i++)decay[i]=decay[i-1]*expl(-.5L);
        for(int i=0;i<=k;i++)left[i]=binom[i]+(i?decay[1]*left[i-1]:0);
        for(int i=k;i>=0;i--)right[i]=binom[i]+(i<k?decay[1]*right[i+1]:0);
        for(int i=0;i<=k;i++)den[i]=left[i]+right[i]-binom[i];
        for(int l=0;l<=k;l++){
            int peak=l;
            for(int r=l+1;r<=k+1;r++){
                auto outside=[&](int i){
                    long double a=l?left[l-1]*decay[i-l+1]:0;
                    long double b=r<=k?right[r]*decay[r-i]:0;
                    return (a+b)/den[i];
                };
                if(sweep){while(peak+1<r && outside(peak+1)<outside(peak))peak++;}
                else {peak=l;for(int j=l+1;j<r;j++)if(outside(j)<outside(peak))peak=j;}
                cap[l*(k+2)+r]=min(1.,double(max(0.L,1-outside(peak)))+3e-12);
            }
        }
    }
    int add(const vector<long long>& c,long long y,int j,Prob& ref)const{
        vector<double> p(k+2,0.);
        long double best=-1e30L;
        for(int i=0;i<=k;i++)best=max(best,logl(binom[i])-abs(y-c[i])/8192.L);
        for(int i=0;i<=k;i++)p[i+1]=p[i]+double(expl(logl(binom[i])-abs(y-c[i])/8192.L-best));
        for(double& d:p)d/=p.back();
        Interval all{0,k+1,0,1.,1.};
        vector<Interval> v;
        split({-1,-1,0,0.,0.},all,p.data(),1,v);v.push_back(all);
        int w=72,obs=-100;double q=0,post=0;Law law;
        for(auto t:v){
            w=clamp(int(nearbyint(12*log(max(1e-140,t.p-post)/(t.q-q)))),-72,w);
            if(obs==-100&&t.l<=j&&j<t.h)obs=w;
            if(law.size()&&law.back().first==w)law.back().second+=t.q-q;
            else law.push_back({w,t.q-q});
            q=t.q;post=t.p;
        }
        assert(obs>=-72);ref.convolve(law);return obs;
    }
};
int main(int argc,char** argv){
    assert(argc==5);
    int k=stoi(argv[1]),g=stoi(argv[2]),iter=stoi(argv[3]),n=stoi(argv[4]);
    assert(k>=1 && k<=2048 && g>0 && n>=1);
    auto t=Clock::now();Table a(k,false);double slow=elapsed(t);
    t=Clock::now();Table b(k,true);double fast=elapsed(t);
    for(size_t i=0;i<a.cap.size();i++)assert(abs(a.cap[i]-b.cap[i])<2e-11);
    // Free the comparison table before online scoring.
    a.cap.clear();a.cap.shrink_to_fit();
    mt19937_64 gen(721050+iter);binomial_distribution<int> sample(k,.5);
    geometric_distribution<long long> geom(-expm1(-1./8192));
    vector<vector<long long>> c(g,vector<long long>(k+1));
    for(int i=0;i<g;i++)for(int j=0;j<=k;j++){
        long long h=4096-(g==1?0:(1024*i+g-2)/(g-1))-k+j;
        c[i][j]=h*h;
    }
    vector<int> x(n*8*g);vector<long long> y(x.size());
    for(size_t i=0;i<x.size();i++){
        x[i]=sample(gen);y[i]=c[i%g][x[i]]+geom(gen);y[i]-=geom(gen);
    }
    double sum=0;t=Clock::now();
    for(int i=0;i<n;i++){
        Prob ref;int v=0;
        for(int j=0;j<8*g;j++){
            int h=i*8*g+j;
            v+=b.add(c[j%g],y[h],x[h],ref);
        }
        auto [cut,tie]=ref.threshold();sum+=v>cut?1:v==cut?tie:0;
    }
    double ms=elapsed(t)*1000/n;assert(sum>=0&&sum<=n);
    rusage mem{};getrusage(RUSAGE_SELF,&mem);
    cout<<setprecision(10)<<slow<<","<<fast<<","<<ms<<","<<mem.ru_maxrss/1024.<<"\n";
}
