// Nested. Only the center and report types change for continuous data.
#include "score93.hpp"
#pragma pack(push,1)
struct Entry { int64_t noise; uint8_t bit, total; };
#pragma pack(pop)
static_assert(sizeof(Entry)==10,"packed public data");
struct Prefix {
    array<Prob,4> ref; array<int,4> obs{};
    double current(double level, int index=3, bool randomized=true) const {
        auto [c,p]=ref[index].threshold(level);
        return (obs[index]==c ? (randomized?p:0.) : double(obs[index]>c));
    }
};
extern "C" void run_custom(int k,int n,int b,int g,const double* c,const double* scales,int rule,double radius,double e,double a,
                           const double* y,const int* truth,double* res){
    Intervals scores(k,e);
    vector<vector<double>> centers;
    for(int j=0;j<g;++j)centers.emplace_back(c+j*(k+1),c+(j+1)*(k+1));
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;++i){
        Prefix p;
        for(int t=0;t<b;++t){
            for(int l=0;l<g;++l){
                long v=((long)i*b+t)*g+l;
                assert(isfinite(y[v])&&truth[v]>=0&&truth[v]<=k);
                scores.score(centers[l],y[v],scales[l],truth[v],p.ref,p.obs,true,nullptr,false,rule,radius);
            }
            res[(i*b+t)*2]=p.current(a);
            res[(i*b+t)*2+1]=p.current(a,3,false);
        }
        p.ref[3].check();
    }
}

extern "C" double point93(double d, double s, int f, double h){return m93lik(d,s,f,h);}
