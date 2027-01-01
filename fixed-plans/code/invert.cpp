// Timed, one method per process. Reuse the primary study routines verbatim.
#include "core_bench.hpp"
namespace {
constexpr int H=55;
vector<vector<Group>> grid;
vector<Group> plain;
vector<Intervals> icap;
int k,G,mode;
double s;
}
extern "C" void prepare(int method, int width, int ng, double scale, const char *path) {
    k=width; G=ng; mode=method; s=scale;
    ifstream in(path); assert(in);
    if(mode==0){
        grid.resize(H);
        for(auto &gs:grid){
            gs.resize(G);
            for(auto &a:gs) a.load(in,k,true);
        }
    }else{
        plain.resize(G);
        for(auto &a:plain)a.load(in,k,false);
        if(mode==1) {
            icap.reserve(H);
            for(int h=0;h<H;h++) icap.emplace_back(k,(2*h+2)/100.);
        }
    }
    string line; assert(!(in>>line));
}
// One budget only. The conditional decision is integrated with a common uniform.
extern "C" double invert(int B, uint64_t seed, const long long *y, const uint8_t *x,
                         const int *cut, const double *tie, double *r, int check_prefix){
    double L=0,inc=1;
    vector<Prediction> preds;
    vector<int> ids;
    const int ng=B*G;
    for(int z=0;z<ng;z++){
        auto t=x+z*k;
        if(mode==2)preds.push_back(forecast(plain[z%G],y[z],s,t));
        else if(!mode){
            uint64_t mask=0;
            for(int i=0;i<k;i++)mask|=uint64_t(t[i])<<i;
            ids.push_back(grid[0][z%G].id(mask));
        }else ids.push_back(accumulate(t,t+k,0));
    }
    for(int h=0;h<H;h++){
        double dec=-1;
        if(!mode) {
            IntegerLaw u,v;
            for(int z=0;z<ng;z++){
                auto& a=grid[h][z%G]; auto& points=a.grid[0];
                double f=clamp(double(y[z]-a.center.front())/(a.center.back()-a.center.front()),0.,1.);
                const auto& p=points.at(lround(f*(points.size()-1)));
                u.convolve(p.cap);
                v.convolve(p.conditional[ids[z]],false);
            }
            dec=v.power(u.cutoff());
        }else if(mode==1){
            if(k==128){
                array<Prob,4> refs;array<int,4> obs{};
                for(int z=0;z<ng;z++){
                    const auto& a=plain[z%G];
                    icap[h].score(a.center,clamp(y[z],a.center.front(),a.center.back()),s,ids[z],refs,obs,true);
                }
                dec=decide(refs[3],obs[3]);
            }else{
                Prob ref;int obs=0;
                for(int z=0;z<ng;z++)obs+=pooled(icap[h],plain[z%G],y[z],s,ids[z],ref);
                dec=decide(ref,obs);
            }
        }else{
            mt19937_64 rng(seed);
            auto c=cut+h*(ng*k+1);auto t=tie+h*(ng*k+1);
            auto p=1./(1.+exp(-(2*h+2)/100.));
            // For verification only: reproduce tie draws spent on earlier prefixes.
            if(check_prefix)for(int m=1;m<B;m++) {
                vector<Prediction> pre(preds.begin(),preds.begin()+m*G);
                adaptive(pre,x,k,p,c,t,rng);
            }
            dec=adaptive(preds,x,k,p,c,t,rng);
        }
        assert(dec>=0 && dec<=1.000000001);
        r[h]=dec; inc=min(inc,dec); L+=.02*inc;
    }
    return L;
}
