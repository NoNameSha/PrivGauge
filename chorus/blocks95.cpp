#include "score93.hpp"
extern "C" void weight_eval(int n,int k,int B,const double *y, const unsigned char*x,double *dest){
    Intervals scores(k,1.);
    vector<double> centers(k+1);for(int j=0;j<=k;j++)centers[j]=.5*16+(16-k+j)*(151./102.);
#pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<n;i++){
        array<Prob,4> ref;array<int,4> obs{};
        for(int b=0;b<B;b++){
            long a=long(i)*B+b;
            assert(x[a]<=k && isfinite(y[a]));
            auto z=clamp(y[a],centers.front(),centers.back());
            scores.score(centers,z,1.,int(x[a]),ref,obs,true);
            scores.score(centers,z,1.,int(x[a]),ref,obs,false,nullptr,true);
            for(int t=0;t<2;t++){
                int d=(t==0?3:0);
                auto [c,q]=ref[d].threshold(.01);
                dest[2*a+t]=obs[d]==c?q:double(obs[d]>c);
            }
        }
        ref[3].check();ref[0].check();
    }
}
