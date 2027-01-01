
#include "conservative.hpp"
extern "C" void score_model(int n, int k, int N, const double* report, const int* observed, double* prob, double* threshold) {
  Intervals score(k, 1.);
  vector<double> center(k+1);
  for(int j=0;j<=k;j++) center[j]=8.+(16-k+j)*(151./102.);
  #pragma omp parallel for schedule(static)
  for(int i=0;i<n;i++) {
    array<Prob,4> calc;
    array<int,4> realised{};
    for(int j=0;j<N;j++){
      int x=i*N+j;double y=clamp(report[x],center.front(),center.back());
      score.score(center,y,1.,observed[x],calc,realised,true);
    }
    calc[3].check();
    auto [cut, coin]=calc[3].threshold(.01);
    prob[i]=realised[3]==cut ? coin : double(realised[3]>cut);
    threshold[i]=calc[3].reject(cut,coin);
  }
}


extern "C" void get_caps(int k,double* out){
    Intervals t(k,1);
    for(int i=0;i<(k+2)*(k+2);i++)out[i]=t.cap[i];
}
