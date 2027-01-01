#include "scores.hpp"
const int N=2048, B=32;
int main(){
  int seed,R,F,G; string key; double eps;
  while(cin>>seed>>key>>R>>eps>>F>>G){
    vector<vector<long long>> c(G,vector<long long>(129));
    long long M=0;
    for(auto &v:c){
      long long m; cin>>m; M=max(M,m);
      for(int j=0;j<=128;++j)v[j]=(m-128+j)*(m-128+j);
    }
    const double s=M/eps;
    const Intervals model(128,eps);
    vector<double> out(N*B*4);
    #pragma omp parallel for schedule(dynamic,4)
    for(int n=0;n<N;++n){
      mt19937_64 rng((uint64_t(seed)<<32)+n);
      geometric_distribution<long long> geom(-expm1(-1./s));
      array<Prob,4> ref; array<int,4> obs{};
      for(int b=0;b<B;++b){
        for(const auto &v:c){
          int j=__builtin_popcountll(rng()); j+=__builtin_popcountll(rng());
          auto y=v[j]+geom(rng); y-=geom(rng);
          model.score(v,y,s,j,ref,obs);
        }
        for(int d=0;d<4;++d){
          auto [c0,tie]=ref[d].threshold();
          out[(n*B+b)*4+d]=obs[d]==c0?tie:double(obs[d]>c0);
          if(b==B-1)ref[d].check();
        }
      }
    }
    ofstream f(to_string(seed)+".bin",ios::binary);
    f.write(reinterpret_cast<char*>(out.data()),out.size()*sizeof(double));
    cout<<seed<<' '<<key<<' '<<R<<' '<<eps<<' '<<F<<' '<<G<<endl;
  }
}
