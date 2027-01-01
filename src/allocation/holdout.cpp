// Fixed catalogue experiment. Square counts with independent inclusion.
#include "../legacy.hpp"
#include <omp.h>
const int K=128,R=64,M=512,W=288,H=32;
const double eps=.5;
constexpr int N=64*(M+W);
const uint64_t master=0x390882f5dc778604ULL;
const int BIG[]={64,4};
struct Plan {
  int large,g,k,mix;
  vector<int> ix;
  vector<vector<long long>> centers;
  Plan(int big,int G):large(big),g(G),k(R/G),mix(min(big,G)) {
    assert(G*k==R);
    for(int s=0;s<G;s++) {
      int i=s<big?s:64+s-big;
      ix.push_back(i);
      int m=i<64?M:W;
      vector<long long> c;
      for(int j=0;j<=k;j++)c.push_back(1LL*(m-k+j)*(m-k+j));
      centers.push_back(move(c));
    }
  }
};
struct Draw { uint64_t mask; int z[2][K]; };
struct Run { float p[H]; };
uint64_t permute(uint64_t x){
  x+=0x9e3779b97f4a7c15ULL;
  x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
  x=(x^(x>>27))*0x94d049bb133111ebULL;
  return x^(x>>31);
}
int main(int argc,char** argv){
  assert(argc==4);
  int n=stoi(argv[1]),start=stoi(argv[2]);
  string dest=argv[3];
  vector<Intervals> models;
  map<int,int> where;
  vector<Plan> plans;
  for(int g=1;g<=64;g*=2) {
    where[R/g]=models.size();
    models.emplace_back(R/g,eps);
    // For G <= 4 the same groups are active in A and B. Reuse those draws.
    for(int q:BIG)if(q==64||q<g)plans.emplace_back(q,g);
  }
  const auto& lookup=where;
  int np=plans.size();
  vector<Run> results(n*np*2);
  long long checked=0;
  #pragma omp parallel for schedule(dynamic,8) reduction(+:checked)
  for(int i=0;i<n;++i){
    mt19937_64 rg(permute(master+start+i));
    geometric_distribution<int> z0(-expm1(-eps/M)),z1(-expm1(-eps/(2*M-1)));
    Draw D[H];
    for(auto &d:D){
      d.mask=rg();
      for(int a=0;a<K;a++){
        int x=z0(rg);d.z[0][a]=x-z0(rg);
        x=z1(rg);d.z[1][a]=x-z1(rg);
      }
    }
    for(int p=0;p<np;p++){
      const auto &plan=plans[p];int k=plan.k;
      const auto &model=models[lookup.at(k)];
      uint64_t mask=k==64?~0ULL:((1ULL<<k)-1);
      for(int ctrl=0;ctrl<2;ctrl++){
        array<Prob,4> ref;array<int,4> obs{};
        auto &run=results[(i*np+p)*2+ctrl];
        for(int b=0;b<H;b++){
          const auto &draw=D[b];
          int rows=N-R;
          for(int g=0;g<plan.g;++g){
            int j=__builtin_popcountll((draw.mask>>(g*k))&mask);
            rows+=j;
            const auto &c=plan.centers[g];
            long long y=c[j]+draw.z[ctrl][plan.ix[g]];
            model.score(c,clamp(y,c.front(),c.back()),M/eps,j,ref,obs,true);
          }
          assert(rows==N-R+__builtin_popcountll(draw.mask));
          ++checked;
          auto [cut,tie]=ref[3].threshold();
          run.p[b]=obs[3]==cut?tie:double(obs[3]>cut);
          assert(run.p[b]>=0 && run.p[b]<=1);
        }
        ref[3].check();
      }
    }
  }
  ofstream f(dest+".bin",ios::binary);
  f.write((char*)results.data(),results.size()*sizeof(Run));f.close();assert(f);
  ofstream h(dest+".txt");
  h<<n<<" "<<np<<" "<<H<<" "<<N<<" "<<R<<" "<<start<<" "<<checked<<"\n";
  for(auto& p:plans)h<<p.large<<" "<<p.g<<" "<<p.k<<" "<<p.mix<<"\n";
  cout<<"Complete trial_count="<<n<<" plans="<<np<<" seed_offset="<<start<<" paired_prefix_checks="<<checked<<endl;
}
