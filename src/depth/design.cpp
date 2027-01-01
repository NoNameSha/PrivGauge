#include "scores.hpp"
const int N=4096,B=32;
struct Cache{ Law ref; array<Law,12> truth; };
struct Group{
  vector<long long> centers,dual;
  vector<Cache> table;
};
void add(Law& law,int w,double m){
  if(m<=0)return;
  if(!law.empty() && law.back().first==w)law.back().second+=m;
  else law.emplace_back(w,m);
}
int main(){
  int seed=447000;
  cout<<"key,arm,interval_setup_cpu_s,scoring_cpu_s"<<endl;
  for(string name:{"Beijing","Retail"}){
    ++seed;
    vector<double> out(N*B*4);
    for(int arm=0;arm<4;arm++){
      ifstream in(name+to_string(arm)+".grid"); int G; double s;
      in>>s>>G; assert(in && G>0);
      vector<Group> groups(G);
      for(auto &g:groups){
        g.centers.resize(12);
        for(auto &c:g.centers)in>>c;
        if(!arm){
          for(int j=0;j<=6;++j)g.dual.push_back(g.centers[j==6?11:2*j]);
          continue;
        }
        int m; in>>m; g.table.resize(m+1);
        for(auto &p:g.table){
          int n; in>>n;
          for(int i=0;i<n;++i){
            int w,q; in>>w>>q; add(p.ref,w,ldexp(q,-24));
            for(auto &a:p.truth){int d; in>>d; add(a,w,ldexp(d,-24));}
          }
          auto sum=[](const Law& a){double v=0;for(auto [w,r]:a)v+=r;return v;};
          assert(in && sum(p.ref)==1);
          for(auto &x:p.truth)assert(sum(x)==1);
        }
      }
      mt19937_64 rng(seed); geometric_distribution<long long> geom(-expm1(-1./s));
      vector<pair<int,long long>> draws(N*B*G);
      for(auto &it:draws){
        int bits=rng()&63;
        int idx=2*__builtin_popcount(bits&31)+(bits>>5);
        long long e=geom(rng); e-=geom(rng); it={idx,e};
      }
      auto start=clock();
      unique_ptr<Intervals> model;
      if(!arm) model=make_unique<Intervals>(6,.5);
      auto t=clock();
      for(int n=0;n<N;n++){
        array<Prob,4> ref; array<int,4> obs{};
        Prob alt;
        for(int b=0;b<B;b++){
          for(int j=0;j<G;++j){
            const auto& g=groups[j];
            auto [idx,e]=draws[(n*B+b)*G+j]; auto y=g.centers[idx]+e;
            if(!arm){
              model->score(g.dual,y,s,idx/2+idx%2,ref,obs,true);
            }else{
              int m=int(g.table.size())-1;
              auto a=g.centers.front(),h=g.centers.back();
              int u=clamp(int(llround(double(y-a)*m/(h-a))),0,m);
              auto &p=g.table[u]; ref[3].convolve(p.ref);
              alt.convolve(p.truth[idx]);
            }
          }
          auto [c,tie]=ref[3].threshold();
          out[(n*B+b)*4+arm]=arm?alt.reject(c,tie):(obs[3]==c?tie:double(obs[3]>c));
        }
        ref[3].check(); alt.check();
      }
      cout<<name<<','<<arm<<','<<double(t-start)/CLOCKS_PER_SEC<<','<<double(clock()-t)/CLOCKS_PER_SEC<<endl;
    }
    ofstream f(name+".bin",ios::binary);
    f.write(reinterpret_cast<char*>(out.data()),out.size()*sizeof(double));
  }
}
