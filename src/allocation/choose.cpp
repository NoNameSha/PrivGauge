#include "../count_planner.hpp"
#include <omp.h>
const int rowsFixed=51200, slots=64, GMAX=128;
vector<long long> catalog(bool limit){
  vector<long long> all;
  int total=0;
  for(int j=0;j<GMAX;j++){
    int size=(j<64?512:288);
    bool eligible=(!limit || j<4 || j>=64);
    if (eligible && 2*size-1>512) all.push_back(size);
    total+=size;
  }
  sort(all.rbegin(),all.rend());
  assert(total==rowsFixed && all.size()>=slots);
  return all;
}
int main(int argc,char** argv){
  assert(argc==2);
  const int repetitions=stoi(argv[1]);
  double required=critical();
  vector<int> original={128,64,32,8,256},grid;
  for(int k=slots;k>=1;--k)if(slots%k==0)grid.push_back(k);
  assert(grid.size()==7);
  int e=1;
  const int a=1;
  map<pair<int,int>,Intervals> models;
  for(int k:grid)models.emplace(make_pair(e,k),Intervals(k,.5));
  const auto& cache=models;
  ofstream verification("out/independent_pilot_scan.csv");
  verification<<"scenario,width,groups,calls,model_power,critical_power,eligible\n";
  cout<<"trial,scenario,seed,grid,G,k,planned_B,cells,brute_match\n";
  cerr<<setprecision(12)<<"threshold "<< required/512. <<" n=512 H=32\n";
  #pragma omp parallel for schedule(dynamic,1)
  for(int idx=0;idx<repetitions*2;idx++){
    string type=(idx%2?"B":"A");
    const Run task{710000+idx,slots,0.5,catalog(idx%2)};
    for(int f=0;f<2;f++){
      const auto& widths=f?grid:original;
      const auto [best,cells]=choose_width(task,widths,a,e,cache,required);

      bool check=idx<2;
      // Compare the staged decision with a complete unpruned pilot pass.
      if(check){
        tuple<int,int,int> brute{33,0,0};
        for(int k:widths){
          const auto c=task.centers(k);
          if(c.empty()) continue;
          double p[33]={};
          for(int i=0;i<512;i++)task.block(i,c,cache.at({e,k}),32,false,false,p);
          assert(int(c.size())*k==slots);
          for(int t=1;t<=32;++t){
            if(p[t]>=required) brute=min(brute,make_tuple(t,k*int(c.size()),k));
            if(f){
              #pragma omp critical
              verification<<type<<','<<k<<','<<c.size()<<','<<t<<','<<setprecision(14)
                          <<p[t]/512.<<','<<required/512.<<','<<(p[t]>=required)<<'\n';
            }
          }
        }
        assert(best==brute);
      }
      auto [B,used,k]=best;
      assert(B<=32 && used==slots && k>=1);
      #pragma omp critical
      cout<<(idx/2+1)<<','<<type<<','<<task.id<<','<<(f?"full":"default")<<','<<used/k<<','<<k<<','<<B<<','<<cells<<','<<(check?"yes":"na")<<endl;
    }
  }
  return 0;
}
