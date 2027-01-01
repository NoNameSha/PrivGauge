// Nonnegative, directed integer convolution at denominator 10^12.
#include <cassert>
#include <cstdint>
#include <vector>
using I=uint64_t;
using A=__uint128_t;
constexpr I D=1000000000000ULL;
extern "C" void times91(I* out,int n,int m,const I* p,const I* q,int up){
  assert(n>0 && m>0 && n+m<200000);
  std::vector<A> temp(n+m-1,0);
  for(int i=0;i<n;++i){
     assert(p[i]<2*D);
     if(!p[i])continue;
     for(int j=0;j<m;++j)temp[i+j]+=A(p[i])*q[j];
  }
  for(int i=0;i<n+m-1;++i){
    A z=(temp[i]+(up?D-1:0))/D;
    assert(z<2*D);
    out[i]=(I)z;
  }
}

