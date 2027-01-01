#include <cassert>
#include <cstdint>
using I=int64_t;
using A=__int128;
constexpr int K=129;
constexpr I D=1000000000000LL;
struct Layer{int l,h;I p,q;};
struct Solve{
  const I* q;
  I prefix[K+1]{};
  I* out;int n=0;
  void emit(Layer x){out[2*n]=x.q;out[2*n+1]=x.p;n++;}
  void split(Layer a,Layer b){
    if(b.h-b.l<=1||b.q-a.q<=1||b.p==a.p)return;
    Layer c{}; A best=0;
    for(int l=b.l;l<=(a.l<0?b.h-1:a.l);++l){
      for(int h=(a.l<0?l+1:a.h);h<=b.h;++h){
        I cap=q[l*(K+1)+h];if(cap<=a.q||cap>=b.q)continue;
        I p=prefix[h]-prefix[l];
        A val=A(p-a.p)*(b.q-a.q)-A(cap-a.q)*(b.p-a.p);
        if(val>best){c={l,h,p,cap};best=val;}
      }
    }
    if(!best)return;
    split(a,c);emit(c);split(c,b);
  }
};
extern "C" int grid91(const I* q,const I* row,I* out){
    Solve s{};s.q=q;s.out=out;
    for(int i=0;i<K;++i)s.prefix[i+1]=s.prefix[i]+row[i];
    Layer a{-1,-1,0,0},b{0,K,s.prefix[K],D};
    s.emit(a);s.split(a,b);s.emit(b);
    assert(s.n<=K+1);
    return s.n;
}
