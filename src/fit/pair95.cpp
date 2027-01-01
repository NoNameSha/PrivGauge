#include <bits/stdc++.h>
using namespace std;
static constexpr int K=128, H=2;
struct Table{double l[129][H],r[129][H];};
extern "C" void fit(int n,int B,int G,double S,const double*c,const double*y,uint8_t*chosen){
 double s[H],cons[H],pr[K+1];pr[0]=ldexp(1.,-K);
 for(int i=0;i<K;i++)pr[i+1]=pr[i]*(K-i)/(i+1);
 for(int l=0;l<H;l++){s[l]=S*(10+5*l)/10.;cons[l]=log(tanh(.5/s[l]));}
 vector<Table> A(G);
 for(int j=0;j<G;j++){
  const double *d=c+(K+1)*j;
  for(int l=0;l<H;l++){
   auto &T=A[j];T.l[0][l]=pr[0];T.r[K][l]=pr[K];
   for(int i=1;i<=K;i++)T.l[i][l]=pr[i]+T.l[i-1][l]*exp((d[i-1]-d[i])/s[l]);
   for(int i=K-1;i>=0;i--)T.r[i][l]=pr[i]+T.r[i+1][l]*exp((d[i]-d[i+1])/s[l]);
  }
 }
 for(int i=0;i<n;i++){
  double total[H]={};
  for(int t=0;t<B;t++){
   long id=long(i)*B+t;
   for(int j=0;j<G;j++){
    auto &T=A[j]; const double *d=c+(K+1)*j;double z=y[id*G+j];
    int a=upper_bound(d,d+K+1,z)-d;
    for(int l=0;l<H;l++){
     double w1= a>0? T.l[a-1][l]*exp((d[a-1]-z)/s[l]):0.;
     double w2= a<=K? T.r[a][l]*exp((z-d[a])/s[l]):0.;
     assert(w1+w2>0);
     total[l]+=cons[l]+log(w1+w2);
    }
   }
   chosen[id]=5+int(max_element(total,total+H)-total);
  }
 }
}
