// Diagnostic on a fixed subset. Use ordinary floating-point convolution for the conversion arm.
#include "legacy.hpp"
int main(){
    ios::sync_with_stdio(false); cin.tie(nullptr);
    double rho,sigma; int n,G;
    if(!(cin>>rho>>sigma>>n>>G) || !(rho>0 && sigma>0 && n>0 && G>0))return 2;
    constexpr int k=128,B=16;
    constexpr double delta=1e-6;
    double eps=rho+2*sqrt(rho*log(1./delta));
    Intervals model(k,eps);
    vector<long long> cap(G);
    for(auto &x:cap){cin>>x;assert(x>=k);}
    double L=4./k+expm1(2*rho),t=1.5*sqrt(L),kappa=1.25*sqrt(L);
    cout<<setprecision(16);
    for(int i=0;i<n;++i){
        double prod=1.;int got=0;
        Prob ref;
        for(int b=1;b<=B;++b){
            double ez=0;
            for(int g=0;g<G;++g){
                int j;long long y;cin>>j>>y;
                assert(cin && j>=0 && j<=k);
                vector<double> cum(k+2,0);
                double mean=0;
                for(int a=0;a<=k;++a){
                    long long h=cap[g]-k+a;
                    double z=double(y-h*h)/sigma;
                    double w=model.prior[a]*exp(-.5*z*z);
                    cum[a+1]=cum[a]+w;mean+=a*w;
                }
                assert(cum.back()>0);mean/=cum.back();
                for(int a=1;a<=k+1;++a)cum[a]/=cum.back();
                auto u=[&](int a){return tanh(kappa*(a-mean));};
                double p=double(j)/k;
                double s=(1-p)*(u(j+1)-u(j))+p*(u(j)-u(j-1));
                ez+=(2*t*s+t*t*(1-u(j)*u(j)))/(L+t*t);
                vector<Interval> chain;
                Interval full{0,k+1,0,1,1};
                model.split({-1,-1,0,0,0},full,cum.data(),1,chain);
                chain.push_back(full);
                int w=72;double x=0,q=0;bool scored=false;
                Law law;
                for(auto a:chain){
                    int v=clamp(int(nearbyint(12*log(max(1.e-140,a.p-x)/(a.q-q)))),-72,w);
                    if(!scored && j>=a.l && j<a.h){got+=v;scored=true;}
                    if(!law.empty() && law.back().first==v)law.back().second+=a.q-q;
                    else law.push_back({v,a.q-q});
                    w=v;x=a.p;q=a.q;
                }
                assert(scored);ref.convolve(law);
            }
            prod*=ez/G;
            if(b==8||b==16){
                double alpha=.05-double(b*G*k)*delta/(1+exp(eps)),conv=0;
                if(alpha>0){ref.check();auto [c,r]=ref.threshold(alpha);conv=got>c?1.:(got<c?0.:r);}
                cout<<i<<','<<b<<','<<conv<<','<<min(1.,.05*prod)<<'\n';
            }
        }
    }
}
