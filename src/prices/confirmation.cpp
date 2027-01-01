#include "directed.hpp"
void validate(string arm,int n,int seed,double s,const Grid& wn,const Grid& pool,const Grid& five) {
    mt19937_64 rng(seed),coins(seed+1000);
    geometric_distribution<long long> noise(-expm1(-1./s));
    Adaptive ascending(wn.center,62);
    ofstream file(arm+".vld",ios::binary);
    for(int i=0;i<n;i++) {
        Block draws;
        for(auto& draw:draws) {
            draw.bits=int(rng()&full);draw.noise=noise(rng);draw.noise-=noise(rng);
        }
        array<double,7> out;
        out[0]=directed(wn,draws);out[1]=directed(pool,draws);
        out[2]=directed(five,draws);out[3]=ascending.score(draws,coins);
        out[4]=score_grid(wn,draws);out[5]=score_grid(pool,draws);
        out[6]=score_grid(five,draws);
        file.write((char*)out.data(),sizeof(out)); assert(file);
    }
    cout<<arm<<" holdout complete "<<n<<endl;
}
int main() {
    Grid wn("wn.grid"),pool("63.grid"),five("62.grid");
    assert(wn.center==pool.center);
    for(int i=0;i<=63;++i)assert(five.center[i]==wn.center[i|1]);
    validate("fault",8192,84231231,20000,wn,pool,five);
    validate("control",2048,84231232,39500,wn,pool,five);
}
