#include "score.hpp"

void compare(string name,int blocks,int seed,double scale,const Grid& wn,
             const vector<Grid>& variants,const vector<Adaptive>& reverse) {
    mt19937_64 rng(seed), coins(seed+1000);
    geometric_distribution<long long> noise(-expm1(-1./scale));
    ofstream output(name+".rev",ios::binary);
    for(int i=0;i<blocks;++i) {
        Block sample;
        for(auto& cell:sample) {
            cell.bits=int(rng()&full);
            cell.noise=noise(rng); cell.noise-=noise(rng);
        }
        array<double,127> out;
        out[0]=score_grid(wn,sample);
        for(int j=0;j<full;++j) out[1+j]=score_grid(variants[j],sample);
        for(int j=0;j<full;++j) out[64+j]=reverse[j].score(sample,coins);
        output.write((char*)out.data(),sizeof(out));
        assert(output);
    }
    cout << name << " scenarios complete " << blocks << endl;
}
int main() {
    Grid wn("wn.grid");
    vector<Grid> variants;
    vector<Adaptive> reverse;
    for(int i=1;i<=63;++i) {
        variants.emplace_back(to_string(i)+".grid");
        reverse.emplace_back(wn.center,i,true);
    }
    compare("fault",8192,772601,20000,wn,variants,reverse);
    compare("control",2048,772602,39500,wn,variants,reverse);
}
