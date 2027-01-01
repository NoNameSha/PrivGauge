// One public Chicago group, all nonempty subsets of the four distinct exposed amounts.
// Bits 4 and 5 in the six-bit table are unused. All plans keep their complement present.
#define PG_CELLS 256
#define PG_SCALE 199999998000.0
#include "directed.hpp"

constexpr int mask_all = 15;
using Samples = vector<Block>;

Samples read_samples(string stage, int n) {
    Samples data(n);
    ifstream f(stage+".bin",ios::binary);
    for (auto &block:data) for(auto &x:block){
        int64_t r[2];
        f.read(reinterpret_cast<char *>(r),sizeof(r));
        assert(f && r[0]>=0 && r[0]<=mask_all);
        x.bits=int(r[0]); x.noise=r[1];
    }
    assert(f.peek()==EOF);
    return data;
}

struct Policy {
    string tag;
    int mask;
    unique_ptr<PooledInput> nested;
    unique_ptr<Adaptive> adaptive;
    unique_ptr<Grid> tab;
    Policy(const Centers& c,const string& name,int m):tag(name),mask(m) {
        if (tag=="Nested") nested=make_unique<PooledInput>(c,mask);
        else if(tag=="Adaptive") adaptive=make_unique<Adaptive>(c,mask);
        else {
            tab=make_unique<Grid>(tag+"-"+to_string(mask)+".grid");
            for(int i=0;i<=full;i++) assert(tab->center[i]==c[i|(mask_all^mask)]);
        }
    }
    vector<double> score(const Samples& data, int seed) const {
        mt19937_64 coins(seed);
        vector<double> out;
        out.reserve(data.size());
        for(const auto& block:data) {
            double p=tab?directed(*tab,block):nested?nested->score(block):adaptive->score(block,coins);
            assert(p>=0&&p<=1);
            out.push_back(p);
        }
        return out;
    }
};

double secs(clock_t t){return double(clock()-t)/CLOCKS_PER_SEC;}

int main(int argc, char** argv){
    assert(argc==2);
    string mode=argv[1];
    Centers c;
    ifstream centers("centers.txt");
    for(auto& z:c){centers>>z;assert(centers);}
    for(int i=0;i<=full;i++)assert(c[i]==c[i&mask_all]);
    vector<string> methods={"WN","Count-LP","Nested","Adaptive"};
    if(mode=="select"){
        auto data=read_samples("pilot",512);
        ofstream results("pilot.csv"),freeze("selected.txt");
        results<<"method,mask,load_cpu,pilot_cpu,pilot_mean\n"<<setprecision(15);
        for(auto& name:methods){
            double best=-1;
            int choice=0;
            for(int mask=1;mask<=mask_all;mask++){
                auto t=clock();
                Policy p(c,name,mask);
                double prep=secs(t);
                auto run=clock();
                auto power=p.score(data,8523010+mask);
                double elapsed=secs(run);
                double mean=accumulate(power.begin(),power.end(),0.)/data.size();
                results<<name<<","<<mask<<","<<prep<<","<<elapsed<<","<<mean<<endl;
                if(mean>best){best=mean;choice=mask;}
            }
            assert(choice>0);
            freeze<<name<<" "<<choice<<endl;
            cout<<name<<" pilot winner "<<choice<<" at "<<best<<endl;
        }
        return 0;
    }
    assert(mode=="evaluate");
    ifstream plans("selected.txt");
    ofstream times("scoring.csv");
    times<<"method,mask,arm,blocks,cpu\n"<<setprecision(15);
    auto fault=read_samples("fault",4096);
    auto ctrl=read_samples("control",2048);
    for(auto& name:methods){
        string label; int pick;
        plans>>label>>pick;
        assert(plans&&label==name&&pick>=1&&pick<=mask_all);
        for(int m:set<int>{pick,mask_all}){
            Policy p(c,name,m);
            for(int j=0;j<2;++j){
                string arm=j?"control":"fault";
                auto t=clock();
                auto x=p.score(j?ctrl:fault,8524000+100*j+m);
                times<<name<<","<<m<<","<<arm<<","<<x.size()<<","<<secs(t)<<endl;
                ofstream output(name+"-"+to_string(m)+"-"+arm+".out",ios::binary);
                output.write(reinterpret_cast<char*>(x.data()),sizeof(double)*x.size());
                assert(output);
            }
        }
    }
}
