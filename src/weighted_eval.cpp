// Three scores on the same SQL releases. Flags select simulation, holdout and latency.
#include "certified.hpp"
using J=long long;
constexpr int NB=501;
struct Observation {J y; I mask;};
struct BinInfo {double count=0, hits=0;};
struct Plan {
    J l,r,other;
    vector<int> weights,classes;
    vector<J> center;
    vector<int> counts;
    vector<I> multiplicity;
    array<int,24> stride{};
    struct Node{int up;double prior;};
    struct Choice{int bin;bool guess;double probability;};
    vector<Node> dag;
    array<int,25> start{};
    struct Regions { Row q; vector<Row> f; };
    vector<Regions> grid;
    double scale=0;
    void load(istream& s,J A){
        s>>l>>r>>other;
        scale=2.*A;
        for(int i=0,w=0;i<BK;++i){
            int a;s>>a;assert(a>0 && a>=w);
            if(a!=w){weights.push_back(a);classes.push_back(0);}
            classes.back()++;w=a;
        }
        int k=0;
        for(int h=0;h<int(classes.size());++h){
            int radix=1;
            for(int i=h+1;i<int(classes.size());++i)radix*=classes[i]+1;
            for(int i=0;i<classes[h];++i)stride[k++]=radix;
        }
        assert(k==BK && s);
        states(0,l,0,1);
        assert(accumulate(multiplicity.begin(),multiplicity.end(),I(0))==S24);
    }
    void states(int i,J x,int j,I m){
        if(i==int(classes.size())){
            center.push_back(other+x*(r+j));counts.push_back(j);multiplicity.push_back(m);return;
        }
        I c=1;
        for(int v=0;v<=classes[i];++v){
            states(i+1,x+J(weights[i])*v,j+v,m*c);
            c=c*(classes[i]-v)/(v+1);
        }
    }
    int id(I mask)const{
        int v=0;
        for(int i=0;i<BK;++i)v+=stride[i]*((mask>>i)&1);
        return v;
    }
    void graph(){
        vector<double> p{1.};
        int k=0;
        for(int n:classes){
            for(int b=0;b<n;++b){
                start[k++]=int(dag.size());
                vector<double> q(p.size()/(b+1)*(b+2));
                for(int i=0;i<int(p.size());++i){
                    int pos=i+i/(b+1);
                    dag.push_back({pos,p[i]});
                    q[pos]+=p[i]*.5;q[pos+1]+=p[i]*.5;
                }
                p.swap(q);
            }
        }
        start[24]=int(dag.size());
        assert(p.size()==multiplicity.size());
        for(int j=0;j<int(p.size());++j)assert(p[j]*S24==multiplicity[j]);
    }
    void read_grid(istream& s){
        int m,z;s>>m>>z;
        assert(s && m==int(center.size()) && z>0);
        for(J mu:center){J v;s>>v;assert(v==mu);}
        grid.resize(z+1);
        for(auto& cell:grid){
            cell.f.resize(m);
            int depth;s>>depth;assert(depth>0 && depth<=32); // depth-five sweep permits up to 32 layers
            for(int i=0;i<depth;++i){
                int w,q;s>>w>>q;
                append(cell.q,w,q);
                for(auto& row:cell.f){s>>q;append(row,w,q);}
            }
            assert(s);valid(cell.q);
            for(auto& r:cell.f)valid(r);
        }
    }
    const Regions& lookup(J y)const{
        double t=double(y-center.front())/(center.back()-center.front());
        size_t i=llround((grid.size()-1)*clamp(t,0.,1.));
        return grid.at(i);
    }
    void forecast(J y, Choice* out, array<BinInfo,NB>& hist, vector<double>& work)const{
        y=clamp(y,center.front(),center.back());
        work.resize(dag.size()+center.size());
        double* c=work.data()+dag.size();
        for(size_t j=0;j<center.size();++j)c[j]=exp(-abs(y-center[j])/scale);
        for(int b=23;b>=0;--b){
            const double* children=work.data()+start[b+1];
            for(int i=start[b];i<start[b+1];++i){
                int j=dag[i].up;
                double p=children[j],q=children[j+1],total=p+q;
                double conf=max(p,q)/total;
                int bin=clamp(int(floor(1000*conf))-500,0,NB-1);
                work[i]=total*.5;
                out[i]={bin,q>=p,conf};
            }
        }
        for(int i=0;i<int(dag.size());++i){
            double prob=dag[i].prior*work[i]/work[0];
            auto& obj=hist[out[i].bin];
            obj.count+=prob; obj.hits+=prob*out[i].probability;
            out[i].probability=prob;
        }
    }
};
struct Inputs{
    int G;
    J A,D;
    vector<Plan> plans;
    vector<Cut> cut;
    Intervals lim;
    string prefix;
    Inputs(const string& stem,const string& cap):lim(cap),prefix(stem){
        ifstream s(stem+".cfg");s>>G>>A>>D;assert(s && A<D && G>0);
        plans.resize(G);
        for(auto& q:plans)q.load(s,A);
    }
    void prepare(int test){
        if(test==0){
            IntegerLaw law;Row w={{1,lim.qbit},{0,S24-lim.qbit}};
            for(int i=0;i<=G*BC*BK;++i){
                cut.push_back(law.cutoff());
                law.convolve(w);
            }
            for(auto& q:plans)q.graph();
        }else if(test==2){
            ifstream s(prefix+".grid");
            for(auto& q:plans)q.read_grid(s);
        }
    }
    double adaptive(const Observation* sample,mt19937_64& gen)const{
        int N=G*BC;
        array<BinInfo,NB> hist{};
        vector<size_t> off(N+1);
        for(int i=0;i<N;++i)off[i+1]=off[i]+plans[i%G].dag.size();
        vector<Plan::Choice> choices(off.back());
        vector<double> work;
        for(int i=0;i<N;++i)plans[i%G].forecast(sample[i].y,choices.data()+off[i],hist,work);
        int quota=0,hits=0;
        double p=1/(1+exp(-.5)),m=0,h=0,best=0;
        for(int j=NB-1;500+j>1000*p;--j){
            if(hist[j].count<=0)continue;
            m+=hist[j].count;h+=hist[j].hits;
            double obj=(h-p*m)/sqrt(m);
            if(obj>best){best=obj;quota=lround(m);}
        }
        int need=quota,remaining=N*24;
        for(int i=0;i<N && need;++i){
            double rem=need;int thresh=NB-1;
            while(thresh && rem>hist[thresh].count){
                rem-=hist[thresh].count;--thresh;
            }
            double mix=hist[thresh].count>0?min(1.,rem/hist[thresh].count):1.;
            auto& q=plans[i%G];
            int node=0;
            for(int b=0;b<24;++b){
                int z=q.start[b]+node;
                assert(z<q.start[b+1]);
                auto& info=choices[off[i]+z];
                bool chosen=info.bin>thresh || (info.bin==thresh && generate_canonical<double,53>(gen)<mix);
                bool use=need>0 && (chosen || need==remaining);
                bool bit=(sample[i].mask>>b)&1;
                if(use){hits+=info.guess==bit;--need;}
                --remaining;
                node=q.dag[z].up+bit;
            }
            assert(node==q.id(sample[i].mask));
            for(size_t j=off[i];j<off[i+1];++j)hist[choices[j].bin].count-=choices[j].probability;
        }
        assert(need==0);
        return cut.at(quota).test(hits);
    }
    double nested(const Observation* sample)const{
        int total=0;
        IntegerLaw null;
        for(int i=0;i<BC*G;++i){
            auto& g=plans[i%G];
            double prob[26]={};
            J y=clamp(sample[i].y,g.center.front(),g.center.back());
            for(size_t j=0;j<g.center.size();++j)
                prob[g.counts[j]+1]+=g.multiplicity[j]*exp(-abs(y-g.center[j])/g.scale);
            partial_sum(prob,prob+26,prob);
            for(int j=1;j<=25;++j)prob[j]/=prob[25];
            Row ref;
            total+=lim.predict(prob,ref,__builtin_popcountll(sample[i].mask));
            null.convolve(ref);
        }
        return null.cutoff().test(total);
    }
    double wn(const Observation* sample)const{
        IntegerLaw ref,observed;
        for(int i=0;i<BC*G;++i){
            auto& g=plans[i%G];
            const auto& cell=g.lookup(sample[i].y);
            ref.convolve(cell.q);
            observed.convolve(cell.f[g.id(sample[i].mask)],false);
        }
        return observed.power(ref.cutoff());
    }
    double evaluate(int test,const Observation* obs,mt19937_64& gen)const{
        return test==0?adaptive(obs,gen):test==1?nested(obs):wn(obs);
    }
};

static_assert(sizeof(Observation)==2*sizeof(J));
extern "C" {
Inputs* start_score(const char* stem,const char* cap,int score){
    auto* a=new Inputs(stem,cap);
    a->prepare(score);
    return a;
}
void drop_score(Inputs* p){delete p;}
void evaluate(Inputs* p,int test,const Observation* obs,I seed,int n,double* out){
    mt19937_64 coins(seed);
    for(int i=0;i<n;++i){
        out[i]=p->evaluate(test,obs+i*BC*p->G,coins);
        assert(out[i]>=0 && out[i]<=1);
    }
}
void validate(Inputs* p,const Observation* obs,int n){
    for(int i=0;i<n;++i){
        auto& g=p->plans[i%p->G];
        assert(g.center[g.id(obs[i].mask)]==obs[i].y);
    }
}
}
