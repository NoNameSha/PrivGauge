// Fixed-input scoring for the categorical channels and cached inversions.
// Grid files contain integer layer masses generated in this run.
#include "likelihood.hpp"
#define PG_INTEGER_LAW_ONLY
#include "certified.hpp"

struct Choice { int bin; bool guess; double weight, confidence; };
struct Node { int left,right; double prior; };
struct Point { Row cap; vector<Row> conditional; };
struct Group {
    int k;
    vector<long long> center;
    vector<int> count, stride;
    vector<double> mult;
    vector<vector<Node>> dag;
    array<vector<Point>,2> grid;
    void load(istream& in,int width,bool lp) {
        k=width;
        int h; in>>h;
        vector<int> sizes(h),radix(h,1);
        int n=1;
        for (int& z:sizes) {in>>z;n*=z+1;}
        for(int i=h-1;i>0;--i)radix[i-1]=radix[i]*(sizes[i]+1);
        center.resize(n);count.resize(n);mult.resize(n);
        for(int i=0;i<n;i++)in>>center[i]>>count[i]>>mult[i];
        assert(in && center.front()<center.back());
        // Breadth-first state graph. All assignments reaching a node
        // have the same likelihood for any combination of later bits.
        vector<double> p{1};
        for(int j=0;j<h;j++)for(int t=0;t<sizes[j];t++) {
            stride.push_back(radix[j]);
            vector<double> next(p.size()/(t+1)*(t+2));
            dag.emplace_back();
            for(int i=0;i<int(p.size());i++){
                int a=i+i/(t+1);
                dag.back().push_back({a,a+1,p[i]});
                next[a]+=.5*p[i]; next[a+1]+=.5*p[i];
            }
            p.swap(next);
        }
        assert(int(dag.size())==k && int(p.size())==n);
        for(int i=0;i<n;i++)assert(abs(p[i]-ldexp(mult[i],-k))<1e-13);
        if(!lp)return;
        for(int j=0;j<2;j++) {
            int points;in>>points;assert(in&&points>=2);
            grid[j].resize(points);
            int m=j?k+1:n;
            for(Point& point:grid[j]) {
                point.conditional.resize(m);
                int rows;in>>rows;assert(in&&rows>0&&rows<=64);
                for(int l=0;l<rows;l++){
                    int score,q;in>>score>>q;append(point.cap,score,q);
                    for(auto& row:point.conditional){in>>q;append(row,score,q);}
                }
                assert(in);valid(point.cap);
                for(const auto& row:point.conditional)valid(row);
            }
        }
    }
    int id(uint64_t bits)const{
        int s=0;
        for(int i=0;i<k;i++)s+=stride[i]*int((bits>>i)&1);
        return s;
    }
};
struct Bin { double n=0,h=0; };
struct Prediction {
    vector<Choice> path;
    vector<pair<int,Bin>> hist;
};
// The histogram and quota integrate over every unrevealed key. Only
// the path followed by the adaptive baseline uses already opened bits.
static Prediction forecast(const Group& a,const double* probs,const uint8_t* truth){
    int k=a.k;
    vector<double> p(probs,probs+k+1);
    vector<int> path(k+1);
    for(int j=0;j<k;j++){
        Node nd=a.dag[j].at(path[j]);
        path[j+1]=truth[j]?nd.right:nd.left;
    }
    Prediction pred;pred.path.resize(k);
    array<Bin,501> bins{};
    for(int j=k-1;j>=0;j--){
        vector<double> next;
        for(int i=0;i<int(a.dag[j].size());i++){
            Node nd=a.dag[j][i];
            double l=p[nd.left],r=p[nd.right],sum=l+r;
            assert(sum>0);
            double c=max(l,r)/sum;
            int z=clamp(int(floor(c*1000))-500,0,500);
            double m=.5*sum*nd.prior;
            bins[z].n+=m; bins[z].h+=m*c;
            if(i==path[j])pred.path[j]={z,r>=l,m,c};
            next.push_back(.5*sum);
        }
        p.swap(next);
    }
    for(int i=0;i<=500;i++)if(bins[i].n>0)
        pred.hist.push_back({i,{bins[i].n/p.front(),bins[i].h/p.front()}});
    return pred;
}
static double adaptive(const vector<Prediction>& preds,const uint8_t* truth,
                       int k,double prob,const int* cut,const double* tie,mt19937_64& rng){
    array<Bin,501> hist{};
    for(auto& v:preds)for(auto& [b,h]:v.hist){hist[b].n+=h.n;hist[b].h+=h.h;}
    double m=0,h=0,best=0;
    int quota=0;
    for(int b=500;b>=0 && .5+.001*b>prob;--b){
        m+=hist[b].n; h+=hist[b].h;
        if(m<=0)continue;
        double gain=(h-prob*m)/sqrt(m);
        if(gain>best){quota=lround(m);best=gain;}
    }
    int total=int(preds.size())*k,need=quota,hits=0,pos=0;
    assert(need>=0 && need<=total);
    for(const auto& pred:preds){
        if(!need)break;
        double remain=need;
        int b=500;
        while(b>0 && remain>hist[b].n){remain-=hist[b].n;--b;}
        double chance=hist[b].n>0?clamp(remain/hist[b].n,0.,1.):1.;
        for(auto& info:pred.path){
            bool take=info.bin>b || (info.bin==b && generate_canonical<double,53>(rng)<chance);
            if(need>0 && (need==total || take)){hits+=(info.guess==truth[pos]);--need;}
            --total;++pos;
        }
        for(auto& [i,u]:pred.hist)hist[i].n-=u.n;
    }
    assert(need==0);
    return hits>cut[quota]?1.:hits<cut[quota]?0.:tie[quota];
}
static int pooled(const Intervals& model,const Group& a,long long y,double s,int obs,Prob& ref){
    vector<double> p(a.k+2,0.);
    y=clamp(y,a.center[0],a.center.back());
    for(int i=0;i<int(a.center.size());i++)
        p[a.count[i]+1]+=a.mult[i]*exp(-abs(y-a.center[i])/s);
    partial_sum(p.begin(),p.end(),p.begin());
    for(double& x:p)x/=p.back();
    vector<Interval> v;
    Interval all{0,a.k+1,0,1.,1.};
    model.split({-1,-1,0,0.,0.},all,p.data(),1,v);v.push_back(all);
    int w=72,result=-100;
    double q=0,post=0;
    Law law;
    for(Interval item:v){
        w=clamp(int(nearbyint(12*log(max(item.p-post,1e-140)/(item.q-q)))),-72,w);
        if(result==-100 && item.l<=obs && obs<item.h)result=w;
        if(law.size() && law.back().first==w)law.back().second+=item.q-q;
        else law.push_back({w,item.q-q});
        q=item.q;post=item.p;
    }
    ref.convolve(law); assert(result>=-72);
    return result;
}
static double decide(const Prob& ref,int v){
    auto [cut,tie]=ref.threshold();
    return v==cut?tie:double(v>cut);
}

extern "C" void categorical(int k,int g,int N,int B,int ncat,double eps,uint64_t seed,const double* likelihood,const int* code,const uint8_t* bits,const int* cut,const double* tie,double* result){
    Group grp;
    std::stringstream f;f<<"1 "<<k<<" ";
    long long u=1;
    for(int i=0;i<=k;i++){f<<i<<" "<<i<<" "<<u<<" ";u=u*(k-i)/(i+1);}
    grp.load(f,k,false);
    Intervals model(k,eps);
    #pragma omp parallel for schedule(dynamic,2)
    for(int t=0;t<N;t++){
        mt19937_64 rng(seed+t);
        vector<Prediction> preds;
        array<Prob,4> refs; array<int,4> obs{};
        for(int b=0;b<B;b++){
            for(int j=0;j<g;j++){
                long z=(long(t)*B+b)*g+j;
                const uint8_t* truth=bits+z*k;
                int c=code[z];
                assert(c>=0&&c<ncat);
                const double* probs=likelihood+(j*ncat+c)*(k+1);
                preds.push_back(forecast(grp,probs,truth));
                int count=accumulate(truth,truth+k,0);
                model.score(probs,count,refs,obs);
            }
            double* r=result+(long(t)*B+b)*3;
            r[0]=decide(refs[3],obs[3]);
            r[1]=decide(refs[0],obs[0]);
            r[2]=adaptive(preds,bits+long(t)*B*g*k,k,1./(1.+exp(-eps)),cut,tie,rng);
        }
    }
}
