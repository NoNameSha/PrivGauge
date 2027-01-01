// Compare Nested and Binary on matched noise draws.
// Preserve floating-point predictions. Recalibrate each with conservative upper caps.
#include "certified.hpp"
#define Interval LegacyInterval
#define Intervals LegacyIntervals
#include "legacy.hpp"
#undef Intervals
#undef Interval
using J=long long;
struct Coupled {
    Prob fp;
    IntegerLaw up;
    int actual=0;
    void add(const Row& fixed,const Law& exact,int observed){
        valid(fixed);up.convolve(fixed,true);fp.convolve(exact);
        actual+=observed;
    }
    pair<double,double> finish(){
        fp.check();auto [c,g]=fp.threshold();
        return {actual==c?g:double(actual>c),up.cutoff().test(actual)};
    }
};
struct Auditor{
    LegacyIntervals model;
    vector<int> caps;
    int k;
    Auditor(string folder,int width,double eps):model(width,eps),caps((width+2)*(width+2)),k(width){
        ifstream input(folder+"/caps-"+to_string(lround(2*eps))+"-"+to_string(width)+".txt");
        int n;double e;
        input>>n>>e;
        assert(input && n==k && eps==e);
        for(auto& x:caps)input>>x;
        assert(input && caps[k+1]==S24);
    }
    int upper(int l,int r,double q)const{
        return max(caps[l*(k+2)+r],int(ceil(q*S24)));
    }
    void add(const vector<J>& c,J y,double scale,int truth,array<Coupled,2>& res)const{
        vector<double> p(k+2,0);
        double peak=0;int mode=0;
        for(int i=0;i<=k;++i){
            double v=model.prior[i]*exp(-abs(y-c[i])/scale);
            p[i+1]=p[i]+v;
            if(v>peak){mode=i;peak=v;}
        }
        for(int i=1;i<=k+1;++i)p[i]/=p[k+1];
        LegacyInterval empty{-1,-1,0,0,0},whole{0,k+1,0,1,1},best{};
        double gain=0;
        for(int w=1;w<=min(7,k+1);++w)for(int l=max(0,mode+1-w);l<=min(mode,k+1-w);++l){
            int r=l+w;
            double pr=p[r]-p[l],q=model.cap[l*(k+2)+r];
            if(pr<=q || pr>1)continue;
            double d=sqrt(pr*(1-q))-sqrt(q*(1-pr));
            if(d*d>gain){gain=d*d;best={l,r,0,q,pr};}
        }
        if(gain>0 && best.p<1){
            int w=max(1,int(nearbyint(16*log(best.p*(1-best.q)/(best.q*(1-best.p))))));
            int q=upper(best.l,best.h,best.q);
            Row fixed;append(fixed,w,q);append(fixed,0,S24-q);
            res[0].add(fixed,{{w,best.q},{0,1-best.q}},best.l<=truth&&truth<best.h?w:0);
        }
        vector<LegacyInterval> chain;
        model.split(empty,whole,p.data(),1,chain);chain.push_back(whole);
        int old=0,last=72,total=-100;
        double a=0,b=0;
        Law floating;
        Row fixed;
        for(auto x:chain){
            int w=clamp(int(nearbyint(12*log(max(1e-140,x.p-a)/(x.q-b)))),-72,last);
            if(total==-100 && x.l<=truth && truth<x.h)total=w;
            if(!floating.empty() && floating.back().first==w)floating.back().second+=x.q-b;
            else floating.emplace_back(w,x.q-b);
            int q=max(old,upper(x.l,x.h,x.q));
            append(fixed,w,q-old);
            last=w;a=x.p;b=x.q;old=q;
        }
        assert(total!=-100);
        res[1].add(fixed,floating,total);
    }
};
struct Config {string tag;vector<J> h;double eps;int k,B,reserve,deficit;double factor;};
int main(int argc,char** argv){
    assert(argc>=4);
    string folder=argv[1],kind=argv[2];int n=stoi(argv[3]);
    ifstream input("profiles.cfg");
    vector<Config> cases;
    string tag;int G;vector<J> retail;
    while(input>>tag>>G){
        vector<J> h(G);for(auto& m:h)input>>m;
        if(tag=="Retail_product")retail=h;
        if(kind=="numeric")
            for(double eps:{.5,1.})cases.push_back({tag,h,eps,128,6,0,0,1.});
    }
    const uint64_t extra=(argc>4)?stoull(argv[4]):0;
    if(kind=="groups"){
        ifstream f("profiles.cfg");
        while(f>>tag>>G){
            vector<J> h(G);for(auto& m:h)f>>m;
            if(tag=="Click_date" || tag=="Click_date-category")
                for(int g=1;g<=G;++g)cases.push_back({tag,vector<J>(h.begin(),h.begin()+g),.5,128,6,0,0,1.});
        }
    }
    if(kind=="cap"){
        for(int deficit:{0,64,192})for(double scale:{1.,1.125})
            for(int reserve:{0,64})for(int k:{64,128}){
                auto h=retail;h.resize(512/k);
                cases.push_back({"Retail_product",h,.5,k,reserve?13:7,reserve,deficit,scale});
            }
    }
    assert(cases.size() && n>0);
    cout<<"key,eps,k,G,B,reserve,deficit,scale_multiplier,corrected,method,blocks,fp,conservative,mean_absolute_change,max_absolute_change,changed_coins"<<endl;
    #pragma omp parallel for schedule(dynamic)
    for(size_t j=0;j<cases.size();++j){
        auto z=cases[j];
        int k=z.k;
        Auditor test(folder,k,z.eps);
        double pred=z.h[0]/z.eps;
        vector<vector<J>> centers;
        for(J h:z.h){
            vector<J> c(k+1);
            for(int i=0;i<=k;++i)c[i]=(h-k-z.reserve+i)*(h-k-z.reserve+i);
            centers.push_back(c);
        }
        for(int corrected=0;corrected<=1;++corrected){
            mt19937_64 bits(83912000+j+extra),noise(83922000+j+1234*corrected+extra),coin(83932000+j+extra);
            double s=corrected?(2*z.h[0]-1)/z.eps:z.factor*pred;
            geometric_distribution<J> geom(-expm1(-1./s));
            binomial_distribution<int> truth(k,.5);
            array<double,2> a{},b{},change{},mx{};
            array<int,2> flipped{};
            for(int t=0;t<n;++t){
                array<Coupled,2> res;
                for(int i=0;i<z.B;++i)for(size_t g=0;g<z.h.size();++g){
                    int x=truth(bits);
                    J u=min(z.h[g]-k-z.reserve+x,z.h[g]-z.deficit);
                    J y=u*u+geom(noise);y-=geom(noise);
                    test.add(centers[g],y,pred,x,res);
                }
                for(int m=0;m<2;++m){
                    auto [u,v]=res[m].finish();
                    double r=generate_canonical<double,53>(coin);
                    flipped[m]+=(r<u)!=(r<v);
                    a[m]+=u;b[m]+=v;
                    change[m]+=abs(v-u);mx[m]=max(mx[m],abs(v-u));
                }
            }
            #pragma omp critical
            for(int m=0;m<2;++m)cout<<setprecision(13)<<z.tag<<','<<z.eps<<','<<k<<','<<z.h.size()<<','<<z.B<<','<<z.reserve<<','<<z.deficit<<','<<z.factor<<','<<corrected<<','<<(m?"Nested":"Binary")<<','<<n<<','<<a[m]/n<<','<<b[m]/n<<','<<change[m]/n<<','<<mx[m]<<','<<flipped[m]<<endl;
        }
    }
}
