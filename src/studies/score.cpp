// Nested. Only the center and report types change for continuous data.
#include "real_legacy.hpp"
#pragma pack(push,1)
struct Entry { int64_t noise; uint8_t bit, total; };
#pragma pack(pop)
static_assert(sizeof(Entry)==10,"packed public data");
struct Prefix {
    array<Prob,4> ref; array<int,4> obs{};
    double current(double level, int index=3, bool randomized=true) const {
        auto [c,p]=ref[index].threshold(level);
        return (obs[index]==c ? (randomized?p:0.) : double(obs[index]>c));
    }
};
extern "C" void run_nested(int k,int n,int b,int g,const double* c,double s,double e,double a,
                           const double* y,const int* truth,double* res){
    Intervals scores(k,e);
    vector<vector<double>> centers;
    for(int j=0;j<g;++j)centers.emplace_back(c+j*(k+1),c+(j+1)*(k+1));
    #pragma omp parallel for schedule(static)
    for(int i=0;i<n;++i){
        Prefix p;
        for(int t=0;t<b;++t){
            for(int l=0;l<g;++l){
                long v=((long)i*b+t)*g+l;
                assert(isfinite(y[v])&&truth[v]>=0&&truth[v]<=k);
                scores.score(centers[l],y[v],s,truth[v],p.ref,p.obs,true);
            }
            res[(i*b+t)*2]=p.current(a);
            res[(i*b+t)*2+1]=p.current(a,3,false);
        }
        p.ref[3].check();
    }
}
#ifndef SHARED
int main(int argc, char** argv){
    if(argc<7)return 2;
    string path=argv[1];int N=atoi(argv[2]),B=atoi(argv[3]),stop=atoi(argv[4]),start=atoi(argv[5]);
    assert(B>=stop&&N>0&&start>=0&&start<=stop);
    vector<long long> m;for(int i=6;i<argc;i++)m.push_back(stoll(argv[i]));
    int G=m.size();double scale=2.*m[0];
    vector<vector<double>> one(G),many(G);
    for(int j=0;j<G;j++){
        auto z=m[j];one[j]={double((z-1)*(z-1)),double(z*z)};
        for(int i=0;i<=128;i++)many[j].push_back(double((z-128+i)*(z-128+i)));
    }
    ifstream inp(path+".bin",ios::binary);
    assert(inp);
    vector<Entry> raw((long)N*B*G);
    inp.read((char*)raw.data(),raw.size()*sizeof(Entry));
    assert(inp&&inp.peek()==EOF);
    const Intervals score1(1,.5),score128(128,.5);
    vector<double> out((long)N*B*7,-1.);
    auto t0=chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic,8)
    for(int i=0;i<N;i++){
        Prefix p1,pk;
        int kept=0,hits=0,mid=0;
        for(int t=0;t<B;t++){
            for(int j=0;j<G;j++){
                Entry v=raw[((long)i*B+t)*G+j];
                assert(v.bit<=1&&v.total>=v.bit&&v.total<=v.bit+127);
                double y=one[j][v.bit]+v.noise;
                bool hit=((2*y>one[j][0]+one[j][1])==bool(v.bit));
                bool keep=(y<=one[j][0]||y>=one[j][1]);
                kept+=keep;hits+=hit&&keep;mid+=hit;
                score1.score(one[j],y,scale,v.bit,p1.ref,p1.obs,true);
                if(t<stop&&t>=start){
                    double yy=many[j][v.total]+v.noise;
                    score128.score(many[j],yy,scale,v.total,pk.ref,pk.obs,true);
                }
            }
            double *a=out.data()+((long)i*B+t)*7;
            a[0]=p1.current(.05);a[1]=p1.current(.05,3,false);
            if(t<stop&&t>=start){a[2]=pk.current(.05);a[3]=pk.current(.05,3,false);}
            a[4]=kept;a[5]=hits;a[6]=mid;
        }
        p1.ref[3].check();pk.ref[3].check();
    }
    ofstream outp(path+".scores",ios::binary);outp.write((char*)out.data(),out.size()*sizeof(double));assert(outp);
    cerr<<path<<" N "<<N<<" G "<<G<<" time "<<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<endl;
}
#endif
