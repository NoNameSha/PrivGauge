#include "cached93.cpp"
extern "C" void score_grid(int n,int B,int g,const double *c,const double *scales,
                     const double *y,const unsigned char *truth,const unsigned char *required,double *out){
    Intervals scores(128,.5);
    vector<vector<double>> centers;
    for(int j=0;j<g;j++)centers.emplace_back(c+129*j,c+129*(j+1));
    if(memo.empty()){
        for(int j=0;j<g;j++){
            int u=0;for(;u<j;u++)if(centers[u]==centers[j] && scales[u]==scales[j])break;
            if(u<j){belongs.push_back(belongs[u]);continue;}
            belongs.push_back(memo.size());memo.emplace_back();
            auto &z=memo.back();
            z.lo=(int)centers[j][0];z.hi=(int)centers[j][128];z.entries.resize(z.hi-z.lo+1);
        }
    }
    for(int i=0;i<n;i++){
        int last=B-1;while(last>=0&&!required[i*B+last])--last;
        if(last<0) continue;
        Prob ref;int total=0;
        for(int t=0;t<=last;t++){
            for(int j=0;j<g;j++){
                long v=(long(i)*B+t)*g+j;
                auto &mc=memo[belongs[j]];
                long yi=clamp<long>(long(y[v]),mc.lo,mc.hi);
                assert(y[v]==floor(y[v]) && truth[v]<=128);
                auto &p=mc.entries[yi-mc.lo];
                if(!p){p=make_unique<Cell>();scores.build(centers[j],yi,scales[j],0,0,*p);}
                ref.convolve(p->ref);
                total+=p->points[truth[v]];
            }
            if(required[i*B+t]) for(int u=0;u<2;u++){
                auto [cut,pr]=ref.threshold(u?.025:.05);
                out[(i*B+t)*2+u]=(total==cut?pr:double(total>cut));
            }
        }
        ref.check();
    }
}
