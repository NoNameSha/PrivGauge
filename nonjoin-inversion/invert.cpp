// One fixed-budget endpoint per invocation. Share score and calibration kernels
// with controlled/ but keep setup, repeated scoring and trial verification separate.
#include "general.cpp"
namespace {
constexpr int H = 55;
int width, ng, mode, bins;
vector<double> likelihood;
vector<vector<Group>> tables;
vector<Group> plain;
vector<Intervals> caps;

// A WN-only file contains one set of layers, without a pooled LP duplicate.
void load_wn(istream& file, Group& a) {
    a.load(file, width, false);
    int points; file >> points;
    assert(file && points == 4);
    a.grid[0].resize(points);
    for (auto& cell: a.grid[0]) {
        cell.conditional.resize(a.center.size());
        int rows; file >> rows;
        assert(file && 1 <= rows && rows <= 64);
        for (int l=0; l<rows; ++l) {
            int score, q;
            file >> score >> q;
            append(cell.cap,score,q);
            for (auto& row:cell.conditional) {
                file >> q;
                append(row,score,q);
            }
        }
        assert(file);
        valid(cell.cap);
        for (const auto& row:cell.conditional) valid(row);
    }
}
}

// Each plan and method gets a fresh process. d=0 denotes the raw distinct count.
// For other queries, the file stores the group-specific numeric likelihoods.
extern "C" void prepare(int method, int k, int g, int d, const char* path) {
    width=k; ng=g; mode=method; bins=d;
    assert(ng==8 && ((k==6 && d==0) || (k==12 && d>0)));
    ifstream file(path,ios::binary);
    assert(file);
    if (mode==0) {
        assert(!d);
        tables.resize(H);
        for (auto& groups:tables) {
            groups.resize(ng);
            for (auto& a:groups) load_wn(file,a);
        }
    } else if (!d) {
        plain.resize(ng);
        for (auto& a:plain) a.load(file,width,false);
    } else {
        likelihood.resize(ng*d*(k+1));
        file.read(reinterpret_cast<char*>(likelihood.data()),sizeof(double)*likelihood.size());
        assert(file && file.peek()==EOF);
        if (mode==2) {
            stringstream desc;
            desc<<"1 "<<k<<" ";
            long long u=1;
            for (int j=0; j<=k; ++j) {
                desc<<j<<" "<<j<<" "<<u<<" ";
                u=u*(k-j)/(j+1);
            }
            plain.resize(1);
            plain[0].load(desc,width,false);
        }
    }
    if (mode==1) {
        caps.reserve(H);
        for (int h=0; h<H; ++h) caps.emplace_back(width,(2*h+2)/100.);
    }
    if (!d) {string tail; assert(!(file>>tail));}
}

extern "C" double invert(int B, uint64_t seed, const long long* y, const uint8_t* x,
                         const int* cut, const double* tie, double* rates, int check_prefix) {
    double lower=0., running=1.;
    vector<Prediction> preds;
    vector<int> ids;
    vector<const double*> prob;
    const int cells=B*ng;
    for (int z=0; z<cells; ++z) {
        const uint8_t* truth=x+z*width;
        if (mode==0) {
            uint64_t mask=0;
            for (int j=0;j<width;++j) mask|=uint64_t(truth[j])<<j;
            ids.push_back(tables[0][z%ng].id(mask));
        } else {
            const double* p=nullptr;
            if (bins) {
                assert(0<=y[z] && y[z]<bins);
                p=likelihood.data()+((z%ng)*bins+y[z])*(width+1);
            }
            if (mode==2) {
                if (bins) preds.push_back(forecast(plain[0],vector<double>(p,p+width+1),truth));
                else preds.push_back(forecast(plain[z%ng],y[z],1.,truth));
            } else {
                ids.push_back(accumulate(truth,truth+width,0));
                if (bins) prob.push_back(p);
            }
        }
    }
    for (int h=0; h<H; ++h) {
        double value=-1;
        if (mode==0) {
            IntegerLaw reference, actual;
            for (int z=0; z<cells; ++z) {
                const auto& a=tables[h][z%ng];
                const auto& points=a.grid[0];
                double f=clamp(double(y[z]-a.center.front())/(a.center.back()-a.center.front()),0.,1.);
                const auto& point=points.at(lround(f*(points.size()-1)));
                reference.convolve(point.cap);
                actual.convolve(point.conditional[ids[z]],false);
            }
            value=actual.power(reference.cutoff());
        } else if (mode==1 && bins) {
            array<Prob,4> refs; array<int,4> obs{};
            for (int z=0; z<cells; ++z) caps[h].score(prob[z],ids[z],refs,obs,true);
            value=decide(refs[3],obs[3]);
        } else if (mode==1) {
            Prob ref; int obs=0;
            for (int z=0; z<cells; ++z) obs+=pooled(caps[h],plain[z%ng],y[z],1.,ids[z],ref);
            value=decide(ref,obs);
        } else {
            mt19937_64 rng(seed);
            auto c=cut+h*(cells*width+1);
            auto t=tie+h*(cells*width+1);
            double p=1./(1.+exp(-(2*h+2)/100.));
            // The original multi-budget validation advanced RNG on all prefixes.
            // A timed invocation only has to return the requested terminal value.
            if (check_prefix) for (int m=1; m<B; ++m) {
                vector<Prediction> pre(preds.begin(),preds.begin()+m*ng);
                adaptive(pre,x,width,p,c,t,rng);
            }
            value=adaptive(preds,x,width,p,c,t,rng);
        }
        assert(value>=0 && value<=1.000000001);
        rates[h]=value;
        running=min(running,value);
        lower+=.02*running;
    }
    return lower;
}
