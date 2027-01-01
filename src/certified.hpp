#pragma once
// Fixed-point convolution for the independent weighted validation.
// All layer masses use 24 bits. A 39-bit law times a 24-bit layer fits uint64.
#include <bits/stdc++.h>
using namespace std;
using I=uint64_t;
using Wide=__uint128_t;
constexpr int BK=24, BC=16, K24=24, S24=1<<24;
constexpr I D39=I(1)<<39;
constexpr double invD=1./double(D39);
struct Atom { int value, mass; };
using Row=vector<Atom>;
void append(Row& row, int score, int mass){
    assert(mass>=0 && mass<=S24);
    if(!mass)return;
    if(row.size() && row.back().value==score) row.back().mass+=mass;
    else row.push_back({score,mass});
}
void valid(const Row& r){
    int s=0,prev=INT_MAX;
    for(auto x:r){assert(x.mass>0 && x.value<prev);s+=x.mass;prev=x.value;}
    assert(s==S24);
}
struct Cut {
    int threshold;
    I tie;
    double test(int v)const {return v>threshold?1.:v<threshold?0.:double(tie)*invD;}
};
struct IntegerLaw{
    vector<I> a{D39},b;
    int base=0;
    void convolve(const Row& w,bool up=true){
        assert(!w.empty());
        int lo=w.back().value,hi=w.front().value;
        base+=lo;
        if(lo==hi)return;
        b.assign(a.size()+hi-lo,0);
        for(auto h:w){
            I* dest=b.data()+h.value-lo;
            I factor=h.mass;
            for(size_t j=0;j<a.size();++j)dest[j]+=factor*a[j];
        }
        I total=0;
        for(I& u:b){u>>=24;total+=u;}
        assert(total<=D39);
        if(up)b.back()+=D39-total;
        else b.front()+=D39-total;
        int first=0,last=int(b.size())-1;
        while(!b[first])++first;
        while(!b[last])--last;
        a.assign(b.begin()+first,b.begin()+last+1);
        base+=first;
    }
    Cut cutoff()const{
        I left=D39/20;
        for(int j=int(a.size())-1;j>=0;--j){
            if(a[j]>left)return {j+base,static_cast<I>(Wide(left)*D39/a[j])};
            left-=a[j];
        }
        throw logic_error("empty reference");
    }
    double power(const Cut& c)const{
        int j=c.threshold-base;
        if(j<0)return 1;
        if(j>=int(a.size()))return 0;
        I mass=accumulate(a.begin()+j+1,a.end(),I(0));
        mass+=I(Wide(c.tie)*a[j]/D39);
        assert(mass<=D39);
        return double(mass)*invD;
    }
};
#ifndef PG_INTEGER_LAW_ONLY
struct Interval{int l,r,q;double p;};
struct Intervals{
    int cap[26][26]{},qbit;
    explicit Intervals(const string& path){
        ifstream f(path);f>>qbit;
        for(auto& row:cap) for(auto& z:row)f>>z;
        assert(f && cap[0][25]==S24 && qbit<S24 && qbit>S24/2);
    }
    void split(Interval a,Interval b,const double* p,vector<Interval>& items)const{
        if(b.r-b.l<=1 || b.q<=a.q+1)return;
        double slope=(b.p-a.p)/(b.q-a.q),best=1e-8;
        Interval opt{};
        for(int l=b.l;l<=(a.l<0?b.r-1:a.l);++l){
            for(int r=a.l<0?l+1:a.r;r<=b.r;++r){
                int q=cap[l][r];
                if(q<=a.q || q>=b.q)continue;
                double prob=p[r]-p[l],gain=prob-a.p-slope*(q-a.q);
                if(gain>best){best=gain;opt={l,r,q,prob};}
            }
        }
        if(opt.r){
            split(a,opt,p,items);items.push_back(opt);split(opt,b,p,items);
        }
    }
    int predict(const double* p,Row& ref,int truth)const{
        vector<Interval> chain;chain.reserve(26);
        Interval empty{-1,-1,0,0.},all{0,25,S24,1.};
        split(empty,all,p,chain);chain.push_back(all);
        int prev=72,old=0,s=-100;double v=0;
        for(const auto& x:chain){
            int w=clamp(int(nearbyint(12*log(max(1e-140,x.p-v)*S24/(x.q-old)))),-72,prev);
            if(s==-100 && x.l<=truth && truth<x.r)s=w;
            append(ref,w,x.q-old);
            old=x.q;v=x.p;prev=w;
        }
        assert(s!=-100 && old==S24);
        return s;
    }
};

#endif // PG_INTEGER_LAW_ONLY
