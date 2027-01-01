"""Build the horizon interface on top of the 16-call kernels."""
from pathlib import Path
import sys

src=Path(__file__).resolve().parent
dest=Path(sys.argv[1])
dest.mkdir(exist_ok=True)
h=(src/'certified.hpp').read_text()
assert 'BK=24, BC=16,' in h
h=h.replace('BK=24, BC=16,','BK=24,')
h=h.replace('struct Atom {','static thread_local int BC=16;\nstruct Atom {')
(dest/'certified.hpp').write_text(h)
s=(src/'weighted_eval.cpp').read_text()
(dest/'variable.cpp').write_text(s+'''
extern "C" {
void set_budget(int b){assert(b>=1 && b<=144);BC=b;}
void evaluate_prefix(Inputs* p,int test,const Observation* obs,I seed,int n,int b,int maxB,double* out){
    BC=b;
    mt19937_64 coins(seed);
    for(int i=0;i<n;++i){
        out[i]=p->evaluate(test,obs+i*maxB*p->G,coins);
        assert(out[i]>=0 && out[i]<=1);
    }
}
}
''')
s=(src/'selection.py').read_text()
s=s.replace('parent/"weighted_eval.so"','parent/"variable.so"')
s=s.replace('class Score:', 'HORIZON=16\nclass Score:')
s=s.replace('size=(n,16,self.G)','size=(n,HORIZON,self.G)')
s=s.replace('x=self.masks(n,stage)','x=self.masks(n,stage+3711)')
s=s.replace('self.masks(1,700+i)','self.masks(1,5700+i)')
s=s.replace('self.seed+i+800','self.seed+i+5800')
assert "n,HORIZON" in s
(dest/'varsel.py').write_text(s)
