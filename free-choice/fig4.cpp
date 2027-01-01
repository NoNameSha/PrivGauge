// Check the first Nested interval for the worked example using the paper's kernel.
#include "intervals.hpp"
int main() {
    constexpr int k = 128;
    Intervals model(k, 0.5);
    vector<double> prefix(k+2);
    for (int j=0; j<=k; ++j)
        prefix[j+1]=prefix[j]+model.prior[j]*exp(-abs(10+j-76));
    for (int i=1; i<=k+1; ++i) prefix[i]/=prefix.back();
    vector<Interval> chain;
    model.split({-1,-1,0,0,0}, {0,k+1,0,1.,1.}, prefix.data(), 1, chain);
    int roots=0;
    for (auto r:chain) {
        if (r.d==1) ++roots;
        if (r.d<=2) cout << "depth " << r.d << " [" << r.l << "," << r.h-1
                        << "] " << setprecision(12) << r.p << " " << r.q << endl;
    }
    return roots==1 ? 0 : 1;
}
