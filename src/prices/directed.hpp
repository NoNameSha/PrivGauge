#pragma once
#include "score.hpp"
#define PG_INTEGER_LAW_ONLY
#include "../certified.hpp"
Row convert(const Law &p) {
    Row row;
    for(auto [score,prob] : p) {
        double m=ldexp(prob,24);
        assert(floor(m)==m);
        append(row,score,int(m));
    }
    valid(row); return row;
}
double directed(const Grid& g, const Block& x) {
    IntegerLaw reference,observed;
    for(auto draw:x) {
        auto& z=g.lookup(g.center[draw.bits]+draw.noise);
        reference.convolve(convert(z.reference),true);
        observed.convolve(convert(z.observed[draw.bits]),false);
    }
    return observed.power(reference.cutoff());
}
