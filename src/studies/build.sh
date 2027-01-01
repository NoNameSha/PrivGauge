#!/usr/bin/env bash
set -eu
# Same recurrence, tolerance, weight rounding, clipping and tie policy as legacy.hpp, with real-valued centers.
sed 's/const vector<long long>\& c,long long y/const vector<double>\& c,double y/' "$SRC/legacy.hpp" > real_legacy.hpp
grep -q "vector<double>& c,double y" real_legacy.hpp
g++ -std=c++17 -O3 -fopenmp -o score -I. "$SRC/studies/score.cpp"
g++ -std=c++17 -O3 -fopenmp -shared -fPIC -DSHARED -o score.so -I. "$SRC/studies/score.cpp"
