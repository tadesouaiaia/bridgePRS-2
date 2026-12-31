#pragma once
#include "bridge_stats.hpp"

namespace bridge {
struct JointStudy {
    string name, gwas, suffix, ld, donors, qc;
    double n;
};
struct ChainOptions {
    unsigned seed=0;
    int sweeps=2000, warmup=1000, thin=5, workers=1;
    bool independent=false, bounded=false;
};
void fit_correlated(const vector<JointStudy>&,const ChainOptions&,const string& root);
}
