#pragma once
#include "bridge_stats.hpp"

namespace bridge {
struct CorrStudy {
    string prefix, suffix, ld, ids, qc;
    double trainN;
    bool split;
    string mask=string(22,'1');
};
struct EffectCorrelation {
    size_t markers=0;
    double baseVar=NAN, targetVar=NAN, covariance=NAN;
    double baseNoise=NAN, targetNoise=NAN;
    double raw=NAN, rho=NAN, alpha=NAN, noise=NAN, residual=NAN;
    string status="fallback_no_signal";
    bool usable() const { return std::isfinite(alpha); }
};
EffectCorrelation estimate_correlation(const CorrStudy&,const CorrStudy&);
void record_correlation(const EffectCorrelation&,const string& root,const string& target,
                        const string& base,int fold);
void transform_prior(Matrix&,vector<double>&,double alpha,double noise,double residual);
}
