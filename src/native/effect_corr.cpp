#include "effect_corr.hpp"
#include <Eigen/Dense>

namespace bridge {
namespace {
struct Study {
    CorrStudy spec;
    vector<string> ids;
    std::unordered_set<string> keep;
    vector<double> error;
    explicit Study(const CorrStudy& s):spec(s){
        check(s.trainN>0 && std::isfinite(s.trainN),"Invalid discovery sample size");
        for(auto& row:Table(s.ids,false).rows) ids.push_back(row.at(1));
        for(auto& row:Table(s.qc,false).rows) keep.insert(row.at(0));
    }
    double noise(){
        std::sort(error.begin(),error.end());
        return .5*(error[error.size()/2]+error[(error.size()-1)/2]);
    }
};
struct Observation {
    Eigen::VectorXd x;
    double h,b,se;
};
struct Panel {
    Study& study;
    Bed bed;
    vector<size_t> samples;
    Table bim, gwas;
    int id,alt,ref,beta,se;
    std::unordered_map<string,size_t> shared;

    Panel(Study& s,const string& c):study(s),bed(s.spec.ld+c),samples(bed.ids(s.ids)),
        bim(s.spec.ld+c+".bim",false),gwas(s.spec.prefix+c+s.spec.suffix){
        check(samples.size()>=10,"--crossCorrs requires at least 10 reference individuals per study");
        id=gwas.col(s.spec.split?"SNP":"ID");
        alt=gwas.col(s.spec.split?"ALLELE1":"A1");
        ref=gwas.col(s.spec.split?"ALLELE0":"REF");
        beta=gwas.col("BETA");
        se=gwas.col("SE");
        for(size_t i=0;i<gwas.rows.size();i++){
            const string& key=gwas.rows[i][id];
            if(study.keep.count(key) && bed.vi.count(key))
                check(shared.emplace(key,i).second,"Duplicate variant for --crossCorrs: "+key);
        }
    }
    double position(const string& key) const {
        return num(bim.rows.at(bed.vi.at(key)).at(3));
    }
    bool observe(Observation& out,const vector<string>& row,const string& a,const string& r) const {
        auto v=bed.vi.at(row[id]);
        auto& allele=bed.variants[v];
        int g=allele_switch(upper(allele.a1),upper(allele.a0),a,r,true);
        int sign=allele_switch(upper(row[alt]),upper(row[ref]),a,r,true);
        if(!g || !sign) return false;
        out.b=sign*num(row[beta]);
        out.se=num(row[se]);
        if(!std::isfinite(out.b) || !std::isfinite(out.se) || out.se<=0) return false;
        out.x.resize(samples.size());
        for(size_t i=0;i<samples.size();i++){
            double d=bed.dose(v,samples[i]);
            if(!std::isfinite(d)) return false;
            out.x[i]=g==1?d:2-d;
        }
        double mean=out.x.mean(), f=mean*.5;
        if(f<=.005 || f>=.995) return false;
        out.h=2*f*(1-f);
        out.x.array()-=mean;
        double length=out.x.norm();
        if(length==0) return false;
        out.x/=length;
        return true;
    }
};
struct Marker {
    Observation b,t;
    double pos,h;
};
double adjusted(double r,double n){return r*r-(1-r*r)/(n-2);}
struct Moments {
    long double ab=0,at=0,ac=0,db=0,dt=0,dc=0;
    void add(Panel& base, Panel& target){
        vector<Marker> sites;
        for(auto& row:target.gwas.rows){
            auto& key=row[target.id];
            auto hit=base.shared.find(key);
            if(!target.shared.count(key) || hit==base.shared.end()) continue;
            string a=upper(row[target.alt]),r=upper(row[target.ref]);
            if(!unambiguous(a,r)) continue;
            Marker m;
            m.pos=target.position(key);
            if(!(m.pos>0) || m.pos!=base.position(key)) continue;
            if(!base.observe(m.b,base.gwas.rows[hit->second],a,r) ||
               !target.observe(m.t,row,a,r)) continue;
            m.h=std::sqrt(m.b.h*m.t.h);
            sites.push_back(std::move(m));
        }
        std::stable_sort(sites.begin(),sites.end(),[](const Marker& x,const Marker& y){return x.pos<y.pos;});
        for(size_t j=0;j<sites.size();j++){
            const auto& x=sites[j];
            auto& b=x.b;
            auto& t=x.t;
            base.study.error.push_back(base.study.spec.trainN*b.h*b.se*b.se);
            target.study.error.push_back(target.study.spec.trainN*t.h*t.se*t.se);
            ab+=b.h*(b.b*b.b-b.se*b.se);
            at+=t.h*(t.b*t.b-t.se*t.se);
            ac+=x.h*b.b*t.b;
            db+=b.h; dt+=t.h; dc+=x.h;
            // Both ordered pairs contribute. LD signs use the same alleles as the effects.
            for(size_t k=j+1;k<sites.size() && sites[k].pos-x.pos<=1000000;k++){
                const auto& y=sites[k];
                double rb=b.x.dot(y.b.x),rt=t.x.dot(y.t.x);
                db+=(b.h+y.b.h)*adjusted(rb,b.x.size());
                dt+=(t.h+y.t.h)*adjusted(rt,t.x.size());
                dc+=(x.h+y.h)*rb*rt;
            }
        }
    }
};
}
void record_correlation(const EffectCorrelation& e,const string& root,const string& target,
                        const string& base,int fold){
    string path=root+"/effect_correlation.tsv";
    bool first=!fs::exists(path);
    std::ofstream log(path,std::ios::app);
    if(first) log<<"target\tbase\tfold\tmode\tmarkers\tbase_var\ttarget_var\tcovariance\tbase_noise\ttarget_noise\traw_rho\trho\talpha\tnoise\tresidual\tstatus\n";
    log<<target<<"\t"<<base<<"\t"<<fold<<"\t"<<"auto"<<"\t"<<e.markers;
    for(double x:{e.baseVar,e.targetVar,e.covariance,e.baseNoise,e.targetNoise,e.raw,e.rho,e.alpha,e.noise,e.residual})
        log<<"\t"<<(std::isfinite(x)?fmt(x):"NA");
    log<<"\t"<<e.status<<std::endl;
    check(bool(log),"Cannot write "+path);
}
EffectCorrelation estimate_correlation(const CorrStudy& b,const CorrStudy& t){
    Study base(b),target(t);
    Moments m;
    for(int c:chromosomes()){
        if(b.mask.at(c-1)=='0'||t.mask.at(c-1)=='0')continue;
        Panel bp(base,std::to_string(c)),tp(target,std::to_string(c));
        m.add(bp,tp);
    }
    EffectCorrelation fit;
    fit.markers=base.error.size();
    if(!fit.markers){fit.status="fallback_no_overlap";return fit;}
    fit.baseNoise=base.noise();
    fit.targetNoise=target.noise();
    if(m.db>0) fit.baseVar=m.ab/m.db;
    if(m.dt>0) fit.targetVar=m.at/m.dt;
    if(m.dc>0) fit.covariance=m.ac/m.dc;
    if(!(fit.baseVar>0 && fit.targetVar>0 && fit.baseNoise>0 && fit.targetNoise>0) ||
       !std::isfinite(fit.covariance)) return fit;
    fit.raw=fit.covariance/std::sqrt(fit.baseVar*fit.targetVar);
    check(std::isfinite(fit.raw),"Nonfinite effect correlation");
    fit.rho=std::clamp(fit.raw,-1.,1.);
    fit.status=fit.raw==fit.rho?"estimated":"clipped";
    fit.alpha=fit.rho*std::sqrt(fit.targetVar/fit.baseVar);
    fit.noise=fit.alpha*fit.alpha*fit.baseNoise/fit.targetNoise;
    fit.residual=(1-fit.rho*fit.rho)*b.trainN*fit.targetVar/fit.targetNoise;
    check(std::isfinite(fit.alpha) && std::isfinite(fit.noise) && std::isfinite(fit.residual)
          && fit.noise+fit.residual>0,"Invalid correlated prior scaling");
    return fit;
}
void transform_prior(Matrix& precision,vector<double>& mean,double alpha,double noise,double residual){
    using namespace Eigen;
    check(std::isfinite(alpha) && std::isfinite(noise) && std::isfinite(residual) &&
          noise>=0 && residual>=0 && noise+residual>0,"Invalid correlated prior parameters");
    const auto n=mean.size();
    check(n>0 && precision.size()==n*n,"Invalid prior dimensions");
    Map<MatrixXd> L(precision.data(),n,n);
    // [noise * L^-1 + residual * I]^-1, without an explicit inverse.
    if(!noise){ L.setIdentity(); L/=residual; }
    else if(!residual) L/=noise;
    else {
        MatrixXd a=residual*L;
        a.diagonal().array()+=noise;
        LDLT<MatrixXd> factor(a);
        check(factor.info()==Success && factor.isPositive(),"Invalid base precision for correlated prior");
        MatrixXd result=factor.solve(L);
        L=(result+result.transpose())*.5;
    }
    check(L.allFinite(),"Nonfinite correlated prior precision");
    for(double& x:mean) x*=alpha;
}
}
