// Cross-ancestry continuous shrinkage. Statistical background: Xu et al.,
// Nature Communications 16, 3841 (2025), doi:10.1038/s41467-025-59243-x.
// This implementation works in Z units with fixed unit sampling noise. It
// integrates each effect vector out of the local scale update and interleaves
// two parameterizations of the chromosome correlation matrix.
#include "chromosome_chain.hpp"
#include "split_normal.hpp"

namespace bridge::chain {
namespace {
using Eigen::MatrixXd;
using Eigen::VectorXd;
struct Random {
    std::mt19937_64 stream;
    SplitNormal gaussian;
    explicit Random(uint64_t seed):stream(seed){}
    double open(){return (double(stream()>>12)+.5)*0x1p-52;}
    double normal(){return gaussian(stream);}
    // Marsaglia and Tsang's rejection sampler for a unit-rate gamma.
    double gamma(double shape){
        const double offset=shape-1./3, step=1/std::sqrt(9*offset);
        while(true){
            double z=normal(), x=1+step*z;
            if(x<=0)continue;
            double v=x*x*x,u=open();
            if(u<1-.0331*z*z*z*z || std::log(u)<.5*z*z+offset*(1-v+std::log(v)))
                return offset*v;
        }
    }
};

// A bracket spanning the whole support avoids proposal-width adaptation.
// Invalid correlation matrices have log density minus infinity.
template<class Density>
double slice(double now,double upper,Random& random,const Density& logp){
    double level=logp(now)+std::log(random.open());
    if(!std::isfinite(level))throw std::runtime_error("Invalid density in joint fit");
    double left=0,right=upper;
    for(int i=0;i<256;i++){
        const double point=left+random.open()*(right-left);
        if(point>0 && point<upper && logp(point)>=level)return point;
        if(point==now)return now;
        if(point>now)right=point;
        else left=point;
    }
    throw std::runtime_error("Joint fit could not bracket a finite conditional draw");
}

struct Latent {
    MatrixXd effects;
    VectorXd scale;
    explicit Latent(const Region& r):effects(MatrixXd::Zero(r.z.rows(),r.z.cols())),
        scale(VectorXd::Constant(r.z.rows(),.01)){}
};

// If U is uniform then phi*(1/U^2-1) is beta-prime(1,1/2) times phi.
// Keep the uncapped scale in the hierarchy. Bound only the effect variance.
double local_scale(double u,double global){return global*(1-u)*(1+u)/(u*u);}

struct Rotation {
    int k;
    double eigen[4],axis[4][4];
    explicit Rotation(const MatrixXd& C):k(C.rows()){
        Eigen::SelfAdjointEigenSolver<MatrixXd> solver(C);
        check(solver.info()==Eigen::Success && solver.eigenvalues()[0]>0,
              "Joint correlation matrix lost positive definiteness");
        for(int j=0;j<k;j++){
            eigen[j]=solver.eigenvalues()[j];
            for(int p=0;p<k;p++)axis[j][p]=solver.eigenvectors()(p,j);
        }
    }
    // Conditional on all other sites, the vector of residual associations
    // has unit noise. Diagonalizing C reduces the update to k scalar normals.
    double site(const Region& region,Latent& state,int i,Random& gen,double global,bool bounded)const{
        double r[4]={},t[4]={},x[4]={};
        for(int p=0;p<k;p++){
            r[p]=region.z(i,p)+state.effects(i,p)
                 -region.ld[p].col(i).dot(state.effects.col(p));
        }
        for(int a=0;a<k;a++)for(int p=0;p<k;p++)t[a]+=axis[a][p]*r[p];
        auto integrated=[&](double u){
            const double variance=std::min(1.,local_scale(u,global));
            double ll=0;
            for(int a=0;a<k;a++){
                double q=eigen[a]*variance;
                ll+=t[a]*t[a]*(q/(1+q))-std::log1p(q);
            }
            return .5*ll;
        };
        double initial=std::sqrt(global/(global+state.scale[i]));
        double u;
        if(bounded){
            // Condition the joint prior on psi < 1 at every site. This truncates
            // the uniform coordinate. The global conditional given psi is unchanged.
            double left=std::sqrt(global/(global+1.));
            u=left+slice(initial-left,1.-left,gen,[&](double t){return integrated(left+t);});
        }else u=slice(initial,1.,gen,integrated);
        state.scale[i]=local_scale(u,global);
        double variance=std::min(1.,state.scale[i]), target=0;
        for(int a=0;a<k;a++){
            double q=variance*eigen[a];
            double shrink=q/(1+q),mu=shrink*t[a];
            target+=axis[a][0]*mu;
            double draw=mu+std::sqrt(shrink)*gen.normal();
            for(int p=0;p<k;p++)x[p]+=axis[a][p]*draw;
        }
        for(int p=0;p<k;p++)state.effects(i,p)=x[p];
        return target;
    }
};

template<class Score>
void update_pairs(MatrixXd& C,Random& gen,const Score& score){
    for(int p=1;p<C.rows();p++)for(int q=0;q<p;q++){
        double start=C(p,q);
        auto logp=[&](double value){
            C(p,q)=C(q,p)=value;
            Eigen::LLT<MatrixXd> factor(C);
            if(factor.info()!=Eigen::Success)return -std::numeric_limits<double>::infinity();
            return score(factor);
        };
        const double next=slice(start,.99,gen,logp);
        C(p,q)=C(q,p)=next;
    }
}

// White effects U = X L^-T, where C = L L^T, are independent of C a priori.
// For each population the likelihood at any admissible L is a quadratic in
// its row of L. Compute these small quadratics once for the entire chromosome.
void rotate_effects(const vector<Region>& regions,vector<Latent>& state,
                    MatrixXd& C,Random& gen){
    const int k=C.rows();
    MatrixXd old=C.llt().matrixL();
    MatrixXd linear=MatrixXd::Zero(k,k);
    vector<MatrixXd> quad(k,MatrixXd::Zero(k,k));
    for(size_t b=0;b<state.size();b++){
        MatrixXd& white=state[b].effects;
        old.triangularView<Eigen::Lower>().solveInPlace(white.transpose());
        linear.noalias()+=regions[b].z.transpose()*white;
        for(int p=0;p<k;p++)quad[p].noalias()+=white.transpose()*(regions[b].ld[p]*white);
    }
    update_pairs(C,gen,[&](const Eigen::LLT<MatrixXd>& factor){
        MatrixXd L=factor.matrixL();
        double value=0;
        for(int p=0;p<k;p++)
            value+=linear.row(p).dot(L.row(p))-.5*L.row(p).dot((quad[p]*L.row(p).transpose()).transpose());
        return value;
    });
    MatrixXd L=C.llt().matrixL();
    for(auto& s:state)s.effects=s.effects*L.transpose();
}

void condition_effects(const vector<Latent>& state,MatrixXd& C,Random& gen,int markers){
    int k=C.rows();
    MatrixXd scatter=MatrixXd::Zero(k,k);
    for(const auto& b:state){
        for(int i=0;i<b.effects.rows();i++){
            double inv=1/std::min(1.,b.scale[i]);
            for(int p=0;p<k;p++)for(int q=0;q<=p;q++)
                scatter(p,q)+=b.effects(i,p)*b.effects(i,q)*inv;
        }
    }
    for(int p=0;p<k;p++)for(int q=0;q<p;q++)scatter(q,p)=scatter(p,q);
    update_pairs(C,gen,[&](const Eigen::LLT<MatrixXd>& factor){
        MatrixXd L=factor.matrixL();
        return -markers*L.diagonal().array().log().sum()-.5*factor.solve(scatter).trace();
    });
}

double sample_global(const vector<Latent>& state,Random& gen,double global,int markers){
    // Gamma augmentation of the beta-prime scales and half-Cauchy prior on sqrt(phi).
    double rate=-std::log(gen.open())/(1+global);
    for(const auto& b:state)
        for(int i=0;i<b.scale.size();i++)rate+=gen.gamma(1.5)/(global+b.scale[i]);
    double value=gen.gamma(.5*(markers+1))/rate;
    check(value>0 && std::isfinite(value),"Nonfinite global shrinkage in joint fit");
    return value;
}
}

Draws sample(const vector<Region>& regions,const ChainOptions& opt,int chromosome){
    check(!regions.empty(),"No usable regions in chromosome "+std::to_string(chromosome));
    const int k=regions[0].z.cols();
    check(k>=1 && k<=4,"Continuous shrinkage requires one to four studies");
    int markers=0;
    Draws out;
    vector<Latent> state;
    for(const auto& region:regions){
        auto m=region.z.rows();
        check(m>0 && region.z.cols()==k && region.ld.size()==size_t(k) && region.z.allFinite(),
              "Invalid joint summary input");
        for(auto& R:region.ld)check(R.cols()==m && R.rows()==m && R.allFinite()
             && (R.diagonal().array()-1).abs().maxCoeff()<1e-10,"Invalid LD for joint fit");
        markers+=m;
        state.emplace_back(region);
        out.mean.push_back(VectorXd::Zero(m));
    }
    check(opt.sweeps>opt.warmup && opt.warmup>=0 && opt.thin>0 &&
          (opt.sweeps-opt.warmup)/opt.thin>=2,"Joint fit requires at least two retained draws");
    Random gen(uint64_t(opt.seed)+0x9e3779b97f4a7c15ULL*uint64_t(chromosome));
    MatrixXd C=MatrixXd::Identity(k,k);
    // With one study the correlation matrix is [1]. Keep the same local
    // and global scale draws as the multi-study sampler (Test 100).
    const bool estimate=k>1 && !opt.independent;
    if(estimate)C=.75*C+.25*MatrixXd::Ones(k,k);
    double global=.01;
    out.corr=out.sd=out.first=out.last=MatrixXd::Zero(k,k);
    const int half=((opt.sweeps-opt.warmup)/opt.thin)/2;
    for(int iter=1;iter<=opt.sweeps;iter++){
        bool keep=iter>opt.warmup && (iter-opt.warmup)%opt.thin==0;
        Rotation rotation(C);
        for(size_t b=0;b<regions.size();b++){
            const int m=regions[b].z.rows();
            for(int j=0;j<m;j++){
                const int i=iter%2?j:m-j-1;
                double expectation=rotation.site(regions[b],state[b],i,gen,global,opt.bounded);
                if(keep)out.mean[b][i]+=expectation;
            }
        }
        global=sample_global(state,gen,global,markers);
        if(estimate){
            condition_effects(state,C,gen,markers);
            if(iter%10==0)rotate_effects(regions,state,C,gen);
        }
        if(keep){
            out.retained++;
            (out.retained<=half?out.first:out.last)+=C;
            out.corr+=C;
            out.sd.array()+=C.array().square();
            out.global+=global;
        }
    }
    out.first/=half;
    out.last/=out.retained-half;
    out.corr/=out.retained;
    out.sd=(out.sd.array()/out.retained-out.corr.array().square()).max(0).sqrt().matrix();
    out.global/=out.retained;
    for(auto& x:out.mean){
        x/=out.retained;
        check(x.allFinite(),"Nonfinite effect in joint fit");
    }
    return out;
}
}
