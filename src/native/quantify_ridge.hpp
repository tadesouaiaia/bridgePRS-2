#pragma once
#include "bridge_stats.hpp"
#include "r_rng.hpp"
#include "logistic_ve.hpp"
#include <Eigen/Dense>
#include <glmnetpp>
#include <thread>
#include <atomic>
#include <mutex>
namespace bridge {
struct NativeParams{
 double sml=1e-5,eps=1e-6,big=9.9e35,rsqmax=.999,pmin=1e-9,exmx=250,bnorm_thr=1e-10,epsnr=1e-6;
 int mnlam=5,itrace=0,bnorm_mxit=100,mxitnr=25;
};
struct RidgePath{
 Eigen::VectorXd lam,a0;Eigen::MatrixXd beta;
};
inline RidgePath ridge_path(Eigen::MatrixXd x,Eigen::VectorXd y,bool positive){
 int n=x.rows(),p=x.cols(),nl=100,lmu=0,nlp=0,jerr=0;
 Eigen::VectorXd w=Eigen::VectorXd::Ones(n),vp=Eigen::VectorXd::Ones(p),ulam=Eigen::VectorXd::Zero(nl),a0=ulam,rsq=ulam,alm=ulam;
 Eigen::VectorXi jd=Eigen::VectorXi::Zero(1),ia=Eigen::VectorXi::Zero(p),nin=Eigen::VectorXi::Zero(nl);
 Eigen::MatrixXd cl(2,p),ca=Eigen::MatrixXd::Zero(p,nl);cl.row(0).setConstant(positive?0:-9.9e35);cl.row(1).setConstant(9.9e35);
 NativeParams par;if(positive)par.sml=0;
 glmnetpp::ElnetDriver<glmnetpp::util::glm_type::gaussian> d;
 d.fit(p>=500,0.,x,y,w,jd,vp,cl,p+1,p,nl,n<p?1e-2:1e-4,ulam,1e-7,true,true,100000,lmu,a0,ca,ia,nin,rsq,alm,nlp,jerr,[](int){},par);
 check(jerr<=0&&lmu>0,"glmnetpp failed "+std::to_string(jerr));RidgePath r;
 r.lam=alm.head(lmu);if(lmu>2)r.lam(0)=exp(2*log(r.lam(1))-log(r.lam(2)));
 r.a0=a0.head(lmu);r.beta=Eigen::MatrixXd::Zero(p,lmu);for(int j=0;j<lmu;j++)for(int i=0;i<nin(j);i++)r.beta(ia(i)-1,j)=ca(i,j);
 // glmnet's first, effectively infinite penalty can leave roundoff-sized
 // coefficients. Preserve the null model exactly when exporting weights.
 r.beta.col(0).setZero();  // flmin < 1 selects glmnetpp’s automatic path, starting at big.
 return r;
}
inline RidgePath logistic_ridge_path(Eigen::MatrixXd x,Eigen::VectorXd y,bool positive){
 int n=x.rows(),p=x.cols(),nl=100,lmu=0,nlp=0,jerr=0;
 Eigen::VectorXd vp=Eigen::VectorXd::Ones(p),ulam=Eigen::VectorXd::Zero(nl),dev=ulam,alm=ulam,ca=Eigen::VectorXd::Zero(p*nl);
 Eigen::MatrixXd yy(n,2),g=Eigen::MatrixXd::Zero(n,1),a0=Eigen::MatrixXd::Zero(1,nl),cl(2,p);
 yy.col(0)=y;yy.col(1)=Eigen::VectorXd::Ones(n)-y;cl.row(0).setConstant(positive?0:-9.9e35);cl.row(1).setConstant(9.9e35);
 Eigen::VectorXi jd=Eigen::VectorXi::Zero(1),ia=Eigen::VectorXi::Zero(p),nin=Eigen::VectorXi::Zero(nl);
 NativeParams par;if(positive)par.sml=0;double dev0=0;
 glmnetpp::ElnetDriver<glmnetpp::util::glm_type::binomial> d;
 d.fit(0.,x,yy,g,jd,vp,cl,p+1,p,nl,n<p?1e-2:1e-4,ulam,1e-7,true,true,100000,0,lmu,a0,ca,ia,nin,dev0,dev,alm,nlp,jerr,[](int){},par);
 check(jerr<=0&&lmu>0,"binomial glmnetpp failed "+std::to_string(jerr));RidgePath r;
 r.lam=alm.head(lmu);if(lmu>2)r.lam(0)=exp(2*log(r.lam(1))-log(r.lam(2)));
 r.a0=a0.row(0).head(lmu).transpose();r.beta=Eigen::MatrixXd::Zero(p,lmu);for(int j=0;j<lmu;j++)for(int i=0;i<nin(j);i++)r.beta(ia(i)-1,j)=ca(i+p*j);
 // glmnet's first, effectively infinite penalty can leave roundoff-sized
 // coefficients. Preserve the null model exactly when exporting weights.
 r.beta.col(0).setZero();  // flmin < 1 selects glmnetpp’s automatic path, starting at big.
 return r;
}
inline Eigen::VectorXd ridge_pred(const RidgePath&r,const Eigen::RowVectorXd&x,const Eigen::VectorXd&lam){
 Eigen::VectorXd native=(x*r.beta).transpose()+r.a0,ret(lam.size());for(int i=0;i<lam.size();i++){
 double v=lam(i);if(v>=r.lam(0)){ret(i)=native(0);continue;}int j=1;while(j<r.lam.size()&&r.lam(j)>v)j++;if(j==r.lam.size()){ret(i)=native(j-1);continue;}double f=(v-r.lam(j))/(r.lam(j-1)-r.lam(j));ret(i)=f*native(j-1)+(1-f)*native(j);}
 return ret;
}
struct RidgeCV{Eigen::VectorXd beta;double intercept,lambda,cvm,cvsd;};
inline RidgeCV ridge_cv(const Eigen::MatrixXd&x,const Eigen::VectorXd&y,bool positive,int nf,int threads,Rrng&rng,bool binary=false){
 auto full=binary?logistic_ridge_path(x,y,positive):ridge_path(x,y,positive);int n=x.rows(),p=x.cols(),k=full.lam.size();auto perm=rng.permutation(n);vector<int> folds;for(int i:perm)folds.push_back(i%nf);Eigen::MatrixXd err(n,k);std::atomic<int> next{0};std::exception_ptr ep;std::mutex mx;vector<std::thread> jobs;
 for(int t=0;t<std::max(1,threads);t++)jobs.emplace_back([&]{try{for(;;){int f=next++;if(f>=nf)break;int m=std::count(folds.begin(),folds.end(),f);Eigen::MatrixXd xx(n-m,p);Eigen::VectorXd yy(n-m);int at=0;for(int i=0;i<n;i++)if(folds[i]!=f){xx.row(at)=x.row(i);yy(at++)=y(i);}auto fit=binary?logistic_ridge_path(std::move(xx),std::move(yy),positive):ridge_path(std::move(xx),std::move(yy),positive);for(int i=0;i<n;i++)if(folds[i]==f){auto pred=ridge_pred(fit,x.row(i),full.lam);if(binary){for(int j=0;j<k;j++){double p=std::clamp(logistic_p(pred(j)),1e-5,1-1e-5);err(i,j)=-2*(y(i)*log(p)+(1-y(i))*log1p(-p));}}else err.row(i)=(pred.array()-y(i)).square().matrix().transpose();}}}catch(...){std::lock_guard<std::mutex> lock(mx);if(!ep)ep=std::current_exception();}});for(auto&t:jobs)t.join();if(ep)std::rethrow_exception(ep);
 Eigen::RowVectorXd mean=err.colwise().mean();Eigen::Index imin;mean.minCoeff(&imin);double sd=std::sqrt((err.col(imin).array()-mean(imin)).square().mean()/(n-1));return {full.beta.col(imin),full.a0(imin),full.lam(imin),mean(imin),sd};
}
}
