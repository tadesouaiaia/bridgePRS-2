#pragma once
#include "bridge_stats.hpp"
namespace bridge {
inline double logistic_p(double z){return z>=0?1/(1+std::exp(-z)):std::exp(z)/(1+std::exp(z));}
inline double logistic_loss(double y,double z){return std::max(z,0.)-y*z+std::log1p(std::exp(-std::abs(z)));}
inline double binary_ve(const vector<double>&y,vector<double>x){
 check(!y.empty()&&x.size()==y.size(),"Mismatched binary outcomes and scores");
 for(double v:y)check(v==0||v==1,"Expected binary phenotype coded 0 and 1");
 const int n=y.size();
 double mu=mean(y);
 check(mu>0&&mu<1,"Binary phenotype must contain both classes");
 double m=mean(x),sx=0;
 for(auto&v:x){v-=m;sx+=v*v;}
 check(std::isfinite(sx),"Invalid score variance");
 if(sx<=1e-28)return 0;
 double scale=sqrt(sx/n);
 for(auto&v:x)v/=scale;
 double a=log(mu/(1-mu)),b=0,d0=0;
 for(double v:y)d0+=2*logistic_loss(v,a);
 double last=d0;
 for(int it=0;it<100;++it){
  double g0=0,g1=0,h00=0,h01=0,h11=0;
  for(int i=0;i<n;++i){
   double p=logistic_p(a+b*x[i]),w=p*(1-p),r=y[i]-p;
   g0+=r;g1+=r*x[i];h00+=w;h01+=w*x[i];h11+=w*x[i]*x[i];
  }
  double det=h00*h11-h01*h01;
  if(det<1e-20)break;
  double da=(h11*g0-h01*g1)/det,db=(h00*g1-h01*g0)/det;
  // Rare outcomes or high leverage can make a full Newton step increase
  // deviance by orders of magnitude. Never accept an uphill step.
  double dev=last;
  for(double step=1;step>=0x1p-48;step*=0.5){
   double aa=a+step*da,bb=b+step*db,candidate=0;
   for(int i=0;i<n;++i)candidate+=2*logistic_loss(y[i],aa+bb*x[i]);
   if(std::isfinite(candidate)&&candidate<=last){
    dev=candidate;a=aa;b=bb;break;
   }
  }
  bool converged=(last-dev)/(0.1+dev)<1e-8;
  last=dev;
  if(converged)break;
 }
 return -std::expm1((last-d0)/n)/(-std::expm1(-d0/n));
}
}
