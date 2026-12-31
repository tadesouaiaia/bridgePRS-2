#include <array>
#include "bridge_stats.hpp"
#include "r_rng.hpp"
#include <Eigen/Dense>
#include <memory>
#include <numeric>
using namespace bridge;
using namespace std;
using Mat=Eigen::MatrixXd; using V=Eigen::VectorXd;
using Rows=vector<vector<string>>;
using Idx=unordered_map<string,int>;
extern "C" void dsyevr_(const char*,const char*,const char*,int*,double*,int*,double*,double*,int*,int*,double*,int*,double*,double*,int*,int*,double*,int*,int*,int*,int*);
#ifndef BRIDGE_SYSTEM_LAPACK
void portableEigen(const Mat&,V&,Mat&);
#endif
namespace {
double upperQuant(double p){
 check(p>0&&p<=.5,"Invalid tail probability");
 double a=0,b=39;
 for(int i=0;i<60;i++){double m=(a+b)*.5;if(.5*erfc(m/sqrt(2.))>p)a=m;else b=m;}
 return (a+b)*.5;
}
double normal(Rrng&r){
 double u=(floor(134217728.*r.uniform())+r.uniform())/134217728.;
 return u<.5?-upperQuant(u):upperQuant(1-u);
}
// MASS::mvrnorm uses descending eigenvalues and multiplies a column-major normal matrix.
Mat draw(Mat a,int folds,Rrng&r,bool symmetric){
 int n=a.rows(),sz=40*n,is=12*n,info,count,lo=1,hi=n;
 Mat z(n,n),g(n,folds);V w(n),tmp(sz);vector<int> supp(2*n),iw(is);double zero=0;
 if(n==1){z(0,0)=1;w(0)=a(0,0);}
#ifdef BRIDGE_SYSTEM_LAPACK
 else {dsyevr_("V","A","L",&n,a.data(),&n,&zero,&zero,&lo,&hi,&zero,&count,w.data(),z.data(),&n,supp.data(),tmp.data(),&sz,iw.data(),&is,&info);check(!info&&count==n,"LD eigensolver failed");}
#else
 else portableEigen(a,w,z);
#endif
 check(w.minCoeff()>=-1e-6*abs(w(n-1)),"Indefinite split covariance");
 if(symmetric){
  // The principal square root is invariant to eigenvector signs and to
  // orthogonal basis changes within repeated-eigenvalue subspaces.
  for(int j=n-1;j>=0;--j)for(int k=0;k<folds;++k)g(j,k)=normal(r);
  const double tiny=64*n*numeric_limits<double>::epsilon()*abs(w(n-1));
  Mat transformed=z.transpose()*g;
  for(int j=0;j<n;++j)transformed.row(j)*=w(j)>tiny?sqrt(w(j)):0.;
  return z*transformed;
 }
 for(int j=n-1;j>=0;j--)for(int k=0;k<folds;k++)g(j,k)=normal(r)*sqrt(max(0.,w(j)));
 return z*g;
}
struct Ref{
 Bed b;vector<size_t> ids;bool strand;
 Ref(const Args&a,string c):b(a.req("--bfile")+c),strand(a.flag("--strand.check")){
 vector<string> ii;for(auto&r:Table(a.req("--ld.ids"),false).rows)ii.push_back(r.at(1));ids=b.ids(ii);check(ids.size()>=10,"LD sample too small");}
 Mat ld(const Rows&rows,const vector<int>&ix){
 int n=ix.size();Mat M(n,n);vector<vector<double>> xs(n);
 for(int i=0;i<n;i++){auto&r=rows[ix[i]];size_t j=b.vi.at(r[0]);auto&v=b.variants[j];int sign=allele_switch(v.a1,v.a0,r[1],r[2],strand);check(sign!=0,"Allele mismatch "+r[0]);
 // Use the same reference people for every entry of the Gram matrix.
 // Pairwise deletion can make the LD covariance indefinite.
 for(auto u:ids)xs[i].push_back(sign*b.dose(j,u));
 if(any_of(xs[i].begin(),xs[i].end(),[](double z){return isnan(z);})){
  double sum=0;size_t count=0;
  for(double z:xs[i])if(isfinite(z)){sum+=z;count++;}
  check(count>0,"No called LD genotypes for "+r[0]);
  for(auto&z:xs[i])if(isnan(z))z=sum/count;
 }
 for(int k=0;k<=i;k++)M(i,k)=M(k,i)=cov(xs[i],xs[k]);}return M;}
};
vector<vector<int>> blocks(const string&root,string c,const Rows&r){
 Table b(root+"/chr"+c+".blocks.det.gz");Idx id;for(int i=0;i<int(r.size());i++)id.emplace(r[i][0],i);
 vector<vector<int>> v;vector<bool> used(r.size());
 for(auto&x:b.rows){vector<int> g;for(auto&s:split(x[b.col("SNPS")],'|'))if(id.count(s)){int i=id.at(s);check(!used[i],"Overlapping blocks");g.push_back(i);used[i]=true;}sort(g.begin(),g.end());if(g.size())v.push_back(g);}
 for(int i=0;i<int(r.size());i++)if(!used[i])v.push_back({i});return v;
}
vector<int> prune(const Mat&D){
 Mat C=D;int n=D.rows();vector<int> ok;
 for(int i=0;i<n;i++){if(D(i,i)>0)ok.push_back(i);for(int j=0;j<n;j++)C(i,j)=i==j?0:abs(D(i,j))/sqrt(D(i,i)*D(j,j));}
 while(true){int a=-1,b=-1;double m=.995;for(int j:ok)for(int i:ok)if(C(i,j)>m){m=C(i,j);a=i;b=j;}if(a<0)return ok;
 double d=0;for(int k:ok)d+=C(a,k)-C(b,k);ok.erase(find(ok.begin(),ok.end(),d>0?a:b));}
}
void subset(const Args&a){
 string rootMode=a.get("--split-root","symmetric");
 check(rootMode=="legacy" || rootMode=="symmetric","Invalid --split-root");
 const bool symmetric=rootMode=="symmetric";
 int nf=stoi(a.get("--n.folds","1")),start=stoi(a.get("--fold","1"));double N=num(a.req("--N.pop")),p=num(a.req("--prop.train")),q=num(a.req("--prop.test"));
 check(nf>0&&p>0&&q>0&&p+q<1&&N>0&&isfinite(N),"Invalid fold design");
 Rrng rng(stoul(a.get("--seed","20261218")));auto qc=Table(a.req("--qc.snplist"),false).rows;
 for(int ch:chromosomes()){string c=to_string(ch);Ref ref(a,c);Table t(a.req("--sumstats")+c+a.req("--by.chr.sumstats"));
 int si=t.col(a.get("--sumstats.snpID","SNP")),ea=t.col(a.get("--sumstats.allele1ID","ALLELE1")),ra=t.col(a.get("--sumstats.allele0ID","ALLELE0")),be=t.col(a.get("--sumstats.betaID","BETA")),pi=t.col(a.get("--sumstats.P","P"));
 Idx id;Rows rows;double minp=1;
 for(int i=0;i<int(t.rows.size());i++){auto&r=t.rows[i];double pv=num(r[pi]);if(pv>0)minp=min(minp,pv);if(pv>=0&&(pv<1||(pv==1&&t.idx.count("SPLIT_SE")))&&isfinite(num(r[be]))&&ref.b.vi.count(r[si])&&(!ref.strand||unambiguous(r[ea],r[ra])))id.emplace(r[si],i);}
 for(auto&x:qc)if(id.count(x[0])){auto&r=t.rows[id.at(x[0])];rows.push_back({x[0],r[ea],r[ra],r[be],r[pi]});if(t.idx.count("SPLIT_SE"))rows.back().push_back(r[t.col("SPLIT_SE")]);id.erase(x[0]);}
 vector<vector<string>> out(nf,vector<string>(rows.size()));
 size_t retained=0;
 for(auto&ix:blocks(a.req("--blockdir"),c,rows)){
 Mat L=ref.ld(rows,ix);auto keep=prune(L);int k=keep.size();retained+=k;if(!k)continue;
 Mat D(k,k);V se(k),xy(k);vector<int> idx;
 for(int i=0;i<k;i++){idx.push_back(ix[keep[i]]);auto&r=rows[idx.back()];for(int j=0;j<k;j++)D(i,j)=L(keep[i],keep[j]);double beta=num(r[3]),pv=num(r[4]);if(r.size()>5)se(i)=num(r[5]);
 else{
  // Underflowed P values can borrow a positive minimum only if one exists.
  const double tail=(pv?pv:minp)*.5;
  check(tail>0&&tail<.5,"Cannot reconstruct SE for "+r[0]+" on chromosome "+c+
        ". Supply representable P values. Zero P needs a positive chromosome minimum below one.");
  se(i)=abs(beta)/upperQuant(tail);
 }
 // An undefined beta/SE ratio cannot be serialized as a valid simulated GWAS.
 if(!(se(i)>0&&isfinite(se(i))))
  throw runtime_error("Cannot reconstruct a finite positive SE for "+r[0]+" on chromosome "+c+
                      ". Check the unrounded GWAS effect and P value.");
 xy(i)=N*D(i,i)*beta;}
 Mat A=D;for(int i=0;i<k;i++)for(int j=0;j<k;j++)A(i,j)*=N*N*min(se(i)*se(i)*D(i,i),se(j)*se(j)*D(j,j));
 Mat u=draw(A*(p*(1-p)),nf,rng,symmetric),v=draw(A*(q*(1-p-q)/(1-p)),nf,rng,symmetric);
 for(int i=0;i<k;i++)for(int f=0;f<nf;f++){
 double tr=p*xy(i)+u(i,f),te=(xy(i)-tr)*q/(1-p)+v(i,f),b=tr/(D(i,i)*N*p),s=se(i)/sqrt(p);
 auto&r=rows[idx[i]];bool flip=a.flag("--legacy.swap");
 out[f][idx[i]]=join({r[0],r[flip?2:1],r[flip?1:2],fmt(b),fmt(s),fmt(erfc(abs(b/s)/sqrt(2.))),fmt(te),fmt(xy(i)-tr-te)},' ');
 }}
 cerr<<"SPLIT_SUPPORT chr="<<c<<" retained="<<retained<<" excluded="<<t.rows.size()-retained
     <<" qc_or_input="<<t.rows.size()-rows.size()<<" LD_pruned="<<rows.size()-retained<<"\n";
 for(int f=0;f<nf;f++){string dir=a.req("--workdir")+"/fold"+to_string(start+f)+"/sumstat_subset/";fs::create_directories(dir);Writer w(dir+"chr"+c+".dat.gz");w.line("SNP ALLELE1 ALLELE0 BETA SE P XtY.2 XtY.3");for(auto&s:out[f])if(s.size())w.line(s);}
 }}
string label(double x){char b[40];snprintf(b,sizeof b,"%.0e",x);return x<=.0001?b:fmt(x);}
// The optional covariance bins affect the final target pool only. Use BIM
// positions, retain allele orientation, and keep all members of a bin together.
vector<vector<int>> scoreBlocks(const Args&a,string c,const Rows& rows,const Ref& ref){
 string width=a.get("--score-ld-kb","0");
 check(!width.empty()&&width.size()<=5&&width.find_first_not_of("0123456789")==string::npos&&stoi(width)<=10000,"Invalid --score-ld-kb");
 long long span=1000LL*stoi(width);
 if(!span)return blocks(a.req("--blockdir"),c,rows);
 Table bim(a.req("--bfile")+c+".bim",false);
 map<long long,vector<int>> bins;
 for(int i=0;i<int(rows.size());++i){
  auto& v=bim.rows.at(ref.b.vi.at(rows[i][0]));
  auto pos=stoll(v.at(3));
  check(pos>0,"Missing or invalid base-pair position for "+rows[i][0]);
  bins[(pos-1)/span].push_back(i);
 }
 vector<vector<int>> result;
 for(auto& item:bins)result.push_back(std::move(item.second));
 return result;
}
#include "refit_moments.hpp"
void weights(const Args&a){
 string refit=a.get("--refit-var","");
 const bool diag=!refit.empty();
 check(!diag||refit=="chr","Unknown base score variance estimator");
 V diagVar;
 string dir=a.req("--workdir")+"/fold"+a.req("--fold")+"/";string dest=dir+"prs_sumstats/";fs::create_directories(dest);
 size_t lociRows=0;
 vector<string> st={a.req("--stage1")},prefix={"beta_"};
 // A missing family leaves its slot vacant. Later families keep their labels.
 for(int stage=2;stage<=4;++stage){
  auto stem=a.get("--stage"+to_string(stage));if(stem.empty())continue;
  st.push_back(stem);prefix.push_back(stage==4?"third_":stage==3?"extra_":"beta_");
 }
 auto pv=numbers(a.get("--p.thresh","1e-1,1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8"));
 vector<string> names;Mat S;V u,v;ofstream file;
 if(!diag){file.open(dest+"snp_weights.dat");check(bool(file),"weights output");}
 for(int ch:chromosomes()){
 string c=to_string(ch);Ref ref(a,c);Table ss(dir+"sumstat_subset/chr"+c+".dat.gz");Idx index,pos;Rows rows;vector<Table> ts;
 for(int i=0;i<int(ss.rows.size());i++)index.emplace(ss.rows[i][0],i);
 vector<string> cols;
 for(int j=0;j<int(st.size());j++){
 ts.emplace_back(st[j]+"_beta_bar_chr"+c+".txt.gz");auto&t=ts.back();
 for(auto&r:t.rows){auto id=r[t.col("snp")];if(!pos.count(id)){pos[id]=rows.size();rows.push_back(ss.rows.at(index.at(id)));}}
 for(auto cut:pv)for(auto&h:t.header)if(h.rfind("beta.bar_",0)==0)cols.push_back(prefix[j]+h.substr(9)+"_"+label(cut));
 }
 cerr<<"SCORE_SUPPORT chr="<<c<<" stage1="<<ts.front().rows.size()<<" union="<<rows.size()<<"\n";
 lociRows+=rows.size();
 int m=cols.size(),n=rows.size();if(names.empty()){names=cols;
 if(diag)diagVar=V::Zero(m);else S=Mat::Zero(m,m);
 u=v=V::Zero(m);if(!diag)file<<"rownames,ALLELE1,ALLELE0,"<<join(names)<<"\n";}check(names==cols,"Model grid mismatch");
 Mat W=Mat::Zero(n,m);int col=0;
 for(auto&t:ts){for(auto cut:pv)for(int j=0;j<int(t.header.size());j++)if(t.header[j].rfind("beta.bar_",0)==0){
 for(auto&r:t.rows)if(num(r[t.col("p.value")])<cut){int i=pos.at(r[t.col("snp")]);int sign=allele_switch(rows[i][1],rows[i][2],r[t.col("effect.allele")],r[t.col("ref.allele")],ref.strand);check(sign!=0,"Weight allele mismatch");W(i,col)=sign*num(r[j]);}col++;}}
 if(refit=="chr"){
  diagVar+=chromosomeVariance(ref,rows,W);
 }else{
 Mat LW=Mat::Zero(n,m);
 for(auto&ix:scoreBlocks(a,c,rows,ref)){
 Mat D=ref.ld(rows,ix);for(int i=0;i<D.rows();i++)for(int j=0;j<D.cols();j++)LW.row(ix[i])+=D(i,j)*W.row(ix[j]);}
 S.noalias()+=W.transpose()*LW;
 }
 for(int i=0;i<n;i++){auto&r=rows[i];u+=num(r[6])*W.row(i).transpose();v+=num(r[7])*W.row(i).transpose();if(diag)continue;file<<r[0]<<","<<r[1]<<","<<r[2];for(int j=0;j<m;j++)file<<","<<fmt(W(i,j));file<<"\n";}
 }
 if(diag){
  check(u.allFinite()&&v.allFinite()&&diagVar.allFinite(),"Nonfinite base score moments");
  ofstream out(dest+"refit_grid.tsv");
  out<<"model\tcross\tvariance\tsnps\n"<<setprecision(17);
  for(int i=0;i<diagVar.size();++i){
   check(diagVar(i)>=0,"Negative base score variance");
   out<<names[i]<<"\t"<<u(i)+v(i)<<"\t"<<diagVar(i)<<"\t"<<lociRows<<"\n";
  }
  out.close();check(bool(out),"Cannot save refit grid");return;
 }
 ofstream m2(dest+"betatXtY_2.dat"),m3(dest+"betatXtY_3.dat"),sig(dest+"Sigma_prs.dat");int best=-1;double maximum=-1;
 for(int i=0;i<S.rows();i++)sig<<(i?",":"")<<"V"<<i+1;sig<<"\n";
 for(int i=0;i<S.rows();i++){m2<<names[i]<<" "<<fmt(u(i))<<"\n";m3<<names[i]<<" "<<fmt(v(i))<<"\n";
 for(int j=0;j<S.rows();j++)sig<<(j?",":"")<<fmt(S(i,j));sig<<"\n";
 if(S(i,i)>0){double score=pow(u(i)+v(i),2)/S(i,i);if(score>maximum){maximum=score;best=i;}}}
 // A valid, header-only effect table is different from a missing file,
 // a zero-variance fit with selected loci, or an invalid numerical result.
 if(!lociRows && !names.empty() && a.flag("--allow-no-loci")){
  ofstream out(dest+"empty_fold.txt");
  out<<"NO_LOCI\n";out.close();
  check(bool(out),"Cannot record empty fold");
  return;
 }
 check(best>=0,"No nonconstant scores");auto b=split(names[best],'_');ofstream opt(dest+"best_model_params.dat");opt<<"S.opt lambda.opt p.opt\n"<<(b.size()==4?b[2]:"NA")<<" "<<b[1]<<" "<<b.back()<<"\n";
}
struct Fit{
 int nonconstant=0,pass2=0,pass3=0;
 vector<int> idx;V norm,u,v;Mat S;double lambda=0,r2=-INFINITY;
 bool rescued=false;
 V coef(double l,double n,bool all){
  Mat A=n*S;
  A.diagonal().array()+=rescued?lambda:l;
  V y=u;if(all)y+=v;
  V result=A.ldlt().solve(y);
  if(rescued)check(result.allFinite() && result.squaredNorm()>0,"Invalid rescue weights");
  return result;
 }
 // Last-resort experimental policies. A rescue uses only the two pseudo-split
 // moments and LD covariance. Strict candidate counts remain unchanged.
 bool recover(const vector<string>&names,const Mat&C,const V&x,const V&y,
              const string&policy,double nt,double n2,string&source){
  vector<int> pool;
  double agreement[2]={-INFINITY,-INFINITY};
  auto prior=[&](int i){return split(names.at(i),'_').size()!=4;};
  for(int i=0;i<x.size();++i){
   if(!(C(i,i)>0 && x(i)+y(i)>0))continue;
   if(policy=="positive" && !(x(i)>0 && y(i)>0))continue;
   int j=prior(i);
   agreement[j]=max(agreement[j],min(x(i)/sqrt(n2),y(i)/sqrt(nt-n2))/sqrt(C(i,i)));
   pool.push_back(i);
  }
  if(pool.empty())return false;
  bool usePrior=agreement[1]>agreement[0];
  source="rescue_"+policy;
  if(policy=="adaptive")source+=usePrior?"_prior":"_target";
  for(int i:pool)if(policy!="adaptive" || prior(i)==usePrior)idx.push_back(i);
  int k=idx.size();
  if(!k)return false;
  rescued=true;norm.resize(k);u.resize(k);v.resize(k);S.resize(k,k);
  for(int i=0;i<k;i++){
   int j=idx[i];norm(i)=1/sqrt(C(j,j));u(i)=norm(i)*x(j);v(i)=norm(i)*y(j);
   for(int r=0;r<=i;r++)S(i,r)=S(r,i)=C(j,idx[r])*norm(i)*norm(r);
  }
  lambda=.1*k*nt;
  return true;
 }
 double objective(double l,double n){V w=coef(l,n,false);return 2*log(abs(w.dot(v)))-log(w.dot(S*w));}
 void init(const vector<string>&names,const Mat&C,const V&x,const V&y,int type,double n,bool refine){
 double a=0,b=0;vector<int> cand;
 for(int i=0;i<x.size();i++){
 bool first=split(names[i],'_').size()==4;
 if((type==0&&!first)||(type==1&&first)||C(i,i)<=0)continue;
 if(x(i)>0)a=max(a,x(i)*x(i)/C(i,i));if(y(i)>0)b=max(b,y(i)*y(i)/C(i,i));cand.push_back(i);}
 nonconstant=cand.size();
 for(int i:cand){
  bool keep2=x(i)>0&&x(i)*x(i)>.2*a*C(i,i);
  bool keep3=y(i)>0&&y(i)*y(i)>.2*b*C(i,i);
  pass2+=keep2;pass3+=keep3;
  if(keep2&&keep3)idx.push_back(i);
 }
 int k=idx.size();if(!k)return;S.resize(k,k);norm.resize(k);u.resize(k);v.resize(k);
 for(int i=0;i<k;i++){int j=idx[i];norm(i)=1/sqrt(C(j,j));u(i)=norm(i)*x(j);v(i)=norm(i)*y(j);for(int h=0;h<=i;h++)S(i,h)=S(h,i)=C(j,idx[h])*norm(i)*norm(h);}
 // Brent bounded maximization, matching R optimise's default tolerance.
 double lo=1,hi=10*n,g=(3-sqrt(5.))/2,z=lo+g*(hi-lo),w=z,t=z,f=objective(z,n),fw=f,ft=f,d=0,e=0;
 // Ridge only changes the scale if u lies in a single eigenspace of S.
 // The log ratio is then constant. Retain the initial interior point
 // rather than optimizing numerical noise (notably with one survivor).
 V su=S*u;
 double eigen=u.dot(su)/u.squaredNorm();
 if(k==1 || (su-eigen*u).norm()<=64*std::numeric_limits<double>::epsilon()*su.norm()){
  lambda=z;r2=f;
  cerr<<"FLAT_RIDGE_OBJECTIVE candidates="<<k<<" lambda="<<lambda<<endl;
  return;
 }
 for(int step=0;step<120;step++){double mid=(lo+hi)*.5,tol=1.4901161193847656e-8*abs(z)+.0001220703125/3;
 if(abs(z-mid)<=2*tol-(hi-lo)/2)break;
 double p=0,q=0,r=0;
 if(abs(e)>tol){r=(z-w)*(f-ft);q=(z-t)*(f-fw);p=(z-t)*q-(z-w)*r;q=2*(q-r);if(q>0)p=-p;else q=-q;r=e;e=d;}
 if(abs(p)<abs(.5*q*r)&&p>q*(lo-z)&&p<q*(hi-z)){d=p/q;if(z+d-lo<2*tol||hi-z-d<2*tol)d=copysign(tol,mid-z);}
 else{e=z<mid?hi-z:lo-z;d=g*e;}
 double j=z+(abs(d)>=tol?d:copysign(tol,d)),fj=objective(j,n);
 if(fj>=f){if(j<z)hi=z;else lo=z;t=w;ft=fw;w=z;fw=f;z=j;f=fj;}
 else{if(j<z)lo=j;else hi=j;if(fj>=fw||w==z){t=w;ft=fw;w=j;fw=fj;}else if(fj>=ft||t==z||t==w){t=j;ft=fj;}}}
 if(refine){
  // Resolve the stationary point near Brent's answer.
  // Derivative of log[(w'v)^2/(w'Sw)] with w=(nS+lI)^-1 u.
  auto gradient=[&](double l){
    Mat A=n*S;
    A.diagonal().array()+=l;
    auto solver=A.ldlt();
    V ww=solver.solve(u),h=solver.solve(ww),sw=S*ww;
    return 2*(h.dot(sw)/ww.dot(sw)-h.dot(v)/ww.dot(v));
  };
  const double radius=max(0.01,1e-4*z);
  double left=max(1.,z-radius),right=min(10*n,z+radius);
  double fl=gradient(left),fr=gradient(right);
  double trial=z;
  if(isfinite(fl)&&isfinite(fr)){
    if(left==1. && fl<=0 && fr<=0)trial=left;
    else if(right==10*n && fl>=0 && fr>=0)trial=right;
    else if(fl>0 && fr<0){
      for(int it=0;it<32;it++){
        double at=(left+right)/2,gr=gradient(at);
        if(!isfinite(gr))break;
        if(gr>0)left=at;else right=at;
      }
      trial=(left+right)/2;
    }
    double score=objective(trial,n);
    if(isfinite(score) && score>=f-1e-12){z=trial;f=score;}
  }
 }
 lambda=z;r2=f;
 }
};
void pool(const Args&a){
 string search=a.get("--ridge-search","refined");
 check(search=="legacy"||search=="refined","Invalid --ridge-search");
 string policy=a.get("--empty-fold","skip");
 check(policy=="skip"||policy=="stop"||policy=="positive"||policy=="ridge"||policy=="adaptive","Invalid --empty-fold policy");
 string root=a.req("--workdir")+"/";int nf=stoi(a.req("--n.folds"));check(nf>0,"Need folds");
 vector<bool> absent(nf,false);
 if(!a.get("--absent-base-folds").empty()){
  check(policy=="skip","An empty base fold requires --empty-fold skip");
  for(auto& s:split(a.get("--absent-base-folds"),',')){
   int f=stoi(s);
   check(s==to_string(f)&&f>0&&f<=nf&&!absent[f-1],"Invalid absent base fold");
   absent[f-1]=true;
  }
 }
 double N=num(a.req("--N.pop")),n=N*num(a.req("--prop.test")),nt=N*(1-num(a.req("--prop.train")));
 check(nt>n && n>0,"Invalid pooling proportions");
 vector<vector<Fit>> fits(nf,vector<Fit>(3));vector<vector<string>> names(nf);vector<int> votes(3);vector<string> order;map<string,double> scores;vector<int> winners;
 ofstream audit(root+"fold_selection.tsv"),screen(root+"fold_screen.tsv");
 check(audit&&screen,"Cannot write target fold diagnostics");
 screen<<"fold\tfamily\tnonconstant\tpass_split2\tpass_split3\tpass_both\n";
 audit<<"fold\ttarget_eligible\tprior_eligible\tjoint_eligible\tpooled_source\n";
 ofstream stats(root+"r2_model.dat");stats<<"V1 V2 V3\n";
 for(int f=0;f<nf;f++){string d=root+"fold"+to_string(f+1)+"/prs_sumstats/";
 if(absent[f]&&!fs::exists(d+"betatXtY_2.dat")){
  audit<<f+1<<"\t0\t0\t0\tskipped\n";
  for(auto family:{"target","prior","joint"})screen<<f+1<<"\t"<<family<<"\t0\t0\t0\t0\n";
  stats<<"NA NA NA\n";
  continue;
 }
 if(absent[f])cerr<<"EMPTY_BASE_FOLD="<<f+1<<" keeping available target moments\n";
 Table x(d+"betatXtY_2.dat",false),y(d+"betatXtY_3.dat",false),s(d+"Sigma_prs.dat");int m=x.rows.size();Mat C(m,m);V X(m),Y(m);
 for(int i=0;i<m;i++){names[f].push_back(x.rows[i][0]);X(i)=num(x.rows[i][1]);Y(i)=num(y.rows[i][1]);for(int j=0;j<m;j++)C(i,j)=num(s.rows.at(i).at(j));}
 int win=0;for(int t=0;t<3;t++){auto&h=fits[f][t];h.init(names[f],C,X,Y,t,n,search=="refined");if(h.r2>fits[f][win].r2)win=t;stats<<(t?" ":"")<<(h.idx.empty()?"NA":fmt(h.r2));}stats<<"\n";
 const char* family[]={"target","prior","joint"};
 for(int t=0;t<3;++t){
  const auto&fit=fits[f][t];
  screen<<f+1<<"\t"<<family[t]<<"\t"<<fit.nonconstant<<"\t"<<fit.pass2<<"\t"<<fit.pass3<<"\t"<<fit.idx.size()<<"\n";
 }
 // Preserve the original screen. If the joint screen is empty, use the
 // winning within-family fit, with no reference to validation phenotypes.
 auto&h=fits[f][2];
 string source=(!fits[f][1].nonconstant&&fits[f][0].nonconstant)?"target_only":"joint";
 int strictJoint=h.idx.size();
 const bool empty=h.idx.empty() && fits[f][0].idx.empty() && fits[f][1].idx.empty();
 // A failed split contributes neither a vote, a penalty, nor SNP weights.
 // Accept only candidates that meet the original screen on both partitions.
 if(empty && policy=="skip"){
   audit<<f+1<<"\t0\t0\t0\tskipped\n";
   continue;
 }
 if(empty && policy!="stop" && h.recover(names[f],C,X,Y,policy,nt,n,source)){
   if(none_of(names[f].begin(),names[f].end(),[](const string&name){return split(name,'_').size()!=4;}))
    fits[f][0]=h;
   cerr<<"WARNING EXPERIMENTAL_RESCUE fold="<<f+1<<" source="<<source
       <<" candidates="<<h.idx.size()<<" lambda="<<h.lambda<<endl;
 }else if(h.idx.empty()){
   if(fits[f][win].idx.empty()||!isfinite(fits[f][win].r2))
    audit<<f+1<<"\t"<<fits[f][0].idx.size()<<"\t"<<fits[f][1].idx.size()<<"\t0\tfailed\n";
   check(!fits[f][win].idx.empty()&&isfinite(fits[f][win].r2),
         "No eligible model in any family in fold "+to_string(f+1)+". Joint candidates passing each split: "+
         to_string(h.pass2)+" and "+to_string(h.pass3)+", overlap 0. No weights produced. See "+root+"fold_screen.tsv");
   source=win==0?"target_only":"prior_only";
   cerr<<"WARNING FOLD="<<f+1<<" JOINT_EMPTY FALLBACK="<<source<<endl;
 }
 if(!h.rescued){votes[win]++;winners.push_back(win);}
 audit<<f+1<<"\t"<<(h.rescued?0:fits[f][0].idx.size())<<"\t"<<fits[f][1].idx.size()<<"\t"<<strictJoint<<"\t"<<source<<"\n";
 if(h.idx.empty())h=fits[f][win];
 for(int i=0;i<int(h.idx.size());i++){auto key=names[f][h.idx[i]];if(!scores.count(key))order.push_back(key);scores[key]+=2*log(abs(h.u(i)+h.v(i)));}}
 int used=0;
 for(const auto& fit:fits)used+=!fit[2].idx.empty();
 check(used>0,"No eligible model in any family across "+to_string(nf)+" folds. No weights produced. See "+root+"fold_screen.tsv");
 if(used<nf)cerr<<"WARNING used "<<used<<" of "<<nf<<" folds. See "<<root<<"fold_selection.tsv"<<endl;
 int winner=winners.empty()?2:winners.front();for(int j:winners)if(votes[j]>votes[winner])winner=j;
 vector<double> ls;for(auto&f:fits)if(!f[2].rescued&&f[winner].lambda>0)ls.push_back(f[winner].lambda);if(winners.empty())ls.push_back(fits.front()[2].lambda);check(!ls.empty(),"No usable ridge parameters");sort(ls.begin(),ls.end());double lambda=(ls[(ls.size()-1)/2]+ls[ls.size()/2])/2;
 string best=order.at(0);for(auto&k:order)if(scores[k]>scores[best])best=k;
 vector<string> ids;map<string,pair<string,string>> alleles;map<string,array<double,4>> total;
 for(int f=0;f<nf;f++){
 if(fits[f][2].idx.empty())continue;
 Table w(root+"fold"+to_string(f+1)+"/prs_sumstats/snp_weights.dat");int m=names[f].size();Mat B=Mat::Zero(m,4);
 for(int t=0;t<3;t++){auto&h=fits[f][t];if(h.idx.empty())continue;V co=h.coef(lambda,nt,true);
 for(int i=0;i<int(h.idx.size());i++){int j=h.idx[i];B(j,t)=co(i)*h.norm(i);if(t==2&&names[f][j]==best)B(j,3)=h.norm(i);}}
 for(auto&r:w.rows){string id=r[0];if(!alleles.count(id)){ids.push_back(id);alleles[id]={r[1],r[2]};}
 auto&e=alleles[id];int sign=allele_switch(e.first,e.second,r[1],r[2],true);check(sign,"Pool allele mismatch");V z(m);for(int i=0;i<m;i++)z(i)=num(r.at(i+3));V val=B.transpose()*z;auto&dest=total[id];for(int t=0;t<4;t++)dest[t]+=sign*val(t);}}
 ofstream w(root+"snp_weights_weighted_model.dat"),b(root+"snp_weights_best_model.dat");w<<"SNP.id ALLELE1 ALLELE0 beta1 beta2 beta3\n";b<<"SNP.id ALLELE1 ALLELE0 beta_"<<best<<"\n";
 for(auto&id:ids){auto&e=alleles[id];string key=id+" "+e.first+" "+e.second;auto&v=total[id];w<<key<<" "<<fmt(v[0])<<" "<<fmt(v[1])<<" "<<fmt(v[2])<<"\n";b<<key<<" "<<fmt(v[3])<<"\n";}
 ofstream selection(root+"selection.txt");
 if(winners.empty())selection<<"winner NA lambda per_fold best "<<best<<"\n";
 else selection<<"winner "<<winner+1<<" lambda "<<fmt(lambda)<<" best "<<best<<"\n";
 if(used<nf)selection<<"folds_used "<<used<<" of "<<nf<<"\n";
 for(int i=0;i<nf;++i)if(fits[i][2].rescued)
  selection<<"rescue_fold "<<i+1<<" lambda "<<fmt(fits[i][2].lambda)<<" candidates "<<fits[i][2].idx.size()<<"\n";
}
}
int folds_main(string op,int n,char**v){try{Args a(n,v);if(op=="make_sumstats_subset")subset(a);else if(op=="all_snp_weights")weights(a);else pool(a);return 0;}catch(const exception&e){cerr<<op<<" failed "<<e.what()<<"\n";return 1;}}
