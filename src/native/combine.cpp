#include "quantify_ridge.hpp"
#include <random>
#include <tuple>
using namespace bridge;
namespace {
struct Data{vector<string> ids,models;Eigen::MatrixXd x;Eigen::VectorXd y;Data(const string&p,const string&ph,const string&name){Table t(p),h(ph);models=vector<string>(t.header.begin()+1,t.header.end());std::unordered_map<string,double> m;for(auto&r:h.rows)m[r[h.col("IID")]]=num(r[h.col(name)]);x.resize(t.rows.size(),models.size());y.resize(t.rows.size());for(size_t i=0;i<t.rows.size();i++){auto&r=t.rows[i];ids.push_back(r[0]);y(i)=m.at(r[0]);for(size_t j=0;j<models.size();j++)x(i,j)=num(r[j+1]);}}};
Eigen::MatrixXd combine(const Eigen::MatrixXd&a,const Eigen::MatrixXd&b){Eigen::MatrixXd x(a.rows(),a.cols()+b.cols());x<<a,b;return x;}
Eigen::VectorXd predict(const RidgeCV&f,const Eigen::MatrixXd&x){return (x*f.beta).array()+f.intercept;}
double ve(const Eigen::VectorXd&y,const Eigen::VectorXd&x,const vector<int>*idx=nullptr,bool binary=false){if(binary){vector<double> a,b;for(int j=0;j<y.size();j++){int i=idx?(*idx)[j]:j;a.push_back(y(i));b.push_back(x(i));}return binary_ve(a,b);}long double sy=0,sx=0;int n=y.size();for(int j=0;j<n;j++){int i=idx?(*idx)[j]:j;sx+=x(i);sy+=y(i);}long double mx=sx/n,my=sy/n,xx=0,yy=0,xy=0;for(int j=0;j<n;j++){int i=idx?(*idx)[j]:j;long double dx=x(i)-mx,dy=y(i)-my;xx+=dx*dx;yy+=dy*dy;xy+=dx*dy;}if(xx==0||yy==0)return NAN;return 1-(1-double(xy*xy/(xx*yy)))*(n-1.)/(n-2.);}
vector<double> boot(const Eigen::VectorXd&y,const Eigen::VectorXd&x,Rrng&r,int R,bool binary=false){
 int n=y.size();
 vector<vector<int>> ids(R,vector<int>(n));
 for(int j=0;j<n;j++)for(int i=0;i<R;i++)ids[i][j]=r.sample_index(n);
 double t=ve(y,x,nullptr,binary);
 vector<double> v;
 for(auto&z:ids){
  // Single-class resamples cannot identify a logistic fit. Keep the point
  // estimate and withhold the interval instead of re-drawing or dropping cases.
  if(binary && std::all_of(z.begin(),z.end(),[&](int i){return y(i)==y(z[0]);})){
   std::cerr<<"WARNING BOOTSTRAP_CI_UNAVAILABLE single-class resample"<<std::endl;
   return {t,NAN,NAN};
  }
  double value=ve(y,x,&z,binary);
  if(!std::isfinite(value)){
   std::cerr<<"WARNING BOOTSTRAP_CI_UNAVAILABLE undefined variance"<<std::endl;
   return {t,NAN,NAN};
  }
  v.push_back(value);
 }
 double mu=mean(v),sd=sqrt(cov(v,v)),m=1.95996398454005*sd;
 return {t,2*t-mu-m,2*t-mu+m};
}
string nums(const vector<double>&v,char sep=','){vector<string>x;for(double d:v)x.push_back(fmt(d));return join(x,sep);}
using Map=std::map<double,double>;
Map group(const vector<string>&m,const Eigen::VectorXd&b,const Eigen::MatrixXd&x,const Eigen::VectorXd&y,int field,bool stdzd){Map out;double ys=sqrt((y.array()-y.mean()).square().sum());for(size_t j=0;j<m.size();j++){auto p=split(m[j],'_');double v=b(j);if(stdzd)v*=sqrt((x.col(j).array()-x.col(j).mean()).square().sum())/ys;out[num(p.at(field))]+=v;}return out;}
void groups(const string&p,const string&label,const Map&a,const Map&both,double wa,double wb,bool combined,bool stage2=false){std::ofstream f(p);if(!combined){f<<"\"x\"\n";for(auto [k,v]:a)f<<"\""<<(k<=.0001?([](double k){char b[40];snprintf(b,sizeof b,"%.0e",k);return string(b);}(k)):fmt(k))<<"\" "<<fmt(v)<<"\n";}else{f<<label<<" "<<(stage2?"Stage2":"Stage1")<<" Stages1+2 Weighted\n";for(auto [k,v]:a){double w=both.at(k);f<<fmt(k)<<" "<<fmt(v)<<" "<<fmt(w)<<" "<<fmt(wa*v+wb*w)<<"\n";}}}
struct Weight{string snp,ea,ra;double effect;};
struct Wmodel{string model;double threshold,weight;};
vector<Wmodel> wmodel(const vector<string>&m,const Eigen::VectorXd&w){vector<Wmodel>r;for(size_t i=0;i<m.size();i++){auto p=split(m[i],'_');string cutstr=p.back();if(cutstr.back()=='%')cutstr.pop_back();double cut=num(cutstr);p.pop_back();r.push_back({join(p,'_'),cut,w(i)});}return r;}
vector<Weight> pool(const Table&t,const vector<Wmodel>&m,const Table*kl,const vector<vector<double>>&th){vector<Weight> r;int si=t.col("snp"),ei=t.col("effect.allele"),ri=t.col("ref.allele"),ci=t.col("clump.id"),pi=t.col("p.value");size_t locus=0;// KL percentile labels may repeat. Preserve the original grid positions.
 size_t width=kl?kl->header.size()-1:0;
 if(kl)check(width&&m.size()==width*th.size(),"Unexpected KL grid size");
 for(size_t at=0;at<t.rows.size();){size_t end=at+1;while(end<t.rows.size()&&t.rows[end][ci]==t.rows[at][ci])end++;vector<Weight> v;double ps=num(t.rows[at][pi]);if(kl||ps<=m.front().threshold){for(size_t j=at;j<end;j++){
 auto&row=t.rows[j];long double z=0;
 for(size_t i=0;i<m.size();i++){
  auto&a=m[i];
  if(kl){
   int col=kl->col(a.model);
   if(!(num(kl->rows.at(locus).at(col))>=th.at(i/width).at(col-1)))continue;
  }else if(ps>a.threshold)continue;
  z+=(long double)a.weight*num(row[t.col(a.model)]);
 }
 v.push_back({row[si],row[ei],row[ri],double(z)});}
 if(!kl||std::any_of(v.begin(),v.end(),[](auto&x){return x.effect!=0;}))r.insert(r.end(),v.begin(),v.end());}at=end;locus++;}return r;}
vector<vector<double>> kl_threshold(const Table&t,const Table&k){vector<double> p;string prev;for(auto&r:t.rows)if(r[t.col("clump.id")]!=prev){p.push_back(num(r[t.col("p.value")]));prev=r[t.col("clump.id")];}vector<vector<double>>out(8,vector<double>(k.header.size()-1));for(int j=1;j<=8;j++){double t=pow(10.,-j),q=double(std::count_if(p.begin(),p.end(),[&](double v){return v<=t;}))/p.size();for(size_t i=1;i<k.header.size();i++){vector<double>v;for(auto&r:k.rows){double x=num(r[i]);if(std::isfinite(x))v.push_back(x);}check(!v.empty(),"Missing KL values");std::sort(v.begin(),v.end());double ix=(1-q)*(v.size()-1),f=ix-floor(ix);size_t lo=floor(ix),hi=ceil(ix);out[j-1][i-1]=(1-f)*v[lo]+f*v[hi];}}return out;}
// The predictor labels P cutoffs numerically and KL quantiles with a percent sign.
// Reconstruct each family using the same ranking it used for prediction.
void poolout(const string&out,const vector<string>&stems,const vector<vector<Wmodel>>&weights,const vector<bool>&kl){
 std::ofstream f(out);check(bool(f),"Cannot write "+out);
 f<<"snp effect.allele ref.allele effect\n";
 vector<vector<vector<double>>> thresholds(stems.size());
 for(int chr:chromosomes()){
  vector<Weight> merged;
  std::unordered_map<string,size_t> index;
  for(size_t j=0;j<stems.size();j++){
   if(stems[j].empty())continue;
   string suffix=std::to_string(chr)+".txt.gz";
   Table t(stems[j]+"_beta_bar_chr"+suffix);
   std::unique_ptr<Table> k;
   if(kl[j]){
    k=std::make_unique<Table>(stems[j]+"_KLdist_chr"+suffix);
    if(t.rows.empty())continue;
    if(thresholds[j].empty())thresholds[j]=kl_threshold(t,*k);
   }
   for(auto&x:pool(t,weights[j],k.get(),thresholds[j])){
    auto [it,added]=index.emplace(x.snp,merged.size());
    if(added)merged.push_back(x);
    else{
     auto&y=merged[it->second];int sign=allele_switch(y.ea,y.ra,x.ea,x.ra,true);
     check(sign!=0,"Incompatible prior alleles at "+x.snp);y.effect+=sign*x.effect;
    }
   }
  }
  for(auto&x:merged)f<<x.snp<<" "<<x.ea<<" "<<x.ra<<" "<<fmt(x.effect)<<"\n";
 }
 f.close();check(bool(f),"Failed writing "+out);
}
}
int pred_combine_main(int argc,char**argv,bool prioronly){try{
 Args a(argc,argv);bool binary=a.flag("--binary");check(a.get("--cov.names","000")=="000","Only no-covariate mode validated for combine");
 string p=a.req("--pred1"),p2=a.get("--pred2"),out=a.req("--outfile"),ph=a.req("--pheno.name"),test=a.req("--test.data"),val=a.get("--valid.data","0");bool both=!p2.empty();check(!prioronly||!both,"Prior-only combined mode not validated");
 int ncores=num(a.get("--n.cores","1"));const char*seed=getenv("BRIDGE_CPP_SEED");Rrng rng(seed?strtoul(seed,nullptr,10):std::random_device{}());Data t(p+"_all_preds_test.dat",test,ph);int nf=prioronly?(t.y.size()<2000?t.y.size():50):std::min<int>(t.y.size(),200);
 auto f1=ridge_cv(t.x,t.y,!prioronly,nf,ncores,rng,binary);RidgeCV f2,fb;Eigen::VectorXd prob(3);prob<<1,0,0;std::unique_ptr<Data>t2;
 // Keep each prior's column boundaries for the final SNP weight export.
 vector<string> stems{a.req("--models1")},predictions;
 for(int j=2;j<=4;++j){
  string k=std::to_string(j),stem=a.get("--models"+k),pred=a.get("--pred"+k);
  check(pred.empty()==stem.empty(),"Prediction and model stems must be paired");
  if(pred.empty())continue;
  check(stems.size()==j-1,"Nonconsecutive prior families");
  stems.push_back(stem);predictions.push_back(pred);
 }
 vector<vector<string>> families;
 auto append=[&](Data&d,string suffix){
  bool training=suffix=="_all_preds_test.dat";
  if(training)families.push_back(d.models);
  else check(families.at(0)==d.models,"Prior model mismatch");
  for(size_t j=1;j<predictions.size();++j){
   Data other(predictions[j]+suffix,training?test:val,ph);
   check(d.ids==other.ids,"Prior IID order mismatch");
   if(training)families.push_back(other.models);
   else check(families.at(j)==other.models,"Prior model mismatch");
   d.x=combine(d.x,other.x);
   d.models.insert(d.models.end(),other.models.begin(),other.models.end());
  }
 };
 // Tuning determines all coefficients. Validation only evaluates the fitted scores.
 Eigen::VectorXd w1=f1.beta,w2,b1,b2;
 if(both){
  t2=std::make_unique<Data>(p2+"_all_preds_test.dat",test,ph);
  append(*t2,"_all_preds_test.dat");
  check(t.ids==t2->ids,"Training IID mismatch");
  fb=ridge_cv(combine(t.x,t2->x),t.y,true,nf,ncores,rng,binary);
  f2=ridge_cv(t2->x,t.y,true,nf,ncores,rng,binary);
  prob<<f1.cvm,f2.cvm,fb.cvm;
  prob=(-t.y.size()/2.*prob.array().log()).matrix();
  prob=(prob.array()-prob.maxCoeff()).exp();prob/=prob.sum();
  b1=fb.beta.head(t.x.cols());b2=fb.beta.tail(t2->x.cols());
  w1=prob(0)*f1.beta+prob(2)*b1;w2=prob(1)*f2.beta+prob(2)*b2;
 }
 ensure_output_parent(out);
 size_t validationN=0;
 if(val!="0"){
  Data v(p+"_all_preds_valid.dat",val,ph);
  check(t.models==v.models,"Validation model mismatch");
  validationN=v.ids.size();
  std::unique_ptr<Data> v2;
  if(both){
   v2=std::make_unique<Data>(p2+"_all_preds_valid.dat",val,ph);
   append(*v2,"_all_preds_valid.dat");
   check(v.ids==v2->ids&&t2->models==v2->models,"Validation layout mismatch");
  }
 auto pred1=predict(f1,v.x);auto ve1=boot(v.y,pred1,rng,prioronly?10000:1000,binary);
 if(!both){std::ofstream f(out+"_var_explained.txt"),pr(out+"_preds.dat");f<<"\"\",\"Est\",\"2.5%\",\"97.5%\"";if(prioronly)f<<",\"cv.dev\",\"cv.dev.sd\"";f<<"\n\"Ridge\","<<nums(ve1);if(prioronly)f<<","<<fmt(f1.cvm)<<","<<fmt(f1.cvsd);f<<"\n";pr<<(prioronly?"---":"IID")<<" pheno prs\n";for(size_t i=0;i<v.ids.size();i++)pr<<v.ids[i]<<" "<<fmt(v.y(i))<<" "<<fmt(pred1(i))<<"\n";
 groups(out+"_alpha_weights.dat","",group(v.models,w1,v.x,v.y,2,!prioronly),{},0,0,false);groups(out+"_lambda_weights.dat","",group(v.models,w1,v.x,v.y,1,!prioronly),{},0,0,false);
 }else{auto p2v=predict(f2,v2->x),pb=predict(fb,combine(v.x,v2->x));auto veb=boot(v.y,pb,rng,1000,binary),ve2=boot(v.y,p2v,rng,1000,binary);Eigen::VectorXd pw=prob(0)*pred1+prob(1)*p2v+prob(2)*pb;auto vew=boot(v.y,pw,rng,1000,binary);std::ofstream f(out+"_weighted_combined_var_explained.txt"),pr(out+"_weighted_combined_preds.dat");f<<"---,Prob,Est,2.5%,97.5%\n";f<<"Stage1,"<<fmt(prob(0))<<","<<nums(ve1)<<"\nStage2,"<<fmt(prob(1))<<","<<nums(ve2)<<"\nStage1+2,"<<fmt(prob(2))<<","<<nums(veb)<<"\nWeighted,1,"<<nums(vew)<<"\n";pr<<"IID pheno Stage1 Stage2 Stages1+2 Weighted\n";for(size_t i=0;i<v.ids.size();i++)pr<<v.ids[i]<<" "<<fmt(v.y(i))<<" "<<fmt(pred1(i))<<" "<<fmt(p2v(i))<<" "<<fmt(pb(i))<<" "<<fmt(pw(i))<<"\n";
 for(int j:{1,2}){string label=j==1?"lambda":"alpha";groups(out+"_"+label+"_weights.dat",label,group(v.models,f1.beta,v.x,v.y,j,true),group(v.models,b1,v.x,v.y,j,true),prob(0),prob(2),true);}groups(out+"_tau_weights.dat","tau",group(v2->models,f2.beta,v2->x,v.y,1,true),group(v2->models,b2,v2->x,v.y,1,true),prob(1),prob(2),true,true);
  }
 }
 auto isKL=[](const vector<string>&m){return !m.empty()&&m.front().back()=='%';};
 vector<vector<Wmodel>> weights{wmodel(t.models,w1)};
 vector<bool> kl{isKL(t.models)};
 Eigen::Index offset=0;
 for(const auto&family:families){
  weights.push_back(wmodel(family,w2.segment(offset,family.size())));
  kl.push_back(isKL(family));offset+=family.size();
 }
 check(offset==w2.size(),"Prior coefficient count mismatch");
 poolout(out+(both?"_weighted_combined_snp_weights.dat":"_snp_weights.dat"),stems,weights,kl);
 std::ofstream log(out+(both?"_weighted_combined_var_explained.log":"_var_explained.log"));
 if(val=="0")log<<"Validation omitted. Exported SNP weights only.\n";
 else log<<"Validation data of "<<validationN<<" samples\n";
 return 0;
 }catch(const std::exception&e){std::cerr<<"pred_combine: "<<e.what()<<"\n";return 1;}}
