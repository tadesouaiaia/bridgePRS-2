#include "bridge_stats.hpp"
#include "logistic_ve.hpp"
#include <memory>
#include <numeric>
using namespace bridge;
namespace {
string rthreshold(double p){if(p<=0.0001){char b[64];snprintf(b,sizeof b,"%.0e",p);return b;}return fmt(p);}
struct Pheno{vector<string> ids;vector<double> y;vector<vector<double>> cov;Pheno(const string&p,const string&phen,const vector<string>&cs){Table t(p);int id=t.col("IID"),yi=t.col(phen);for(auto&r:t.rows){ids.push_back(r.at(id));y.push_back(num(r.at(yi)));vector<double>c{1};for(auto&n:cs)c.push_back(num(r.at(t.col(n))));cov.push_back(c);}}};
using Vec=vector<double>;
double dot(const Vec&a,const Vec&b){long double s=0;for(size_t i=0;i<a.size();i++)s+=(long double)a[i]*b[i];return s;}
void residual(Vec&x,const vector<Vec>&q){for(auto&v:q){double d=dot(x,v);for(size_t i=0;i<x.size();i++)x[i]-=d*v[i];}}
struct Eval{vector<size_t> ptr;vector<string> ids;Vec yr,rawy;bool binary;vector<Vec> q;double rss;Eval(const Pheno&p,const vector<string>&use,bool bin=false):binary(bin){std::unordered_map<string,size_t> ix;for(size_t i=0;i<use.size();i++)ix[use[i]]=i;vector<size_t> rows;for(size_t i=0;i<p.ids.size();i++)if(ix.count(p.ids[i])){ids.push_back(p.ids[i]);ptr.push_back(ix[p.ids[i]]);rows.push_back(i);yr.push_back(p.y[i]);}check(!rows.empty(),"No phenotype IDs");for(size_t j=0;j<p.cov[0].size();j++){Vec v;for(auto i:rows)v.push_back(p.cov[i][j]);residual(v,q);double d=sqrt(dot(v,v));if(d>1e-10){for(auto&x:v)x/=d;q.push_back(v);}}rawy=yr;residual(yr,q);rss=dot(yr,yr);}
 double ve(const Vec&x)const{Vec v;for(auto p:ptr)v.push_back(x[p]);if(binary)return binary_ve(rawy,v);double base=dot(v,v);residual(v,q);double vv=dot(v,v);if(vv<=1e-14*base||vv==0)return 0;double d=dot(yr,v);double r=d*d/(vv*rss);double df=double(ptr.size()-q.size());return 1-(1-r)*df/(df-1);}
};
}
int predict_bychr_main(int argc,char**argv){try{
 Args a(argc,argv);bool binary=a.flag("--binary");check(!binary||a.get("--cov.names","000")=="000","Binary covariates not supported");string rank=a.get("--ranking","pv");bool klrank=(rank=="f.stat"||rank=="thinned.f.stat");check(klrank||rank=="pv"||rank=="pv.minP"||rank=="pv.ftest"||rank=="thinned.pv.ftest","Ranking mode not yet implemented: "+rank);
 auto th=numbers(a.get("--p.thresh","1e-1,1e-2,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8"));vector<string> tn;for(auto x:th)tn.push_back(rthreshold(x));string out=a.req("--out.file"),bp=a.req("--beta.stem"),broot=a.req("--bfile"),valid=a.get("--valid.data","0");bool strand=a.flag("--strand.check"),by=a.flag("--by.chr",true);
 vector<string> cs;string cv=a.get("--cov.names","000");if(cv!="000")cs=split(cv,',');
 Pheno test(a.req("--test.data"),a.req("--pheno.name"),cs);std::unique_ptr<Pheno> val;if(valid!="0")val=std::make_unique<Pheno>(valid,a.req("--pheno.name"),cs);vector<string> ids=test.ids;if(val)ids.insert(ids.end(),val->ids.begin(),val->ids.end());
 const std::unordered_set<string> tuningSet(test.ids.begin(),test.ids.end());
 vector<vector<double>> klth;vector<string> models;vector<int> cols;vector<vector<Vec>> genome;vector<bool> active(th.size(),false);std::unique_ptr<Bed> bed;if(!by)bed=std::make_unique<Bed>(broot);
 for(int ch:chromosomes()){string chr=std::to_string(ch),file=bp+"_beta_bar_chr"+chr+".txt.gz";if(by)bed=std::make_unique<Bed>(broot+chr);auto bi=bed->ids(ids);vector<string> use;for(auto i:bi)use.push_back(bed->iids[i]);if(!genome.empty())check(use==ids,"Different sample sets across chromosomes");ids=std::move(use);if(!exists(file))continue;Table t(file);if(t.rows.empty())continue;std::unique_ptr<Table> kl;if(klrank)kl=std::make_unique<Table>(bp+"_KLdist_chr"+chr+".txt.gz");if(models.empty()){for(size_t j=0;j<t.header.size();j++)if(t.header[j].find("beta.bar")!=string::npos){cols.push_back(j);models.push_back(t.header[j]);}check(!models.empty(),"No beta models");genome.resize(th.size(),vector<Vec>(models.size(),Vec(ids.size())));}size_t M=models.size(),N=ids.size();if(klrank&&klth.empty()){vector<double> p;string last;for(auto&r:t.rows){if(r[t.col("clump.id")]!=last){p.push_back(num(r[t.col("p.value")]));last=r[t.col("clump.id")];}}klth.resize(th.size(),vector<double>(M));for(size_t q=0;q<th.size();q++){double pr=1-double(std::count_if(p.begin(),p.end(),[&](double x){return x<=th[q];}))/p.size();char b[64];snprintf(b,sizeof b,"%.7g%%",100*pr);tn[q]=b;for(size_t m=0;m<M;m++){vector<double> v;for(auto&r:kl->rows){double z=num(r[kl->col(models[m])]);if(std::isfinite(z))v.push_back(z);}check(!v.empty(),"No finite F rankings for "+models[m]+" on chromosome "+chr+"; check locus sizes and sample size");std::sort(v.begin(),v.end());double ix=pr*(v.size()-1),f=ix-floor(ix);klth[q][m]=(1-f)*v[floor(ix)]+f*v[ceil(ix)];}}}vector<vector<Vec>> chrpred(th.size(),vector<Vec>(M,Vec(N)));int si=t.col("snp"),ci=t.col("clump.id"),ai=t.col("effect.allele"),ri=t.col("ref.allele"),pi=t.col(rank=="pv"||klrank?"p.value":"pv.target");size_t at=0,locus=0;
 while(at<t.rows.size()){size_t end=at+1;while(end<t.rows.size()&&t.rows[end][ci]==t.rows[at][ci])end++;double pv=num(t.rows[at][pi]);if(klrank||pv<=th[0]){vector<Vec> cl(M,Vec(N));for(size_t j=at;j<end;j++){auto&r=t.rows[j];auto it=bed->vi.find(r[si]);if(it==bed->vi.end())continue;size_t k=it->second;auto v=bed->variants[k];int sw=allele_switch(v.a1,v.a0,r[ai],r[ri],strand);if(!sw)continue;Vec x;for(auto i:bi){double d=bed->dose(k,i);x.push_back(sw==1?d:2-d);}
 // Impute separately so held-out genotypes never affect tuning.
 if(std::any_of(x.begin(),x.end(),[](double z){return std::isnan(z);})){
   long double sum[2]={};size_t counts[2]={};
   for(size_t i=0;i<x.size();i++)if(std::isfinite(x[i])){
     int g=tuningSet.count(ids[i])?0:1;sum[g]+=x[i];counts[g]++;
   }
   for(size_t i=0;i<x.size();i++)if(std::isnan(x[i])){
     int g=tuningSet.count(ids[i])?0:1;
     check(counts[g]>0,"All genotypes missing at "+r[si]);x[i]=double(sum[g]/counts[g]);
   }
 }
 for(size_t m=0;m<M;m++){double beta=num(r[cols[m]]);for(size_t n=0;n<N;n++)cl[m][n]+=x[n]*beta;}}
 for(size_t q=0;q<th.size();q++)if(klrank||(pv<=th[q]&&pv>-1)){active[q]=true;for(size_t m=0;m<M;m++)if(!klrank||num(kl->rows.at(locus).at(kl->col(models[m])))>=klth[q][m])for(size_t n=0;n<N;n++)chrpred[q][m][n]+=cl[m][n];}}
 at=end;locus++;}
 for(size_t q=0;q<th.size();q++)for(size_t m=0;m<M;m++)for(size_t n=0;n<N;n++)genome[q][m][n]+=chrpred[q][m][n];}
 check(!models.empty(),"No variants survived prediction on any chromosome");
 Eval et(test,ids,binary);std::unique_ptr<Eval>ev;if(val)ev=std::make_unique<Eval>(*val,ids,binary);size_t M=models.size(),Q=th.size();vector<Vec> vt(M,Vec(Q)),vv=vt;double best=-INFINITY;size_t bq=0,bm=0;for(size_t q=0;q<Q;q++)for(size_t m=0;m<M;m++){vt[m][q]=et.ve(genome[q][m]);if(ev)vv[m][q]=ev->ve(genome[q][m]);if(vt[m][q]>best){best=vt[m][q];bq=q;bm=m;}}
 vector<size_t> order(M);std::iota(order.begin(),order.end(),0);std::stable_sort(order.begin(),order.end(),[&](auto x,auto y){return vt[x][bq]>vt[y][bq];});bm=order[0];
 auto output=[&](const Eval&e,const vector<Vec>&ve,const string&s){std::ofstream all(out+"_all_preds_"+s+".dat"),bestf(out+"_best_pred_"+s+".dat"),vf(out+"_var_exp_"+s+".dat");all<<"ids";for(size_t q=0;q<Q;q++)if(active[q])for(auto&m:models)all<<","<<m<<"_"<<tn[q];all<<"\n";bestf<<"IID,PRS\n";for(size_t i=0;i<e.ptr.size();i++){size_t n=e.ptr[i];all<<e.ids[i];for(size_t q=0;q<Q;q++)if(active[q])for(size_t m=0;m<M;m++)all<<","<<fmt(genome[q][m][n]);all<<"\n";bestf<<e.ids[i]<<","<<fmt(genome[bq][bm][n])<<"\n";}vf<<join(tn,' ')<<"\n";for(auto m:order){vf<<models[m];for(auto v:ve[m])vf<<" "<<fmt(v);vf<<"\n";}};
 ensure_output_parent(out);output(et,vt,"test");if(ev)output(*ev,vv,"valid");auto pars=split(models[bm],'_');std::ofstream pm(out+"_best_model_params.dat");if(pars.size()==3)pm<<"S.opt lambda.opt p.opt\n"<<pars[2]<<" "<<pars[1]<<" "<<tn[bq]<<"\n";else if(pars.size()==2)pm<<"tau.opt p.opt\n"<<pars[1]<<" "<<tn[bq]<<"\n";else throw std::runtime_error("Unexpected model name");
 std::ofstream log(out+".log");for(auto&kv:a.a)log<<kv.first<<" "<<kv.second<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"predict_bychr: "<<e.what()<<"\n";return 1;}}
