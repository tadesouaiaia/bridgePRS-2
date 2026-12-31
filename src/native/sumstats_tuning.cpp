#include "bridge_stats.hpp"
#include "split_normal.hpp"
#include <numeric>
#include <set>
using namespace bridge;
namespace {
using Vec=vector<double>;
double sq(double x){return x*x;}
long double betacf(long double a,long double b,long double x){
 const long double eps=1e-17L,tiny=1e-300L;long double qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;if(fabsl(d)<tiny)d=tiny;d=1/d;long double h=d;
 for(int m=1;m<=10000;m++){int m2=2*m;long double aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(fabsl(d)<tiny)d=tiny;c=1+aa/c;if(fabsl(c)<tiny)c=tiny;d=1/d;h*=d*c;aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(fabsl(d)<tiny)d=tiny;c=1+aa/c;if(fabsl(c)<tiny)c=tiny;d=1/d;long double del=d*c;h*=del;if(fabsl(del-1)<eps)return h;}throw std::runtime_error("Incomplete beta failed to converge");}
double neglogbetaupper(double x,double a,double b){if(x<=0)return 0;if(x>=1)return INFINITY;long double xx=x,aa=a,bb=b;long double logf=lgammal(aa+bb)-lgammal(aa)-lgammal(bb)+aa*logl(xx)+bb*log1pl(-xx);if(xx<(aa+1)/(aa+bb+2)){long double logp=logf+logl(betacf(aa,bb,xx)/aa);return -log1pl(-expl(logp));}return -(logf+logl(betacf(bb,aa,1-xx)/bb));}
double t_two_sided(double t,double df){double xx=t*t/(df+t*t);return std::exp(-neglogbetaupper(xx,0.5,df/2));}
double dot(const Vec&a,const Vec&b){long double z=0;for(size_t i=0;i<a.size();i++)z+=(long double)a[i]*b[i];return z;}
double center(Vec&x){double m=mean(x);for(auto&v:x)v=std::isfinite(v)?v-m:0;return dot(x,x)/(x.size()-1);}
Vec dosages(const Bed&bed,size_t v,const vector<size_t>&ids){Vec x;for(auto i:ids)x.push_back(bed.dose(v,i));return x;}
vector<size_t> ldids(const Bed&b,const string&f){vector<string> names;for(auto&r:Table(f,false).rows)names.push_back(r.at(1));auto ids=b.ids(names);check(ids.size()>=10,"Too few LD reference individuals");return ids;}
string file(const string&stem,int c,const string&suff){return stem+std::to_string(c)+suff;}
void parent(const string&p){auto x=fs::path(p).parent_path();if(!x.empty())fs::create_directories(x);}
double med(Vec a){check(!a.empty(),"No finite variance estimates");std::sort(a.begin(),a.end());return (a[(a.size()-1)/2]+a[a.size()/2])/2;}
string numstr(double x){check(std::isfinite(x),"Nonfinite statistic");return fmt(x);}
const string head="CHR\tPOS\tID\tREF\tA1\tA1_FREQ\tOBS_CT\tBETA\tSE\tP\tX_VAR\tY_VAR";
void emit(Writer&w,int chr,const string&pos,const string&id,const string&ref,const string&alt,double af,double n,double b,double se,double p,double vx,double vy){
 w.line(join({std::to_string(chr),pos,id,ref,alt,numstr(af),numstr(n),numstr(b),numstr(se),numstr(p),numstr(vx),numstr(vy)},'\t'));
}
}
int gwas_sumstats_main(int argc,char**argv){try{
 Args a(argc,argv);string b=a.req("--bfile"),out=a.req("--out"),ph=a.req("--pheno"),name=a.req("--pheno.name");parent(out);
 Table pt(ph);std::unordered_map<string,double> ykey;for(auto&r:pt.rows){double y=num(r.at(pt.col(name)));if(std::isfinite(y))check(ykey.emplace(r.at(pt.col("IID")),y).second,"Duplicate phenotype ID");}
 for(int c:chromosomes()){string pre=b+std::to_string(c);Bed bed(pre);Table bim(pre+".bim",false);vector<size_t> ids;Vec y;for(size_t i=0;i<bed.iids.size();i++){auto j=ykey.find(bed.iids[i]);if(j!=ykey.end()){ids.push_back(i);y.push_back(j->second);}}check(y.size()>3,"Too few GWAS samples");double vy=center(y),n=y.size();check(vy>0,"Zero phenotype variance");Writer w(file(out,c,".tsv.gz"));w.line(head);size_t count=0;
 for(size_t j=0;j<bed.variants.size();j++){auto&v=bed.variants[j];Vec x=dosages(bed,j,ids);double af=mean(x)/2,vx=center(x);if(!(vx>0)||!std::isfinite(af))continue;double beta=dot(x,y)/dot(x,x);double residual=std::max(0.,dot(y,y)-sq(dot(x,y))/dot(x,x));double se=sqrt(residual/(n-2)/dot(x,x));if(!(se>0))continue;double t=beta/se;
 // Two-sided Student t probability.
 double p=t_two_sided(t,n-2);emit(w,c,bim.rows[j][3],v.id,v.a0,v.a1,af,n,beta,se,p,vx,vy);count++;}
 std::cout<<"chr "<<c<<" GWAS N="<<n<<" variants="<<count<<" phenotype variance="<<vy<<"\n";}
 return 0;}catch(const std::exception&e){std::cerr<<"gwas_sumstats: "<<e.what()<<"\n";return 1;}}
int tune_sumstats_main(int argc,char**argv){try{
 Args a(argc,argv);string b=a.req("--bfile"),idfile=a.req("--ld.ids"),bp=a.req("--beta.stem"),ss=a.req("--tuning.sumstats"),suff=a.get("--tuning.suffix",".tsv.gz"),out=a.req("--out.file");parent(out);
 auto th=numbers(a.get("--p.thresh","0.1,0.01,0.001,0.0001,0.00001,0.000001,0.0000001,0.00000001"));
 vector<string> models;Vec cv,var;double vy=0,n=0;size_t used=0,missing=0;
 for(int c:chromosomes()){string cf=bp+"_beta_bar_chr"+std::to_string(c)+".txt.gz";if(!exists(cf))continue;Bed bed(b+std::to_string(c));auto ids=ldids(bed,idfile);Table bt(cf),s(file(ss,c,suff));std::unordered_map<string,size_t> index;for(size_t i=0;i<s.rows.size();i++)check(index.emplace(s.rows[i].at(s.col("ID")),i).second,"Duplicate tuning SNP");
 vector<int> cols;for(size_t j=0;j<bt.header.size();j++)if(bt.header[j].rfind("beta.bar_",0)==0)cols.push_back(j);vector<string> m;for(int j:cols)m.push_back(bt.header[j]);if(models.empty()){models=m;cv.resize(models.size()*th.size());var=cv;}else check(m==models,"Different beta grid");
 size_t M=models.size(),Q=th.size(),N=ids.size();vector<Vec> prs(M*Q,Vec(N));int si=bt.col("snp"),ei=bt.col("effect.allele"),ri=bt.col("ref.allele"),pi=bt.col("p.value");int ai=s.col("A1"),ref=s.col("REF"),be=s.col("BETA"),xv=s.col("X_VAR"),yv=s.col("Y_VAR"),nn=s.col("OBS_CT");
 for(auto&r:bt.rows){auto h=index.find(r[si]);auto j=bed.vi.find(r[si]);if(h==index.end()||j==bed.vi.end()){missing++;continue;}auto&sr=s.rows[h->second];auto&v=bed.variants[j->second];int sw=allele_switch(sr[ai],sr[ref],r[ei],r[ri],true),rw=allele_switch(v.a1,v.a0,r[ei],r[ri],true);if(!sw||!rw){missing++;continue;}double xvar=num(sr[xv]),yvar=num(sr[yv]),ni=num(sr[nn]);check(xvar>0&&yvar>0&&ni>3,"Invalid tuning variance/sample count");if(n==0){n=ni;vy=yvar;}check(std::abs(yvar-vy)<1e-8*vy&&ni==n,"Tuning requires common sample N and Y variance");
 Vec x=dosages(bed,j->second,ids);double refvar=center(x);if(!(refvar>0)){missing++;continue;}double scale=rw*sqrt(xvar/refvar);for(auto&v:x)v*=scale;
 double pv=num(r[pi]),xy=sw*num(sr[be])*xvar;used++;for(size_t q=0;q<Q;q++)if(pv<=th[q]&&pv>-1)for(size_t m=0;m<M;m++){double w=num(r[cols[m]]);size_t k=q*M+m;cv[k]+=w*xy;for(size_t i=0;i<N;i++)prs[k][i]+=w*x[i];}}
 for(size_t k=0;k<prs.size();k++)var[k]+=dot(prs[k],prs[k])/(N-1);
 }
 check(used>0&&vy>0,"No usable tuning variants");check(missing==0,"Tuning summary/LD panel missing "+std::to_string(missing)+" candidate SNP rows; harmonize input first");
 double best=-INFINITY;size_t bm=0,bq=0;std::ofstream grid(out+"_summary_grid.tsv");grid<<"model\tp\tcovariance\tvariance\tr2\tadjusted_r2\n";for(size_t q=0;q<th.size();q++)for(size_t m=0;m<models.size();m++){size_t k=q*models.size()+m;double r=var[k]>0?sq(cv[k])/(var[k]*vy):0;double adj=var[k]>0?1-(1-r)*(n-1)/(n-2):0;grid<<models[m]<<"\t"<<fmt(th[q])<<"\t"<<fmt(cv[k])<<"\t"<<fmt(var[k])<<"\t"<<fmt(r)<<"\t"<<fmt(adj)<<"\n";if(adj>best){best=adj;bm=m;bq=q;}}
 auto pars=split(models[bm],'_');check(pars.size()==3,"Unexpected model format");std::ofstream opt(out+"_best_model_params.dat");opt<<"S.opt lambda.opt p.opt\n"<<pars[2]<<" "<<pars[1]<<" "<<fmt(th[bq])<<"\n";std::ofstream log(out+".log");log<<"Summary-only base tuning: "<<used<<" SNP rows; N="<<n<<" Var(y)="<<vy<<" best adjusted R2="<<best<<"\n";std::cout<<"Selected "<<models[bm]<<" p="<<th[bq]<<" adjusted R2="<<best<<" used="<<used<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"tune_sumstats: "<<e.what()<<"\n";return 1;}}
int split_sumstats_main(int argc,char**argv){try{
 Args a(argc,argv);string b=a.req("--bfile"),idsf=a.req("--ld.ids"),ss=a.req("--sumstats"),suff=a.req("--suffix"),train=a.req("--train"),tune=a.req("--tune");parent(train);parent(tune);
 double fraction=num(a.get("--train.fraction","0.8"));check(fraction>0&&fraction<1,"Bad split fraction");std::mt19937_64 rng(std::stoull(a.get("--seed","20261218")));bridge::SplitNormal normal;
 // Common GWAS N and phenotype variance from SE and allele-frequency-based genotype variance.
 Vec vv;double n=0;for(int c:chromosomes()){Table t(file(ss,c,suff));for(auto&r:t.rows){double af=num(r[t.col("A1_FREQ")]),ni=num(r[t.col("OBS_CT")]),be=num(r[t.col("BETA")]),se=num(r[t.col("SE")]);if(!(af>0&&af<1&&ni>3&&se>0&&std::isfinite(be)))continue;if(n==0)n=ni;check(n==ni,"PUMAS split requires common N");double vx=2*af*(1-af);vv.push_back(vx*(sq(be)+(ni-2)*sq(se)));}}
 double vy=med(vv);check(vy>0,"Cannot estimate phenotype variance");double nt=std::round(n*fraction),nv=n-nt;check(nt>3&&nv>3,"Split is too small");fraction=nt/n;
 for(int c:chromosomes()){Bed bed(b+std::to_string(c));auto ids=ldids(bed,idsf);Table t(file(ss,c,suff));Writer tr(file(train,c,".tsv.gz")),va(file(tune,c,".tsv.gz"));tr.line(head);va.line(head);Vec z(ids.size());for(auto&x:z)x=normal(rng);size_t count=0;
 for(auto&r:t.rows){string snp=r[t.col("ID")],ref=r[t.col("REF")],alt=r[t.col("A1")];if(!unambiguous(ref,alt))continue;double af=num(r[t.col("A1_FREQ")]),be=num(r[t.col("BETA")]),se=num(r[t.col("SE")]);if(!(af>0&&af<1&&se>0&&std::isfinite(be)))continue;auto j=bed.vi.find(snp);if(j==bed.vi.end())continue;auto&v=bed.variants[j->second];int sw=allele_switch(v.a1,v.a0,alt,ref,true);if(!sw)continue;Vec x=dosages(bed,j->second,ids);double var=center(x);if(!(var>0))continue;double e=sw*dot(x,z)/sqrt(dot(x,x));double bet=be+sqrt(nv/nt)*se*e,bev=be-sqrt(nt/nv)*se*e,st=se*sqrt(n/nt),sv=se*sqrt(n/nv),vx=2*af*(1-af);string pos=r[t.col("POS")];
 emit(tr,c,pos,snp,ref,alt,af,nt,bet,st,std::erfc(std::abs(bet/st)/sqrt(2.)),vx,vy);emit(va,c,pos,snp,ref,alt,af,nv,bev,sv,std::erfc(std::abs(bev/sv)/sqrt(2.)),vx,vy);count++;}
 std::cout<<"chr "<<c<<" simulated variants="<<count<<" Ntrain="<<nt<<" Ntune="<<nv<<"\n";}
 std::cout<<"Inferred phenotype variance="<<vy<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"split_sumstats: "<<e.what()<<"\n";return 1;}}
