#include "bridge_stats.hpp"
#include "effect_corr.hpp"
#include <memory>
using namespace bridge;
namespace {
using Vec=vector<double>;
Vec mv(const Matrix&A,const Vec&b){size_t n=b.size();Vec y(n);for(size_t i=0;i<n;i++){long double s=0;for(size_t j=0;j<n;j++)s+=(long double)A[i+n*j]*b[j];y[i]=s;}return y;}
long double betacf(long double a,long double b,long double x){
 const long double eps=1e-17L,tiny=1e-300L;long double qab=a+b,qap=a+1,qam=a-1,c=1,d=1-qab*x/qap;if(fabsl(d)<tiny)d=tiny;d=1/d;long double h=d;
 for(int m=1;m<=10000;m++){int m2=2*m;long double aa=m*(b-m)*x/((qam+m2)*(a+m2));d=1+aa*d;if(fabsl(d)<tiny)d=tiny;c=1+aa/c;if(fabsl(c)<tiny)c=tiny;d=1/d;h*=d*c;aa=-(a+m)*(qab+m)*x/((a+m2)*(qap+m2));d=1+aa*d;if(fabsl(d)<tiny)d=tiny;c=1+aa/c;if(fabsl(c)<tiny)c=tiny;d=1/d;long double del=d*c;h*=del;if(fabsl(del-1)<eps)return h;}throw std::runtime_error("Incomplete beta failed to converge");}
double neglogbetaupper(double x,double a,double b){if(x<=0)return 0;if(x>=1)return INFINITY;long double xx=x,aa=a,bb=b;long double logf=lgammal(aa+bb)-lgammal(aa)-lgammal(bb)+aa*logl(xx)+bb*log1pl(-xx);if(xx<(aa+1)/(aa+bb+2)){long double logp=logf+logl(betacf(aa,bb,xx)/aa);return -log1pl(-expl(logp));}return -(logf+logl(betacf(bb,aa,1-xx)/bb));}
}
int est_beta_InformPrior_bychr_main(int argc,char**argv){try{
 Args a(argc,argv);
 bool calibrated=a.a.count("--prior-scale")||a.a.count("--prior-noise")||a.a.count("--prior-residual");
 double alpha=1,noise=1,residual=0;
 if(calibrated){
  alpha=num(a.req("--prior-scale"));noise=num(a.req("--prior-noise"));residual=num(a.req("--prior-residual"));
 }
 bool by=a.flag("--by.chr",true),strand=a.flag("--strand.check");string rank=a.get("--ranking","p-value");check(rank=="f.stat"||rank=="p-value"||rank=="pv","Unsupported informative-prior ranking");check(!a.flag("--precision"),"Informative-prior precision option not validated");
 string prior=a.req("--prior"),out=a.req("--beta.stem"),ss=a.req("--sumstats"),suff=a.get("--by.chr.sumstats","0"),broot=a.req("--bfile");
 double n1=num(a.req("--N.pop1")),n2=num(a.req("--N.pop2")),fst=num(a.req("--fst"));Vec w;for(double v:{10.,5.,2.,1.,.5,.2,.1})w.push_back(std::nearbyint(n1*(1-fst)*v/n2*100)/100);
 vector<string> ids;for(auto&r:Table(a.req("--ld.ids"),false).rows)ids.push_back(r.at(1));vector<string> hdr={"snp","clump.id","chr","effect.allele","ref.allele","p.value","beta_hat","beta_prior"},kh={"clumnp.id"};for(auto v:w){hdr.push_back("beta.bar_"+fmt(v));kh.push_back(hdr.back());}
 string available=a.get("--prior-mask",string(22,'1'));
 check(available.size()==22&&available.find_first_not_of("01")==string::npos,"Invalid --prior-mask");
 const string extract=a.get("--target-qc");
 std::unordered_set<string> allowed;
 if(!extract.empty()){
  for(auto& row:Table(extract,false).rows)allowed.insert(row.at(0));
  check(!allowed.empty(),"Empty target QC list");
 }
 size_t total=0;
 ensure_output_parent(out);std::unique_ptr<Bed> bed;if(!by)bed=std::make_unique<Bed>(broot);
 for(int ch:chromosomes()){string chr=std::to_string(ch);
 // An explicitly absent chromosome contributes no prior. A missing expected
 // weight file, malformed table or corrupt precision matrix is still fatal.
 if(available.at(ch-1)=='0'){
  Writer bw(out+"_beta_bar_chr"+chr+".txt.gz");bw.line(join(hdr));
  if(rank=="f.stat"){Writer kw(out+"_KLdist_chr"+chr+".txt.gz");kw.line(join(kh));}
  std::cout<<"PRIOR_SUPPORT chr="<<chr<<" retained=0 reason=absent_base_chromosome\n";
  continue;
 }
 if(by)bed=std::make_unique<Bed>(broot+chr);auto bi=bed->ids(ids);vector<string>use;for(auto i:bi)use.push_back(bed->iids[i]);ids=std::move(use);check(bi.size()>=10,"Fewer than 10 reference individuals");Table s(suff=="0"?ss:ss+chr+suff);int si=s.col(a.get("--sumstats.snpID","SNP")),ea=s.col(a.get("--sumstats.allele1ID","ALLELE1")),ra=s.col(a.get("--sumstats.allele0ID","ALLELE0")),be=s.col(a.get("--sumstats.betaID","BETA"));std::unordered_map<string,size_t> si_map;for(size_t i=0;i<s.rows.size();i++){auto&r=s.rows[i];if(!extract.empty()&&!allowed.count(r[si]))continue;if(strand&&!unambiguous(upper(r[ea]),upper(r[ra])))continue;if(std::isnan(num(r[be])))continue;si_map.emplace(r[si],i);}
 Table p(prior+"_beta_bar_chr"+chr+".txt.gz");int pc=p.col("clump.id"),ps=p.col("snp"),pe=p.col("effect.allele"),pr=p.col("ref.allele");int pb=-1;for(size_t j=0;j<p.header.size();j++)if(p.header[j].find("beta.bar")==0){check(pb<0,"Prior has multiple model columns");pb=j;}check(pb>=0,"No prior model");Writer bw(out+"_beta_bar_chr"+chr+".txt.gz");bw.line(join(hdr));std::unique_ptr<Writer>kw;if(rank=="f.stat"){kw=std::make_unique<Writer>(out+"_KLdist_chr"+chr+".txt.gz");kw->line(join(kh));}
 size_t retained=0,incompatible=0,absent=0;
 for(size_t at=0;at<p.rows.size();){size_t end=at+1;while(end<p.rows.size()&&p.rows[end][pc]==p.rows[at][pc])end++;size_t full=end-at;vector<size_t> ptr;for(size_t j=at;j<end;j++){auto&id=p.rows[j][ps];if(!si_map.count(id)||!bed->vi.count(id)){++absent;continue;}
 auto& row=p.rows[j];auto& sr=s.rows[si_map.at(id)];auto& v=bed->variants[bed->vi.at(id)];
 if(!allele_switch(row[pe],row[pr],upper(sr[ea]),upper(sr[ra]),strand)||
    !allele_switch(v.a1,v.a0,row[pe],row[pr],strand)){
  ++incompatible;continue;
 }
 ptr.push_back(j);}std::sort(ptr.begin(),ptr.end(),[&](size_t i,size_t j){return bed->vi.at(p.rows[i][ps])<bed->vi.at(p.rows[j][ps]);});vector<size_t> keep;Vec af,bhat;vector<Vec>X;
 for(size_t j:ptr){auto&r=p.rows[j];auto v=bed->vi.at(r[ps]);auto&var=bed->variants[v];int sw=allele_switch(var.a1,var.a0,r[pe],r[pr],strand);Vec x;for(auto i:bi){double d=bed->dose(v,i);x.push_back(sw==1?d:sw==-1?2-d:0);}double f=mean(x)/2;if(f<=.005||f>=.995||std::isnan(f))continue;keep.push_back(j);af.push_back(f);X.push_back(std::move(x));auto& sr=s.rows[si_map.at(r[ps])];bhat.push_back(num(sr[be]));}
 size_t k=keep.size();retained+=k;if(k){Table lp((fs::path(prior).parent_path()/"lambda"/(p.rows[at][pc]+".gz")).string());check(lp.rows.size()==full&&lp.header.size()==full,"Prior matrix dimension mismatch");Matrix P(full*full);Vec beta(full);for(size_t i=0;i<full;i++){beta[i]=num(p.rows[at+i][pb]);for(size_t j=0;j<full;j++)P[i+full*j]=num(lp.rows[i][j]);}
 Matrix L(k*k),LD(k*k);Vec b(k),y(k);Vec xt=mv(P,beta);for(size_t i=0;i<k;i++){size_t u=keep[i]-at;b[i]=k==full?beta[u]:xt[u];auto&r=p.rows[keep[i]];auto&sr=s.rows[si_map.at(r[ps])];int sw=allele_switch(r[pe],r[pr],upper(sr[ea]),upper(sr[ra]),strand);y[i]=bhat[i]*sw*2*af[i]*(1-af[i]);for(size_t j=0;j<k;j++){L[i+k*j]=P[u+full*(keep[j]-at)];LD[i+k*j]=cov(X[i],X[j]);}}
 if(k<full)b=inv_times(L,b);
 if(calibrated)transform_prior(L,b,alpha,noise,residual);
 Vec z=mv(L,b);vector<Vec> res;vector<string> kl={p.rows[at][pc]};for(double v:w){Matrix A=LD;for(size_t i=0;i<A.size();i++)A[i]+=v*L[i];Vec rhs=y;for(size_t i=0;i<k;i++)rhs[i]+=v*z[i];auto t=inv_times(A,rhs);if(kw){auto yy=mv(A,t);long double q=0;for(size_t i=0;i<k;i++)q+=(long double)t[i]*yy[i];double ne=n2*(1+v);
 // Dense loci can exceed the effective sample size. An F statistic is
 // undefined here. Keep this cell missing in prediction and weight export.
 if(ne<=k){
   kl.push_back("NA");
   std::cerr<<"WARNING NO_F_DF locus="<<kl.front()<<" variants="<<k<<" effective_n="<<ne<<" tau="<<v<<"\n";
 }else{
   double stat=(ne-k)*double(q)/(k*.5),x=stat*k/(stat*k+ne-k);
   kl.push_back(fmt(neglogbetaupper(x,k/2.,(ne-k)/2)));
 }}res.push_back(std::move(t));}
 for(size_t i=0;i<k;i++){auto&r=p.rows[keep[i]];vector<string>row(r.begin(),r.begin()+6);row.push_back(fmt(bhat[i]));row.push_back(fmt(b[i]));for(auto&t:res)row.push_back(fmt(t[i]));bw.line(join(row));}if(kw)kw->line(join(kl));}
 at=end;}
 total+=retained;
 std::cout<<"PRIOR_SUPPORT chr="<<chr<<" retained="<<retained<<" excluded="<<p.rows.size()-retained
          <<" absent_or_filtered="<<absent<<" incompatible="<<incompatible
          <<" frequency="<<p.rows.size()-retained-absent-incompatible<<"\n";
 }
 if(!a.get("--retained-file").empty()){
  std::ofstream count(a.req("--retained-file"));count<<total<<"\n";count.close();
  check(bool(count),"Cannot record prior support");
 }
 std::ofstream log(out+".log");for(auto&kv:a.a)log<<kv.first<<" "<<kv.second<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"est_beta_InformPrior_bychr: "<<e.what()<<"\n";return 1;}}
