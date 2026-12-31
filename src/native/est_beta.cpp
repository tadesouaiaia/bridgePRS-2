#include "bridge_stats.hpp"
#include <memory>
#include <thread>
#include <atomic>
#include <mutex>
#include <exception>
using namespace bridge;
namespace {
struct SS {string id,a1,a0;double beta;};
vector<SS> read_ss(const string&path,const Args&a,bool strand){
 Table t(path);int id=t.col(a.get("--sumstats.snpID","SNP")),e=t.col(a.get("--sumstats.allele1ID","ALLELE1")),r=t.col(a.get("--sumstats.allele0ID","ALLELE0")),b=t.col(a.get("--sumstats.betaID","BETA"));
 vector<SS> out;for(auto&w:t.rows){string x=upper(w.at(e)),y=upper(w.at(r));if(strand&&!unambiguous(x,y))continue;double v=num(w.at(b));if(!std::isnan(v))out.push_back({w.at(id),x,y,v});}return out;
}
struct Clump{string id,chr,p;vector<string> sp2;};
vector<Clump> read_clumps(const string&p){Table t(p);int id=t.col("SNP"),chr=t.col("CHR"),pv=t.col("P"),sp=t.col("SP2");vector<Clump> c;for(auto&w:t.rows)if(num(w.at(pv))<=1){vector<string> x;for(auto&s:split(w.at(sp),',')){if(s=="NONE")break;x.push_back(s.substr(0,s.find("(1")));}c.push_back({w.at(id),w.at(chr),w.at(pv),x});}return c;}
struct Result{vector<string> rows;Matrix precision;size_t k=0;};
Result fit(const Clump&c,const vector<SS>&ss,const Bed&bed,const vector<size_t>&ids,const vector<double>&l,const vector<double>&S,bool strand,bool prec){
 std::unordered_set<string> members(c.sp2.begin(),c.sp2.end()),seen;members.insert(c.id);
 vector<SS> used;vector<vector<double>> X;vector<double> af;
 for(const auto&t:ss){if(!members.count(t.id)||!seen.insert(t.id).second)continue;auto it=bed.vi.find(t.id);check(it!=bed.vi.end(),"SNP absent in BED: "+t.id);size_t p=it->second;auto v=bed.variants[p];int sw=allele_switch(v.a1,v.a0,t.a1,t.a0,strand);vector<double>x;for(size_t i:ids){double d=bed.dose(p,i);x.push_back(sw==1?d:sw==-1?2-d:0);}double f=mean(x)/2;if(std::isnan(f)||f==0)continue;used.push_back(t);X.push_back(std::move(x));af.push_back(f);}
 Result ret;int k=used.size();if(!k)return ret;
 Matrix LD(k*k);for(int j=0;j<k;j++)for(int i=0;i<=j;i++)LD[i+k*j]=LD[j+k*i]=cov(X[i],X[j]);vector<double>var(k),y(k);for(int i=0;i<k;i++){var[i]=2*af[i]*(1-af[i]);y[i]=used[i].beta*var[i];}
 vector<vector<double>> beta;
 for(double lam:l)for(double s:S){Matrix mat=LD;for(int i=0;i<k;i++)mat[i+k*i]+=lam*std::pow(var[i],s);if(prec&&beta.empty()){ret.precision=mat;ret.k=k;}beta.push_back(inv_times(std::move(mat),y));}
 for(int i=0;i<k;i++){vector<string> row={used[i].id,c.id,c.chr,used[i].a1,used[i].a0,fmt(num(c.p)),fmt(af[i]),fmt(used[i].beta)};for(const auto&b:beta)row.push_back(fmt(b[i]));ret.rows.push_back(join(row));}return ret;
}
}
int est_beta_bychr_main(int argc,char**argv){
 try{
 Args a(argc,argv);bool strand=a.flag("--strand.check"),prec=a.flag("--precision"),by=a.flag("--by.chr",true);
 string suff=a.get("--by.chr.sumstats","0"),ssroot=a.req("--sumstats"),broot=a.req("--bfile"),clroot=a.req("--clump.stem"),out=a.get("--beta.stem",clroot),param=a.get("--param.file");
 auto l=numbers(a.get("--lambda","1")),S=numbers(a.get("--S","1"));vector<string> want;for(auto&w:Table(a.req("--ld.ids"),false).rows)want.push_back(w.at(1));
 if(!param.empty()){Table t(param);check(!t.rows.empty(),"Empty parameter file");l.clear();S.clear();for(auto&r:t.rows){l.push_back(num(r.at(t.col("lambda.opt"))));S.push_back(num(r.at(t.col("S.opt"))));}}
 vector<string> header={"snp","clump.id","chr","effect.allele","ref.allele","p.value","af","beta_hat"};for(double v:l)for(double s:S)header.push_back("beta.bar_"+fmt(v)+"_"+fmt(s));
 ensure_output_parent(out);if(prec)fs::create_directories(fs::path(out).parent_path()/"lambda");
 vector<SS> unsplit;if(suff=="0")unsplit=read_ss(ssroot,a,strand);
 std::unique_ptr<Bed> bed;if(!by)bed=std::make_unique<Bed>(broot);
 vector<string> thin;const string th=a.get("--thinned.snplist","0");if(th!="0")for(auto&w:Table(th,false).rows)thin.push_back(w.at(1));std::unordered_set<string> thinset(thin.begin(),thin.end());
 for(int chr:chromosomes()){string ch=std::to_string(chr),sf=ssroot+ch+suff;if(suff!="0"&&!exists(sf))continue;auto ss=suff=="0"?unsplit:read_ss(sf,a,strand);if(by)bed=std::make_unique<Bed>(broot+ch);auto ids=bed->ids(want);check(ids.size()>=10,"Fewer than 10 individuals for LD");vector<string> next;for(auto q:ids)next.push_back(bed->iids[q]);want=std::move(next);
 auto cl=read_clumps(clroot+"_"+ch+".clumped.gz");
 if(th!="0"){int maxl=num(a.get("--n.max.locus","0"));string ss2=a.get("--sumstats2");check(ss2.empty(),"--sumstats2 thinning not validated");for(auto&c:cl)if(int(c.sp2.size())>maxl){vector<string>x;for(auto&s:c.sp2)if(thinset.count(s))x.push_back(s);c.sp2=std::move(x);}}
 vector<Result> results(cl.size());std::atomic<size_t> at{0};std::exception_ptr err;std::mutex mx;int n=std::max(1,int(num(a.get("--n.cores","1"))));n=std::min(n,std::max(1,int(cl.size())));vector<std::thread> workers;for(int t=0;t<n;t++)workers.emplace_back([&]{try{while(true){size_t i=at.fetch_add(1);if(i>=cl.size())break;results[i]=fit(cl[i],ss,*bed,ids,l,S,strand,prec);}}catch(...){std::lock_guard<std::mutex> lock(mx);if(!err)err=std::current_exception();}});for(auto&t:workers)t.join();if(err)std::rethrow_exception(err);
 Writer writer(out+"_beta_bar_chr"+ch+".txt.gz");writer.line(join(header));size_t loci=0;for(size_t i=0;i<results.size();i++){auto&r=results[i];if(r.rows.empty())continue;loci++;for(auto&row:r.rows)writer.line(row);if(prec){Writer w((fs::path(out).parent_path()/"lambda"/(cl[i].id+".gz")).string());vector<string> h;for(size_t k=0;k<r.k;k++)h.push_back(r.k==1?"V1":split(r.rows[k],',')[0]);w.line(join(h));for(size_t j=0;j<r.k;j++){vector<string> row;for(size_t k=0;k<r.k;k++)row.push_back(fmt(r.precision[j+r.k*k]));w.line(join(row));}}}std::cout<<"chr "<<chr<<": "<<loci<<" loci\n";
 }
 std::ofstream log(out+".log");for(auto&kv:a.a)log<<kv.first<<" "<<kv.second<<"\n";return 0;
 }catch(const std::exception&e){std::cerr<<"est_beta_bychr: "<<e.what()<<"\n";return 1;}
}
