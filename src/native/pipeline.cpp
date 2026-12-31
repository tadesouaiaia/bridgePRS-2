#ifndef _WIN32
#include <sys/resource.h>
#endif
#include <unordered_set>
#include "version.hpp"
#include "bridge_stats.hpp"
#include "effect_corr.hpp"
#include "correlated.hpp"
#include "cli_help.hpp"
#include "logistic_ve.hpp"
#include "platform.hpp"
#include "plot_command.hpp"
#include "gui_result.hpp"
#include "run_folder.hpp"
#include <chrono>
#include <ctime>
#include <memory>
#include <set>
using namespace std;using namespace bridge;
#include <iomanip>

extern string executable;
namespace {
using SS=vector<string>;
void note(string);
bool allowQuantitative01=false;
string modelEffect="LINEAR",emptyFold="skip",ridgeSearch="refined",splitRoot="symmetric",scoreWindow="0";
bool rrCrossCorrs=false;
string root,cores,pheno,binary,fst;ofstream trace,report;
#include "run_report.hpp"
SS operator+(SS a,const SS&b){a.insert(a.end(),b.begin(),b.end());return a;}
// Keep one progress line for a chromosome loop or a complete set of folds.
string jobName(const SS& args){
 const string& action=args.front();
 if(action=="est_beta_bychr")return find(args.begin(),args.end(),"--precision")!=args.end()?"Saving SNP priors":"Calculating SNP weights";
 if(action=="est_beta_InformPrior_bychr")return "Updating SNP weights with base priors";
 if(action=="predict_bychr")return "Generating polygenic predictions";
 if(action=="pred_combine_en"||action=="pred_combine_prior_only"){
  bool combined=find(args.begin(),args.end(),"--models2")!=args.end();
  auto val=find(args.begin(),args.end(),"--valid.data");
  if(val==args.end()||++val==args.end()||*val=="0")
   return combined?"Combining scores and saving SNP weights":"Tuning scores and saving SNP weights";
  return combined?"Combining scores and evaluating predictions":"Evaluating predictions";
 }
 if(action=="tune_sumstats")return "Tuning with independent GWAS summaries";
 if(action=="make_sumstats_subset")return "Creating GWAS training and tuning splits";
 if(action=="all_snp_weights")return "Estimating SNP weights for the split";
 if(action=="pool_snp_scores")return "Pooling SNP weights across folds";
 if(action=="evaluate")return "Scoring the validation sample";
 return action;
}
void run(SS args){
 bool singleJob=!ui.active();
 if(singleJob)ui.task(jobName(args));
 if(auto active=getenv("BRIDGE_AUTOSOME_MASK"))report<<"BRIDGE_AUTOSOME_MASK="<<active<<endl;
 report<<"START="<<args[0]<<" COMMAND=bridgePRS-2 call";for(auto&s:args)report<<" "<<quoted(s);report<<endl;
 auto t=chrono::steady_clock::now();
 bool ok=host::launch(SS{executable,"call"}+args,root+"/logs/steps.log");
 report<<"STEP="<<args[0]<<" STATUS="<<(ok?"OK":"FAILED")<<" SECONDS="<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<endl;
 if(!ok&&args[0]=="pool_snp_scores"){
  auto it=find(args.begin(),args.end(),"--workdir");
  if(it!=args.end()&&++it!=args.end()){
   ifstream audit(*it+"/fold_selection.tsv");
   string line;
   int skipped=0,rows=0;
   while(getline(audit,line)){
    auto fields=split(line,'\t');
    if(fields.size()==5&&fields[0]!="fold"){++rows;skipped+=fields[4]=="skipped";}
    if(fields.size()==5&&fields[4]=="failed"&&fields[1]=="0"&&fields[2]=="0"&&fields[3]=="0")
     throw runtime_error("NO_ELIGIBLE_MODEL: No eligible model in any family in fold "+fields[0]+
      ". No candidate passed both split screens. No pooled weights produced. See "+*it+"/fold_screen.tsv");
   }
   if(rows>0&&rows==skipped)throw runtime_error("NO_ELIGIBLE_MODEL: No eligible model in any family across all "+to_string(rows)+" folds. No pooled weights produced. See "+*it+"/fold_screen.tsv");
  }
 }
 if(!ok&&args[0]=="make_sumstats_subset"){
  ifstream transcript(root+"/logs/steps.log");
  string line,reason;
  while(getline(transcript,line))if(line.find("make_sumstats_subset failed ")==0)reason=line;
  if(!reason.empty())throw runtime_error(reason);
 }
 check(ok,"Failed "+args[0]+". See "+root+"/logs/steps.log");
 if(singleJob)ui.complete();else ui.tick();
 trace<<args[0]<<"\t"<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<"\t"<<join(args,' ')<<endl;
}
map<string,string> normalized,relocatedLD;
map<string,string> effectiveN;
struct Pop{
 Pop()=default;
 map<string,string> cfg;string pop,path,ld,ids,qc,ss,suffix,N;
 string get(string k,string d="")const{auto it=cfg.find(k);return it==cfg.end()?d:it->second;}
 bool emptyBaseFold(int f)const{
  const auto omitted=split(get("MODEL_EMPTY_FOLDS"),',');
  return find(omitted.begin(),omitted.end(),to_string(f))!=omitted.end();
 }
 string file(string k)const{string s=get(k);check(!s.empty(),"Missing "+k);return (fs::path(path)/s).string();}
 Pop(string f,bool ignoreGWAS=false){path=fs::absolute(f).parent_path().string();for(auto&l:lines(f)){auto i=l.find('=');if(l.empty()||l[0]=='#'||i==string::npos)continue;auto v=l.substr(i+1);if(v.find_first_not_of(" \t\r")!=string::npos){
 string key=l.substr(0,i);key.erase(key.find_last_not_of(" \t")+1);if(key.empty())continue;
 key=upper(key.substr(key.find_first_not_of(" \t")));if(key.rfind("SSCOL-",0)==0)key="SSF-"+key.substr(6);
 if(key=="SSF-PV")key="SSF-P";
 if(key=="SSF-EAF"||key=="SSF-FRQ")key="SSF-FREQ";
 if(key=="tuning_phenotypes"||key=="TUNING_PHENOTYPES")key="PHENOTYPE_FILE";
 if(key=="validation_phenotypes"||key=="VALIDATION_PHENOTYPES")key="VALIDATION_FILE";
 string value=unquote(v.substr(v.find_first_not_of(" \t\r"),v.find_last_not_of(" \t\r")-v.find_first_not_of(" \t\r")+1));
 if(key=="PHENOTYPE_FILE"||key=="VALIDATION_FILE")check(!cfg.count(key)||cfg[key]==value,"Conflicting phenotype paths for "+key);
 if(key.rfind("SSF-",0)==0)check(set<string>{"SSF-SNPID","SSF-REF","SSF-ALT","SSF-BETA","SSF-P","SSF-CHR","SSF-SE","SSF-FREQ","SSF-N","SSF-POS","SSF-CASES","SSF-CONTROLS"}.count(key),"Unknown column override "+key+" in "+f);
 if(key.rfind("SSF-",0)==0)check(!cfg.count(key)||cfg[key]==value,"Conflicting "+key+" overrides in "+f);
 cfg[key]=value;}}
 if(!get("SUMSTATS_FIELDS").empty()){
  auto names=split(get("SUMSTATS_FIELDS"),',');check(names.size()==5,"SUMSTATS_FIELDS requires ID,REF,ALT,P,BETA");
  int k=0;for(auto field:{"SSF-SNPID","SSF-REF","SSF-ALT","SSF-P","SSF-BETA"})cfg.emplace(field,names[k++]);
 }
 if(!get("SUMSTATS_FILE").empty()){
  check(!cfg.count("SUMSTATS_PREFIX")&&!cfg.count("SUMSTATS_SUFFIX"),"SUMSTATS_FILE conflicts with prefix/suffix in "+f);
  cfg["SUMSTATS_PREFIX"]=get("SUMSTATS_FILE");
 }
 if(get("TUNING_MODE")=="indiv")cfg["TUNING_MODE"]="individual";
 if(get("TUNING_MODE")=="sumstats")cfg["TUNING_MODE"]="pumas";
 pop=get("POP");check(!pop.empty()&&pop.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==string::npos,"Invalid POP");
 if(cfg.count("MODEL_LD")){
  if(relocatedLD.count(pop))cfg["MODEL_LD"]=relocatedLD.at(pop)+"/chr";
  for(auto field:{"MODEL_IDS","MODEL_QC"}){
   if(get(string(field)+"_COPY").empty())continue;
   cfg[field]=file(string(field)+"_COPY");
  }
 }
 if(ignoreGWAS){ss=get("SUMSTATS_PREFIX").empty()?"":file("SUMSTATS_PREFIX");suffix=get("SUMSTATS_SUFFIX");N=get("SUMSTATS_SIZE");return;}
 if(get("SUMSTATS_PREFIX").empty()){N=get("SUMSTATS_SIZE");suffix=get("SUMSTATS_SUFFIX");return;}
 ld=file("LD_PATH")+"/chr";ids=file("LD_PATH")+"/"+get("LDPOP",pop)+"_IDs.txt";qc=file("SNP_FILE");ss=file("SUMSTATS_PREFIX");suffix=get("SUMSTATS_SUFFIX");N=get("SUMSTATS_SIZE");check(!N.empty()&&isfinite(num(N))&&num(N)>0,"Missing or invalid SUMSTATS_SIZE in "+f);
 if(normalized.count(f)){
  ss=normalized.at(f);suffix=".tsv.gz";
  for(auto k:{"SSF-SNPID","SSF-ALT","SSF-REF","SSF-BETA","SSF-P","SSF-POS"})cfg.erase(k);
 }
 }
 SS ref()const{return {"--bfile",ld,"--ld.ids",ids,"--strand.check","1","--by.chr","1","--n.cores",cores};}
 SS fieldsSS(bool sim)const{return {"--sumstats.snpID",sim?"SNP":get("SSF-SNPID","ID"),"--sumstats.betaID",sim?"BETA":get("SSF-BETA","BETA"),"--sumstats.allele1ID",sim?"ALLELE1":get("SSF-ALT","A1"),"--sumstats.allele0ID",sim?"ALLELE0":get("SSF-REF","REF"),"--sumstats.P",sim?"P":get("SSF-P","P")};}
};
// The process mask controls the next child only. Keep each population's
// own availability for later builds and for transferring saved priors.
string mask(22,'1'),validationMask(22,'1');
map<string,string> populationMasks,discoveryMasks;
void activatePopulation(const Pop& p){
 mask=populationMasks.at(p.pop);
 host::environment("BRIDGE_AUTOSOME_MASK",mask.c_str());
 report<<"ACTIVE_POPULATION="<<p.pop<<"  CHROMOSOME_MASK="<<mask<<endl;
}
string overlapMask(const string& a,const string& b){
 string out=a;
 for(size_t j=0;j<out.size();++j)if(b.at(j)=='0')out[j]='0';
 return out;
}
struct ScopedChromosomes {
 explicit ScopedChromosomes(const string& shared){
  check(shared.find('1')!=string::npos,"No common chromosomes for the requested operation");
  host::environment("BRIDGE_AUTOSOME_MASK",shared.c_str());
 }
 ~ScopedChromosomes(){host::environment("BRIDGE_AUTOSOME_MASK",mask.c_str());}
};
#include "outcome.hpp"
void blocks(const Pop&p,string block){
 ui.task("Defining LD blocks for "+p.pop);
 fs::create_directories(block);for(int i:chromosomes()){string c=to_string(i),out=block+"/chr"+c;
 run({"blocks","--bfile",p.ld+c,"--chr",c,"--keep",p.ids,"--extract",p.qc,"--maf","0.001","--blocks","no-pheno-req","no-small-max-span","--blocks-min-maf","0.001","--blocks-strong-lowci","0.51","--blocks-strong-highci","0.831","--blocks-recomb-highci","0.55","--blocks-max-kb","500","--blocks-inform-frac","0.1","--out",out});Writer gz(out+".blocks.det.gz");for(auto&line:lines(out+".blocks.det"))gz.line(line);fs::remove(out+".blocks.det");}
 ui.complete();
}
struct Fit{
 const Pop&p;bool sim,base;string dir,ss,suf,cl,m1,prior,pred,params;
 Fit(const Pop&pop,bool b,string d,bool summary,bool create=true):p(pop),sim(summary),base(b),dir(d+"/"){
 ss=sim?dir+"sumstat_subset/chr":p.ss;suf=sim?".dat.gz":p.suffix;cl=dir+"clump/"+p.pop+"_clump";m1=dir+"beta/"+p.pop+"_beta";prior=dir+"prior/"+p.pop+"_prior";pred=dir+"predict/"+p.pop+"_predict";params=sim?dir+"prs_sumstats/best_model_params.dat":pred+"_best_model_params.dat";
 if(create)for(auto s:{"clump","beta","prior","predict","quantify"})fs::create_directories(dir+s);}
 SS common()const{return p.ref()+p.fieldsSS(sim)+SS{"--sumstats",ss,"--by.chr.sumstats",suf};}
 void train(string step="all"){
 if(step!="beta"){
 bool singleJob=!ui.active();
 if(singleJob)ui.task("Clumping SNPs for "+p.pop);
 for(int i:chromosomes()){string c=to_string(i),out=cl+"_"+c;
 run({"clump","--bfile",p.ld+c,"--chr",c,"--clump",ss+c+suf,"--clump-field",sim?"P":p.get("SSF-P","P"),"--clump-snp-field",sim?"SNP":p.get("SSF-SNPID","ID"),"--clump-p1",base||sim?"0.1":"0.01","--clump-p2","0.1","--clump-kb","1000","--clump-r2","0.01","--keep",p.ids,"--extract",p.qc,"--maf","0.001","--out",out});
 Writer w(out+".clumped.gz");ifstream in(out+".clumped");check(bool(in),"Missing clumps "+out);string line;while(getline(in,line))w.line(line);fs::remove(out+".clumped");}
 if(singleJob)ui.complete();
 }
 if(step=="clump")return;
 run(SS{"est_beta_bychr","--clump.stem",cl,"--beta.stem",m1,"--lambda",base?"0.1,0.2,0.5,1,2,5,10,20":"0.2,0.5,1,2,5,10,20,50","--S","0,0.25,0.5,0.75,1"}+common());}
 void precision(){run(SS{"est_beta_bychr","--clump.stem",cl,"--beta.stem",prior,"--param.file",params,"--precision","TRUE"}+common());}
 CorrStudy discovery()const{
  return {ss,suf,p.ld,p.ids,p.qc,num(p.N)*(sim?.6:1.),sim,populationMasks.at(p.pop)};
 }
 void transfer(const Fit&b,string dest,int fold=0){
  const auto& available=populationMasks.at(b.p.pop);
  SS args{"--prior-mask",available,"--retained-file",dest+".retained"};
  if(!sim)args=args+SS{"--target-qc",p.qc};
  if(rrCrossCorrs){
   auto e=estimate_correlation(b.discovery(),discovery());
   record_correlation(e,root,p.pop,b.p.pop,fold);
   note("EFFECT_CORR  "+p.pop+" <- "+b.p.pop+"  FOLD="+to_string(fold)+"  STATUS="+e.status+
        "  MARKERS="+to_string(e.markers)+(e.usable()?"  RHO="+fmt(e.rho)+"  ALPHA="+fmt(e.alpha):"  WARNING=Using original prior because signal was insufficient"));
   if(e.status=="clipped")note("WARNING Effect correlation outside [-1,1]. Raw estimate "+fmt(e.raw)+" in "+root+"/effect_correlation.tsv");
   if(e.usable()) args=args+SS{"--prior-scale",fmt(e.alpha),"--prior-noise",fmt(e.noise),"--prior-residual",fmt(e.residual)};
  }
  run(SS{"est_beta_InformPrior_bychr","--prior",b.prior,"--param.file",b.params,"--beta.stem",dest,"--fst",fst,"--N.pop1",b.p.N,"--N.pop2",p.N,"--ranking",sim?"pv":"f.stat"}+common()+args);
 }
 SS traits()const{return {"--test.data",p.file("PHENOTYPE_FILE"),"--valid.data",(base||p.get("VALIDATION_FILE").empty())?"0":p.file("VALIDATION_FILE"),"--pheno.name",pheno,"--binary",binary,"--n.cores",cores};}
 void predict(){run(SS{"predict_bychr","--beta.stem",m1,"--out.file",pred,"--bfile",p.file("GENOTYPE_PREFIX"),"--ranking",binary=="1"&&dir.find("prs-prior_")!=string::npos?"f.stat":"pv","--strand.check","1","--by.chr","1"}+traits());}
 void quantify(bool only=false){run(SS{only?"pred_combine_prior_only":"pred_combine_en","--models1",m1,"--pred1",pred,"--outfile",dir+"quantify/"+p.pop+"_quantify"}+traits());}
 void moment(string bd,string f,SS extra={}){
  if(emptyFold=="skip")extra=extra+SS{"--allow-no-loci","1"};
  run(SS{"all_snp_weights","--stage1",m1,"--blockdir",bd,"--fold",f,"--workdir",root+"/"+p.pop}+p.ref()+extra);
 }
};
void restrictBase(Pop&b,const Pop&t){
 string pre=root+"/save/sumstats/ss."+b.pop+".";
 fs::create_directories(root+"/save/sumstats");
 for(int i:chromosomes()){
 string c=to_string(i);Table tt(t.ss+c+t.suffix),bb(b.ss+c+b.suffix);unordered_set<string> ids;
 for(auto&r:tt.rows)ids.insert(r[tt.col(t.get("SSF-SNPID","ID"))]);
 Writer out(pre+c+".out.gz");out.line(join(bb.header,'\t'));
 for(auto&r:bb.rows)if(ids.count(r[bb.col(b.get("SSF-SNPID","ID"))]))out.line(join(r,'\t'));
 }
 b.ss=pre;b.suffix=".out.gz";
}
void assess(const Args&a){
 Table w(a.req("--weights"));string prefix=a.req("--bfile");
 int col=w.col(a.get("--column","beta3"));map<string,int> idx;
 for(int i=0;i<int(w.rows.size());i++)check(idx.emplace(w.rows[i][0],i).second,"Duplicate weight SNP");
 vector<double> trait;vector<string> ids;
 bool withY=!a.get("--pheno").empty();
 if(withY){Table y(a.req("--pheno"));for(auto&r:y.rows){ids.push_back(r[y.col("IID")]);trait.push_back(num(r[y.col(a.get("--phenotype","y"))]));}}
 else{Table fam(prefix+to_string(chromosomes().front())+".fam",false);for(auto&r:fam.rows)ids.push_back(r.at(1));}
 check(!ids.empty()&&set<string>(ids.begin(),ids.end()).size()==ids.size(),"Missing or nonunique sample IDs");
 vector<double> score(ids.size());
 set<string> used;
 for(int c:chromosomes()){Bed b(prefix+to_string(c));auto ix=b.ids(ids);check(ix.size()==ids.size(),"Validation ID mismatch");
 for(int j=0;j<int(b.variants.size());j++){auto&v=b.variants[j];if(!idx.count(v.id))continue;
 auto&r=w.rows[idx.at(v.id)];int sign=allele_switch(v.a1,v.a0,r[1],r[2],true);check(sign!=0,"Incompatible allele "+v.id);check(used.insert(v.id).second,"Duplicate genotype SNP");
 double effect=num(r.at(col));vector<double> x;for(auto i:ix)x.push_back(b.dose(j,i));double m=mean(x);check(isfinite(m),"All dosages missing");
 for(int i=0;i<int(x.size());i++){double z=isnan(x[i])?m:x[i];score[i]+=effect*(sign==1?z:2-z);}
 }}
 check(!used.empty(),"No matched SNPs");
 if(!withY){
  ofstream out(a.req("--out"));out<<"IID PRS\n";
  for(size_t i=0;i<ids.size();i++)out<<ids[i]<<" "<<fmt(score[i])<<"\n";
  out.close();check(bool(out),"Cannot write scores");
  cout<<"N="<<ids.size()<<" matched="<<used.size()<<" weights="<<idx.size()<<endl;
  return;
 }
 check(ids.size()>2&&cov(trait,trait)>0,"Validation requires at least three samples and a nonconstant outcome");
 bool constant=all_of(score.begin(),score.end(),[&](double z){return z==score.front();});
 double r=constant?NAN:cov(score,trait)/sqrt(cov(score,score)*cov(trait,trait));
 check(isfinite(score.front())&&(constant||isfinite(r)),"Invalid validation correlation");
 ofstream out(a.req("--out"));check(bool(out),"Cannot write scores");out<<"IID pheno PRS\n";for(int i=0;i<int(ids.size());i++)out<<ids[i]<<" "<<fmt(trait[i])<<" "<<fmt(score[i])<<"\n";
 if(constant){
  cout<<"N="<<ids.size()<<" matched="<<used.size()<<" weights="<<idx.size()<<" CONSTANT_SCORE r=NA adjR2=NA"<<endl;
  return;
 }
 cout<<"N="<<ids.size()<<" matched="<<used.size()<<" weights="<<idx.size()<<" r="<<fmt(r)<<" adjR2="<<fmt(1-(1-r*r)*(ids.size()-1.)/(ids.size()-2.))<<"\n";
}
bool hasLoci(const string& stem){
 for(int c:chromosomes())
  if(!Table(stem+"_beta_bar_chr"+to_string(c)+".txt.gz").rows.empty())return true;
 return false;
}
void tuneBase(Fit&x,const Pop&source,bool* unavailable=nullptr){
 const Pop&p=x.p;string mode=p.get("TUNING_MODE","individual");
 if(mode=="individual"){x.predict();return;}
 if(mode=="summary"){
 run(SS{"tune_sumstats","--beta.stem",x.m1,"--tuning.sumstats",p.file("TUNING_SUMSTATS_PREFIX"),"--tuning.suffix",p.get("TUNING_SUMSTATS_SUFFIX",".tsv.gz"),"--out.file",x.pred}+p.ref());return;}
 check(mode=="pumas","Invalid TUNING_MODE");int reps=stoi(p.get("PUMAS_REPEATS","5"));check(reps>=2,"Need at least two repeats");
 unsigned seed=stoul(p.get("PUMAS_SEED","20261218"));vector<double> scores;SS names,cuts;
 ui.task("Tuning "+p.pop+" on "+to_string(reps)+" simulated GWAS splits");
 string input=splitInput(source,x.dir);
 for(int i=0;i<reps;i++){
 string dir=x.dir+"predict/pumas/split_"+to_string(i+1),tr=dir+"/train.chr",va=dir+"/tune.chr";
 fs::create_directories(dir);
 run(SS{"split_sumstats","--sumstats",input,"--suffix",".gz","--train",tr,"--tune",va,"--train.fraction",p.get("PUMAS_FRACTION","0.8"),"--seed",to_string(seed+i)}+p.ref());
 Pop q=source;q.ss=tr;q.suffix=".tsv.gz";q.cfg["SSF-ALT"]="A1";q.cfg["SSF-REF"]="REF";q.cfg["SSF-SNPID"]="ID";q.cfg["SSF-P"]="P";q.cfg["SSF-BETA"]="BETA";
 Fit r(q,true,dir,false);r.train();
 // A raw mixed run can keep its other families when a required 80/20
 // training fit has no loci. Do not select on a different subset of draws.
 if(unavailable&&!hasLoci(r.m1)){
  *unavailable=true;
  ui.complete();
  note("WARNING No loci for "+p.pop+" in base tuning split "+to_string(i+1)+". Omitting this fit.");
  return;
 }
 run(SS{"tune_sumstats","--beta.stem",r.m1,"--tuning.sumstats",va,"--out.file",r.pred}+p.ref());
 Table tab(r.pred+"_summary_grid.tsv");if(!i)scores.resize(tab.rows.size());check(tab.rows.size()==scores.size(),"Tuning grid length mismatch");
 for(size_t j=0;j<scores.size();j++){auto&row=tab.rows[j];if(!i){names.push_back(row[0]);cuts.push_back(row[1]);}check(row[0]==names[j]&&row[1]==cuts[j],"Tuning grid mismatch");scores[j]+=num(row.at(tab.col("adjusted_r2")));}}
 ofstream g(x.pred+"_summary_grid.tsv");g<<"model\tp\tmean_adjusted_r2\n";for(size_t j=0;j<scores.size();j++)g<<names[j]<<"\t"<<cuts[j]<<"\t"<<fmt(scores[j]/reps)<<"\n";
 int best=max_element(scores.begin(),scores.end())-scores.begin();auto m=split(names[best],'_');ofstream(x.params)<<"S.opt lambda.opt p.opt\n"<<m.at(2)<<" "<<m.at(1)<<" "<<cuts[best]<<"\n";
 ui.complete();
}
void plotData(const Pop&p,string model=""){
 fs::create_directories(root+"/plot_data");
 string dest=root+"/plot_data/"+p.pop+".gwas.gz";
 if(!model.empty()){
  string old=model+"/plot_data/"+p.pop+".gwas.gz";
  if(fs::exists(old))fs::copy_file(old,dest,fs::copy_options::overwrite_existing);
  return;
 }
 if(p.ss.empty())return;
 Writer w(dest);w.line("CHR BP SNP P BETA A1 REF");
 for(int i:chromosomes()){
  string c=to_string(i);Table tab(p.ss+c+p.suffix);
  string pos=p.get("SSF-POS","POS");if(!tab.idx.count(pos))pos="BP";
  if(!tab.idx.count(pos)){report<<"PLOT_DATA_SKIPPED="<<p.pop<<" missing position"<<endl;fs::remove(dest);return;}
  int bp=tab.col(pos),id=tab.col(p.get("SSF-SNPID","ID")),pv=tab.col(p.get("SSF-P","P")),be=tab.col(p.get("SSF-BETA","BETA")),a1=tab.col(p.get("SSF-ALT","A1")),a0=tab.col(p.get("SSF-REF","REF"));
  for(auto&r:tab.rows)w.line(join({c,r.at(bp),r.at(id),r.at(pv),r.at(be),r.at(a1),r.at(a0)},' '));
 }
 report<<"PLOT_DATA="<<dest<<endl;
}
void prepare(const Pop&p,int nf,unsigned seed,string where=""){string d=where.empty()?root+"/"+p.pop:where,bd=d+"/blocks";blocks(p,bd);unsigned s=seed;for(unsigned char c:p.pop)s=s*131+c;
 run(SS{"make_sumstats_subset","--split-root",splitRoot,"--blockdir",bd,"--workdir",d,"--sumstats",p.ss,"--by.chr.sumstats",p.suffix,"--qc.snplist",p.qc,"--N.pop",p.N,"--prop.train","0.6","--prop.test","0.3","--n.folds",to_string(nf),"--seed",to_string(s)}+p.ref()+p.fieldsSS(false));}
string optpath(const Pop&p,string k){return p.get(k).empty()?"":p.file(k);}
string method(const Pop&p){
 string m=p.get("TUNING_MODE","individual");
 if(m=="individual")return "Individual";
 return m=="summary"?"IndependentSummary":"SumstatsOnly";
}
void describe(const Pop&p,string role,string how){
 report<<"\n"<<role<<"="<<p.pop<<"\n"<<(role=="BASE"?"BUILD":"TARGET")<<"-METHOD="<<how
 <<"\nSUMSTATS_PATH="<<p.ss<<"\nSUMSTATS_SUFFIX="<<p.suffix<<"\nN="<<p.N
 <<"\nLD_PREFIX="<<p.ld<<"\nLD_IDS="<<p.ids<<"\nSNP_FILE="<<p.qc
 <<"\nGENOTYPE_PREFIX="<<optpath(p,"GENOTYPE_PREFIX")<<"\nTUNING_PHENOTYPES="<<optpath(p,"PHENOTYPE_FILE")
 <<"\nVALIDATION_PHENOTYPES="<<optpath(p,"VALIDATION_FILE")<<"\nTUNING_SUMSTATS_PREFIX="<<optpath(p,"TUNING_SUMSTATS_PREFIX")<<endl;
}
int buildFolds(Pop&b,int nf,unsigned seed){
 ui.stage("Fit base "+b.pop+" (summary tuning)");
 prepare(b,nf,seed);
 ui.task("Fitting base priors for "+to_string(nf)+" folds");
 SS omitted;
 for(int i=1;i<=nf;i++){
  string f=to_string(i),d=root+"/"+b.pop;
  Fit x(b,true,d+"/fold"+f,true);x.train();x.moment(d+"/blocks",f);
  const string marker=x.dir+"prs_sumstats/empty_fold.txt";
  if(fs::exists(marker)){
   check(emptyFold=="skip"&&!fs::exists(x.params)&&lines(marker)==SS{"NO_LOCI"},"Inconsistent base fold "+f);
   omitted.push_back(f);
  }else{
   x.precision();
   note("BASE_FOLD="+f+"  POP="+b.pop+"  S,lambda,p="+lines(x.params).at(1));
  }
 }
 b.cfg["MODEL_EMPTY_FOLDS"]=join(omitted);
 ui.complete();
 if(!omitted.empty())note("WARNING Base "+b.pop+" has no loci in folds "+join(omitted)+". Keep the target and other available bases in these folds.");
 return nf-int(omitted.size());
}
// Coordinate descent and finite-precision pooling can depend on column order.
// Match the archived EUR-first column layout and sort all remaining labels.
// Only the layout changes. The Fst and penalty are common to every base.
vector<size_t> priorColumns(const vector<Pop>&ps){
 vector<size_t> order;
 for(size_t i=1;i<ps.size();++i)order.push_back(i);
 sort(order.begin(),order.end(),[&](size_t i,size_t j){
  const auto&a=ps[i].pop;const auto&b=ps[j].pop;
  if((a=="EUR")!=(b=="EUR"))return a=="EUR";
  return a<b;
 });
 if(order.size()>1){
  SS names;for(size_t i:order)names.push_back(ps[i].pop);
  report<<"PRIOR_COLUMN_ORDER="<<join(names)<<endl;
 }
 return order;
}
void finishSummary(const vector<Pop>&ps,const SS&models,int nf,unsigned seed){
 auto&t=ps[0];ui.stage("Fit target "+t.pop+" (summary tuning)");prepare(t,nf,seed);
 ui.task("Fitting target scores for "+to_string(nf)+" folds");
 auto order=priorColumns(ps);
 for(int i=1;i<=nf;i++){
  string f=to_string(i),end="/fold"+f;Fit a(t,false,root+"/"+t.pop+end,true);
  // Construct the complete stand-alone target branch before checking priors.
  a.train();SS extra,contributing,omitted;
  vector<Fit> sources;vector<size_t> slots;
  for(size_t k=0;k<order.size();++k){
   size_t j=order[k];const auto& b=ps[j];
   const bool fixed=b.get("MODEL_TARGET_PRIOR")=="fixed";
   if(fixed?b.get("MODEL_NO_LOCI")=="1":b.emptyBaseFold(i)){
    check(emptyFold=="skip","A required base fold has no loci");
    omitted.push_back(b.pop);continue;
   }
   sources.emplace_back(b,true,models.at(j-1)+(fixed?"/build-model_"+b.pop:"/"+b.pop+end),!fixed,false);
   slots.push_back(k+2);
  }
  for(size_t k=0;k<sources.size();++k){
   auto& x=sources[k];string dest=a.dir+"beta/prior_"+x.p.pop;
   a.transfer(x,dest,i);
   extra=extra+SS{"--stage"+to_string(slots[k]),dest};
   if(lines(dest+".retained").at(0)!="0")contributing.push_back(x.p.pop);
  }
  report<<"TARGET_FOLD="<<f<<" TARGET="<<t.pop<<" CONTRIBUTING_BASES="<<join(contributing)
        <<" EMPTY_BASES="<<join(omitted)<<(contributing.empty()?" FALLBACK=target_only":"")<<endl;
  a.moment(root+"/"+t.pop+"/blocks",f,extra+SS{"--score-ld-kb",scoreWindow});
 }
 ui.complete();
 report<<"EMPTY_FOLD_POLICY="<<emptyFold<<endl;
 SS poolArgs={"pool_snp_scores","--ridge-search",ridgeSearch,"--empty-fold",emptyFold,"--workdir",root+"/"+t.pop,"--N.pop",t.N,"--prop.train","0.6","--prop.test","0.3","--n.folds",to_string(nf)};
 run(poolArgs);
 ifstream audit(root+"/"+t.pop+"/fold_selection.tsv");
 SS skipped,within,relaxed;
 for(string line;getline(audit,line);){
  const auto fields=split(line,'\t');
  if(fields.size()!=5||fields[0]=="fold")continue;
  const auto& source=fields[4];
  if(source=="skipped")skipped.push_back(fields[0]);
  else if(source.find("rescue_")==0){relaxed.push_back(fields[0]);report<<"WARNING EXPERIMENTAL_RESCUE "<<line<<endl;}
  else if(source.find("_only")!=string::npos){within.push_back(fields[0]);report<<"WARNING JOINT_EMPTY FALLBACK "<<line<<endl;}
 }
 const string used=to_string(nf-skipped.size())+"/"+to_string(nf);
 report<<"FOLDS_USED="<<used<<" SKIPPED="<<join(skipped)<<endl;
 ui.row("Summary tuning",{used+" folds used",within.empty()?"":"Single family: "+join(within),relaxed.empty()?"":"Experimental "+emptyFold+" recovery: "+join(relaxed)});
 if(!skipped.empty())note("WARNING No model qualified in fold"+string(skipped.size()>1?"s ":" ")+join(skipped)+". Omitted from pooling. See "+ui.path(root)+"/"+t.pop+"/fold_selection.tsv");
}
string exportBase(const Fit&x){
 Table par(x.params);double threshold=num(par.rows.at(0).at(par.col("p.opt")));
 string path=x.dir+"weights.dat";ofstream w(path);check(bool(w),"Cannot export weights");
 w<<"SNP A1 A0 beta\n";
 for(int c:chromosomes()){
  Table t(x.prior+"_beta_bar_chr"+to_string(c)+".txt.gz");
  for(auto&r:t.rows)if(num(r[t.col("p.value")])<=threshold)
   w<<r[0]<<" "<<r[t.col("effect.allele")]<<" "<<r[t.col("ref.allele")]<<" "<<r.back()<<"\n";
 }
 w.close();check(bool(w),"Cannot save weights");return path;
}
void validate(const Pop&t,string weights,string col,string output,string sample="VALIDATION_FILE"){
 check(!optpath(t,"GENOTYPE_PREFIX").empty(),"Scoring requires GENOTYPE_PREFIX");
 fs::create_directories(output);
 ScopedChromosomes score(overlapMask(mask,validationMask));
 run({"evaluate","--weights",weights,"--column",col,"--pheno",t.file(sample),"--phenotype",pheno,"--bfile",t.file("GENOTYPE_PREFIX"),"--out",output+"/scores.dat"});
 report<<"EVALUATION="<<t.file(sample)<<" WEIGHTS="<<weights<<" COLUMN="<<col<<endl;
 if(binary=="0"){
  Table scores(output+"/scores.dat");
  vector<double> y,x;
  for(const auto& r:scores.rows){y.push_back(num(r.at(1)));x.push_back(num(r.at(2)));}
  double v=cov(y,y)*cov(x,x);
  double r=v>0?cov(y,x)/sqrt(v):NAN;
  ui.row("Validation",{"N = "+to_string(y.size()),"Pearson r: "+(isfinite(r)?ui.number(r):"NA"),
                       "Adjusted R2: "+(isfinite(r)?ui.number(1-(1-r*r)*(y.size()-1.)/(y.size()-2.)):"NA")});
 }
}
#include "universal_base.hpp"
#include "base_models.hpp"
// Carry small identity/eligibility files, but leave PLINK reference genotypes external.
void saveReference(ostream& out,const Pop& b){
 for(auto field:{"MODEL_IDS","MODEL_QC"}){
  const string rel="inputs/"+b.pop+"/"+field+".txt";
  const string src=string(field)=="MODEL_IDS"?b.ids:b.qc;
  fs::copy_file(src,root+"/"+rel,fs::copy_options::overwrite_existing);
  out<<field<<"_COPY="<<rel<<"\n";
 }
}
void saveModel(const Pop&b,int folds,unsigned seed,BaseModels&out,bool multi,bool onlyFolds=false,bool frozen=false,string refit=""){
 string tmp=root+"/model.tmp";ofstream f(tmp);
 const bool individual=method(b)=="Individual";
 f<<"MODEL_VERSION="<<(refit.empty()?2:3)<<"\nMODEL_BUILD=" BRIDGE_VERSION "\nMODEL_ESTIMATOR="<<(refit.empty()?method(b):"FOLD60_AND_U60_FULL")
  <<"\nMODEL_ORIGINAL_GWAS="<<b.file("SUMSTATS_PREFIX")<<"\nMODEL_N_EFFECTIVE="<<(effectiveN.count(b.pop)?effectiveN.at(b.pop):b.N)<<"\n";
 if(!refit.empty()){
  f<<"MODEL_SUMMARY_PRIOR=paired\nMODEL_FOLD_VARIANCE=block\nMODEL_FOLD_REFIT=no\nMODEL_INDIVIDUAL_PRIOR=U60_FULL\n";
  f<<"MODEL_TRAIN=0.6\nMODEL_TUNE=0.4\nMODEL_VARIANCE=chromosome\nMODEL_FULL_REFIT="<<(b.get("MODEL_NO_LOCI")=="1"?"no":"yes")<<"\n";
  if(b.get("MODEL_NO_LOCI")!="1"){
   Table stats(root+"/build-model_"+b.pop+"/refit.tsv");
   for(string key:{"selected","clumps","snps","active","mean","port_snps"}){
    string v=stats.rows.at(0).at(stats.col(key));
    f<<"MODEL_"<<upper(key)<<"="<<v<<"\n";
    report<<"REFIT_"<<upper(key)<<"="<<v<<"\n";
   }
  }
  note("BASE_REFIT="+b.pop+"  FULL_N="+b.N+"  MODEL_VERSION=3  PORT="+b.get("MODEL_PORT"));
 }
 if(!refit.empty())f<<"MODEL_REFIT="<<refit<<"\nMODEL_SELECTION_DRAWS=5\nMODEL_PORT="<<b.get("MODEL_PORT")<<"\n";
 f<<"MODEL_SPLIT_ROOT="<<splitRoot<<"\nMODEL_SELECTION="<<b.get("MODEL_SELECTION","explicit")<<"\n";
 if(b.get("MODEL_NO_LOCI")=="1")f<<"MODEL_NO_LOCI=1\n";
 if(folds&&!b.get("MODEL_EMPTY_FOLDS").empty())f<<"MODEL_EMPTY_FOLDS="<<b.get("MODEL_EMPTY_FOLDS")<<"\n";
 f<<"MODEL_DISCOVERY_CHROMOSOMES="<<discoveryMasks.at(b.pop)<<"\n";
 f<<"MODEL_EFFECT="<<modelEffect<<"\nMODEL_CHROMOSOMES="<<getenv("BRIDGE_AUTOSOME_MASK")<<"\nPOP="<<b.pop<<"\nSUMSTATS_SIZE="<<b.N<<"\nMODEL_METHOD="<<method(b)<<"\nMODEL_SEED="<<seed<<"\nMODEL_FOLDS="<<folds<<"\nMODEL_BINARY="<<(individual?binary:"unknown")<<"\nMODEL_TRAIT="<<(individual?pheno:"unknown")<<"\nSOURCE=inputs/"<<b.pop<<"/chr"<<"\n";
 f<<"SUMSTATS_SUFFIX="<<b.suffix<<"\nMODEL_LD="<<b.ld<<"\nMODEL_IDS="<<b.ids<<"\nMODEL_QC="<<b.qc<<"\n";
 saveReference(f,b);
 if(refit.empty())for(auto k:{"GENOTYPE_PREFIX","PHENOTYPE_FILE","TUNING_SUMSTATS_PREFIX"})if(!b.get(k).empty())f<<k<<"="<<b.file(k)<<"\n";
 f.close();check(bool(f),"Model write failed");string file=root+"/model"+(multi?"-"+b.pop:"")+".config";
 fs::rename(tmp,file);
 if(!onlyFolds){
  string kind=method(b)=="Individual"?"individual":"sumstats";
  out.add(b.pop,kind+(frozen?"_port":""),file);
 }
 if(folds)out.add(b.pop,"folds",file);
}
// Score every genotype before opening any phenotype file. Evaluation is a separate join.
void portFrozen(const Pop&t,const Fit&x){
 string d=root+"/prs-port_"+t.pop+"-"+x.p.pop;
 fs::create_directories(d);
 string weights=d+"/weights.dat";
 string portability=x.p.get("MODEL_PORT","legacy");
 check(portability!="empty","No portable weights for "+x.p.pop+". Rebuild with pipeline base --tuneData sumstats --prepare-port and check SNP eligibility.");
 string source=x.dir+(portability=="separate"?"port/weights.dat":"weights.dat");
 note("PORT_SOURCE="+portability+"  FILE="+source);
 fs::copy_file(source,weights);
 string all=d+"/all_scores.dat";
 report<<"WEIGHTS="<<weights<<"\nTARGET_TUNING=None\nTARGET_GWAS_USED=No"<<endl;
 run({"evaluate","--weights",weights,"--column","beta","--bfile",t.file("GENOTYPE_PREFIX"),"--out",all});
 string key="VALIDATION_FILE";
 if(t.get(key).empty()){report<<"EVALUATION=None"<<endl;return;}
 Table scores(all),y(t.file(key));
 map<string,string> byId;
 for(auto&r:scores.rows)check(byId.emplace(r[0],r.at(1)).second,"Duplicate genotype IID");
 vector<double> observed,prs;
 set<string> seen;int id=y.col("IID"),trait=y.col(pheno);
 ofstream sub(d+"/scores.dat");check(bool(sub),"Cannot open evaluation output");
 sub<<"IID pheno PRS\n";
 for(auto&r:y.rows){
  string iid=r.at(id);check(seen.insert(iid).second,"Duplicate evaluation IID "+iid);
  check(byId.count(iid),"Missing genotype IID "+iid);
  double z=num(r.at(trait));if(!isfinite(z))continue;
  observed.push_back(z);prs.push_back(num(byId.at(iid)));
  sub<<iid<<" "<<fmt(z)<<" "<<byId.at(iid)<<"\n";
 }
 check(bool(sub),"Failed writing evaluation");
 size_t n=prs.size();
 double r=n>2?cov(prs,observed)/sqrt(cov(prs,prs)*cov(observed,observed)):NAN;
 ofstream stats(d+"/evaluation.tsv");check(bool(stats),"Cannot save evaluation");
 stats<<"N\tPearson_r\tlinear_adjusted_R2\n"<<n<<"\t"<<(isfinite(r)?fmt(r):"NA")<<"\t"<<(isfinite(r)?fmt(1-(1-r*r)*(n-1.)/(n-2.)):"NA")<<"\n";
 report<<"EVALUATION="<<t.file(key)<<"\nEVALUATION_ROLE=EvaluationOnly\nN_EVALUATED="<<n<<"\nPEARSON_R="<<(isfinite(r)?fmt(r):"NA")<<endl;
}
void standardTarget(const vector<Pop>&ps,const SS&models){
 const auto&t=ps.front();
 // Run the independent branches in the same order as the final score columns.
 ui.stage("Stage 1: prs-single / Fit "+t.pop+" from its own GWAS");
 Fit a(t,false,root+"/prs-single_"+t.pop,false);
 a.train();a.predict();if(binary=="0")a.quantify();

 auto prior=[&](size_t j){
  return Fit(ps[j],true,models.at(j-1)+"/build-model_"+ps[j].pop,false,false);
 };
 auto order=priorColumns(ps);
 string tag=t.pop;
 for(size_t i=1;i<ps.size();++i)tag+="-"+ps[i].pop;
 string d=root+"/prs-combined_"+tag;fs::create_directories(d);
 SS extra,sources;
 vector<Fit> active;
 for(auto j:order){
  if(ps[j].get("MODEL_NO_LOCI")=="1"){
   note("WARNING No fitted loci for "+ps[j].pop+". Keeping the target and other priors.");
   continue;
  }
  active.push_back(prior(j));
 }
 for(auto& input:active){
  const string& name=input.p.pop;
  ui.stage("Stage 2: prs-prior / Update "+t.pop+" effects using "+name);
  Fit y(t,false,root+"/prs-prior_"+t.pop+"-"+name,false);
  y.transfer(input,y.m1);
  if(lines(y.m1+".retained").at(0)=="0"){
   note("WARNING No compatible SNPs for "+name+". Keeping the target and other priors.");
  }else{
   y.predict();
   // The validation set must play no role in checking estimability.
   Table scores(y.pred+"_all_preds_test.dat");bool varying=false;
   for(const auto& row:scores.rows){
    for(size_t c=1;c<row.size();++c)
     if(num(row[c])!=num(scores.rows.front()[c])){varying=true;break;}
    if(varying)break;
   }
   if(varying){
    if(binary=="0")y.quantify(true);
    string family=to_string(sources.size()+2);
    extra=extra+SS{"--models"+family,y.m1,"--pred"+family,y.pred};
    sources.push_back(name);
   }else note("WARNING Constant tuning scores for "+name+". Omitting this prior.");
  }
 }
 report<<"STAGE2_PRIORS="<<join(sources)<<endl;
 if(sources.empty()){
  note("WARNING No usable prior. Returning the independently tuned target only.");
  if(binary!="0")a.quantify();
  string src=a.dir+"quantify/"+t.pop+"_quantify",dest=d+"/"+t.pop+"_weighted_combined";
  fs::copy_file(src+"_snp_weights.dat",dest+"_snp_weights.dat");
  if(t.get("VALIDATION_FILE").empty())return;
  Table values(src+"_preds.dat");
  ofstream f(dest+"_preds.dat");
  f<<"IID pheno Stage1 Stage2 Stages1+2 Weighted\n";
  for(const auto& r:values.rows)f<<r.at(0)<<" "<<r.at(1)<<" "<<r.at(2)<<" NA NA "<<r.at(2)<<"\n";
  auto stats=split(lines(src+"_var_explained.txt").at(1),',');stats.erase(stats.begin());
  ofstream v(dest+"_var_explained.txt");
  v<<"---,Prob,Est,2.5%,97.5%\nStage1,1,"<<join(stats)<<"\nWeighted,1,"<<join(stats)<<"\n";
  f.close();v.close();check(f&&v,"Cannot write target-only fallback");
  return;
 }
 ui.stage("analyze / Combine Stage 1 and Stage 2 scores for "+t.pop);
 run(SS{"pred_combine_en","--models1",a.m1,"--pred1",a.pred,"--outfile",d+"/"+t.pop}+extra+a.traits());
}
#include "method_plan.hpp"
#include "statistical_options.hpp"
#include "input.hpp"
#include "setup.hpp"
#include "discover.hpp"
#include "readiness.hpp"
#include "preflight.hpp"
#include "joint_inputs.hpp"
#include "procedure_log.hpp"

void finishAnalysis(const string& repeat, gui::Result* desktop, const string& scores, size_t scoreCount=1, bool makeReport=true){
 string after;
 if(makeReport){
  const bool tutorial=!repeat.empty();
  if(tutorial)check(fs::is_regular_file(scores),"Missing validation scores in "+root);
  if(desktop)desktop->folder=run_folder::reportDirectory(fs::absolute(root)).string();
  report.flush();
  ui.startLine(ui.label("Report")+"Making the one-page summary");
  try {
   const auto pdf=plotting::write(root,{},false,tutorial?scoreCount:0,true).string();
   ui.complete();
   if(desktop){
    desktop->pdf=pdf;
    after="Results folder: "+desktop->folder+"\n  Summary plot: "+pdf;
   }else if(tutorial){
    after="Validation scores: "+ui.path(scores)+"\n"
          "     Summary plot: "+ui.path(pdf)+"\n\n"
          "You can run the same analysis with a single command:\n"+repeat;
   }else ui.field("Summary plot",ui.path(pdf));
  } catch(const exception& e) {
   if(tutorial)throw;
   // Keep the completed fit available for a report retry.
   ui.finish(false);
   const string warning=string("Could not create the PDF. ")+e.what();
   if(desktop){
    desktop->warning=warning;
    after="Results folder: "+desktop->folder;
   }
   ui.field("Warning",warning);
   ui.field("Retry report",plotting::command(root));
  }
 }
 report<<"END_UNIX="<<time(nullptr)<<"\nSTATUS=SUCCESS"<<endl;
 ui.done(after);
}
}
static int pipeline(int n,char**v,const string& repeat,gui::Result* desktop=nullptr)try{
 if(n&&string(v[0])!="evaluate")host::environment("BRIDGE_AUTOSOME_MASK",nullptr);
 check(n>0,"Expected pipeline command");
 string op=v[0],seed=getenv("BRIDGE_CPP_SEED")?getenv("BRIDGE_CPP_SEED"):"20261218",targetConfig,step="all";
 bool setup=op=="setup",oldSetup=false;
 if(setup)for(int j=1;j<n;j++)if(string(v[j])=="--pop"||string(v[j])=="--data")oldSetup=true;
 if(oldSetup)cout<<"Template generation only. Use tools setup --config_files to validate the result."<<endl;
 if(oldSetup||op=="make-config"||op=="create-configs"){setupConfigs(n-1,v+1);return 0;}
 bool reform=op=="reformat-sumstats";
 bool checking=setup||reform||op=="check-requirements"||op=="check-pop"||op=="check-pops"||op=="check-data"||op=="check";
 if(setup&&(n==1||string(v[1])=="--help")){
  cout<<"bridgePRS-2 tools setup --targetDir DIR [--baseDir DIR [DIR]] [-o CHECK_DIR]\n"
        "bridgePRS-2 tools setup --config_files TARGET [BASE ...] [-o CHECK_DIR]\n"
        "Optional: --ld-path DIR --snp-file FILE --full-check --cores N --estimate-from RUN --phenotype NAME --stage base\n"
        "Use --tuneData auto|indiv|sumstats. For targets choose --estimator rr|cs, and --crossCorrs with bases.\n"
        "Use the same method flags as go. Only setup accepts population directories.\n";return n==1?1:0;
 }
 if(checking&&n==2&&string(v[1])=="--help"){cout<<"bridgePRS-2 tools "<<op<<" --config_files TARGET [BASE ...] [-o DIR] [--phenotype y] [--stage base]"<<endl;return 0;}
 string requested=op;
 if(checking&&n==1){check(op=="check-requirements","Supply --config_files");cout<<"BridgePRS " BRIDGE_VERSION " runtime loaded. Supply --config_files to check data."<<endl;root=".";cores="2";resources();return 0;}
 bool explicitBinary=false;
 if(checking)op="go";
 if(op=="evaluate"){assess(Args(n-1,v+1));return 0;}
 if(op=="full")op="go";
 if(op=="build-model")op="base";
 check(set<string>{"go","base","target","prior","port","single","summary"}.count(op),"Unknown pipeline "+op);
 string targetDir,ldPath,snpFile,previous;SS baseDirs;quick=setup;
 // The method may follow the sampler options. Identify it before parsing those options.
 const StatisticalOptions opts(n,v);
 check(opts.target.empty()||requested!="target","Use --tuneData on a separate target stage. --targetTuneData is a go/full override.");
 const bool jointFit=opts.cs();
 if(jointFit)check(op=="go"||op=="target",
   "CS requires a target. For pipeline base omit --estimator and --crossCorrs.");
 ChainOptions chain;
 chain.bounded=jointFit;
 set<string> supplied;
 bool directPort=false,preparePort=false;
 bool extraFolds=false,seedGiven=false,foldsGiven=false,splitGiven=false;
 SS files,models,bs,ts;
 BaseModels saved,created;
 cores="2";pheno="y";binary="0";fst="0.1";int nf=5;
 for(int i=1;i<n;i++){
  string k=v[i];
  if(opts.consumed.count(i))continue;
  if(k=="--base-ld"){
   check(i+1<n,"Use --base-ld POP=DIR to relocate a saved LD panel.");
   string spec=v[++i];auto eq=spec.find('=');
   check(eq!=string::npos&&eq&&eq+1<spec.size(),"Use --base-ld POP=DIR.");
   auto folder=fs::absolute(spec.substr(eq+1)).lexically_normal();
   check(fs::is_directory(folder)&&relocatedLD.emplace(spec.substr(0,eq),folder.string()).second,"Missing or repeated --base-ld "+spec);
   continue;
  }
  if(i==1&&!checking&&(op=="base"||op=="target")&&!k.empty()&&k[0]!='-'){
   files.push_back(fs::absolute(k).string());continue;
  }
  if(jointFit&&k=="--port")throw runtime_error("Direct port uses frozen weights. Omit --estimator and --crossCorrs.");
  if(jointFit&&!(setup&&(k=="--full-check"||k=="--ld-path"||k=="--snp-file"||k=="--estimate-from"||
       k=="--targetDir"||k=="--target-dir"||k=="--baseDir"||k=="--baseDirs"||k=="--base-dir"))){
   check(i+1<n&&string(v[i+1]).rfind("--",0)!=0,"Missing value for "+k);
   if(k=="--models")k="--model";
   if(k=="--config-files")k="--config_files";
   if(k=="--out")k="-o";
   check(supplied.insert(k).second,"Duplicate option "+k);
   if(k=="--scale-prior"||k=="--iterations"||k=="--burn-in"||k=="--thin"){
    string value=v[++i];
    if(k=="--scale-prior"){
     check(value=="capped"||value=="bounded","Use --scale-prior capped or bounded");
     chain.bounded=value=="bounded";
    }else{
     check(!value.empty() && value.find_first_not_of("0123456789")==string::npos,"Expected an integer for "+k);
     int count=stoi(value);
     check(count<numeric_limits<int>::max(),"Invalid iteration count");
     if(k=="--iterations")chain.sweeps=count;
     if(k=="--burn-in")chain.warmup=count;
     if(k=="--thin")chain.thin=count;
    }
    continue;
   }
   check(k=="--config_files"||k=="-o"||k=="--seed"||k=="--cores"||k=="--binary"||
         k=="--model"||k=="--phenotype"||(checking&&k=="--stage"),
         "Unsupported option "+k+" for CS. See pipeline go --estimator cs --help");
  }
  if(setup&&(k=="--targetDir"||k=="--target-dir"||k=="--baseDir"||k=="--base-dir"||k=="--baseDirs")){
   check(i+1<n&&v[i+1][0]!='-',"Supply a directory after "+k);
   if(k.find("target")!=string::npos){check(targetDir.empty(),"Only one target directory is allowed");targetDir=v[++i];}
   else while(i+1<n&&v[i+1][0]!='-')baseDirs.push_back(v[++i]);
   continue;
  }
  if(setup&&k=="--full-check"){quick=false;continue;}
  if(setup&&(k=="--ld-path"||k=="--snp-file"||k=="--estimate-from")){
   check(i+1<n,"Missing value for "+k);string path=fs::absolute(v[++i]).string();
   if(k=="--ld-path")ldPath=path;else if(k=="--snp-file")snpFile=path;else previous=path;continue;
  }
  if(k=="--config-files")k="--config_files";if(k=="--config_files"||k=="--model"||k=="--models"){
   auto&list=k=="--config_files"?files:models;size_t count=list.size();
   while(i+1<n&&v[i+1][0]!='-')list.push_back(fs::absolute(v[++i]).string());
   check(count<list.size(),"Missing arguments for "+k);continue;
  }
  if(k=="--port"){check(!directPort,"Specify --port once.");directPort=true;continue;}
  if(k=="--prepare-port"){preparePort=true;continue;}
  if(k=="--prepare-folds"){extraFolds=true;continue;}
  if(k=="--noplots")continue;
  check(i+1<n,"Missing value for "+k);string a=v[++i];
  if(k=="-o"||k=="--out")root=fs::absolute(a).string();
  else if(k=="--cores")cores=a;else if(k=="--phenotype")pheno=a;else if(k=="--binary"){binary=a;explicitBinary=true;}else if(k=="--stage"&&checking){check(a=="base"||a=="go"||a=="target","Invalid stage");op=a;}
  else if(k=="--allow-01-quantitative"){
   check(a=="1"||a=="0","Use 0 or 1 for --allow-01-quantitative");
   allowQuantitative01=a=="1";
  }
  else if(k=="--score-ld-kb"){
   check(!a.empty() && a.size()<=5 && a.find_first_not_of("0123456789")==string::npos && stoi(a)<=10000,"--score-ld-kb expects an integer from 0 to 10000");
   scoreWindow=to_string(stoi(a));
  }
  else if(k=="--split-root"){
   check(a=="legacy"||a=="symmetric","Invalid --split-root");
   splitRoot=a;splitGiven=true;
  }
  else if(k=="--ridge-search"){
   check(a=="legacy"||a=="refined","Invalid --ridge-search");
   ridgeSearch=a;
  }
  else if(k=="--empty-fold"){
   check(a=="skip"||a=="stop"||a=="positive"||a=="ridge"||a=="adaptive","Invalid --empty-fold policy");
   emptyFold=a;
  }else if(k=="--fst")fst=a;else if(k=="--folds"){nf=stoi(a);foldsGiven=true;}
  else if(k=="--seed"){seed=a;seedGiven=true;}
  else if(k=="--target-config")targetConfig=a;else if(k=="--step")step=a;
  else throw runtime_error("Unsupported option "+k+". For tuning use --tuneData, --baseTuneData or --targetTuneData. For effect correlations use --crossCorrs.");
 }
 if(setup)check(step=="all","Setup validates whole stages. Omit --step.");
 if(op=="target"&&(!setup||targetDir.empty()))check(files.size()==1,"Supply one target config with --config_files TARGET. For transfer add --model FILE from pipeline base. Use pipeline go for raw base configs.");
 if(op=="base")check(models.empty()&&files.size()<=3,"Supply one to three base population configs to pipeline base.");
 if(!checking&&(op=="base"||op=="go"||op=="target")){
  check(!files.empty(),op=="base"?"Supply base configs with --config_files BASE.":"Supply the target config first with --config_files TARGET.");
  check(files.size()<=4,"Supply a target and at most three bases.");
 }
 check(models.size()<=1,"Supply one --model FILE for all bases. Run pipeline base with all the base configs together.");
 if(!models.empty()){
  check(files.size()<=1,"Supply only the target config when using --model FILE.");
  saved=BaseModels::load(models.front());
  if(!jointFit)for(auto&entry:saved.bases){
   const auto&kinds=entry.configs;
   check(!kinds.count("joint"),"This index has CS inputs only. Use --estimator cs or supply a reusable RR model from pipeline base.");
   if(kinds.count("folds")){
    Pop meta(kinds.at("folds"));
    if(!seedGiven)seed=meta.get("MODEL_SEED");
    if(!foldsGiven)nf=stoi(meta.get("MODEL_FOLDS"));
    if(!splitGiven)splitRoot=meta.get("MODEL_SPLIT_ROOT","legacy");
   }
  }
 }
 for(auto&[name,dir]:relocatedLD)check(any_of(saved.bases.begin(),saved.bases.end(),[&](auto& b){return b.pop==name;}),
     "--base-ld requires a matching saved population: "+name);
 if((op=="target"||op=="go")&&files.size()==1&&models.empty())op="single";
 bool partial=step!="all";check(!partial||files.size()==1,"Use one population for partial steps");check(!partial||((op=="base"||op=="single")&&set<string>{"clump","beta","predict","quantify","prior"}.count(step)),"Unsupported --step");
 if(!root.empty()){
  auto path=fs::path(root).lexically_normal();
  root=(path.has_filename()?path:path.parent_path()).string();
 }
 if(root.empty()&&checking&&!reform)root=fs::absolute("bridgePRS-check-"+to_string(time(nullptr))+"-"+to_string(host::id())).string();
 if(!checking&&!partial&&op!="base"&&!files.empty()&&
    (root.empty()||fs::path(root)==fs::absolute(run_folder::parent()/"out"))){
  const auto folder=run_folder::allocate();
  root=fs::absolute(folder/"results").string();
  cout<<"Run folder: "<<folder.generic_string()<<endl;
 }
 check(!root.empty(),"Supply a new or empty output directory with -o DIR.");
 bool continuing=partial&&step!="clump";
 string marker;
 if(continuing){
  ifstream prev(root+"/logs/stage");getline(prev,marker);

  check(!fs::exists(root+"/model.config")&&!fs::exists(root+"/base-model.config"),"Model finalized, use a new folder");
 }else check(!fs::exists(root)||fs::is_empty(root),"Use a fresh output directory");
 fs::create_directories(root+"/logs");
 ui.begin(root+"/logs/run.log",executable,checking?"tools":"pipeline",n,v);
 report.open(root+"/logs/steps.log",ios::app);trace.open(root+"/timing.tsv",ios::app);
 check(report&&trace,"Cannot open logs");
 check(!extraFolds||op=="base","--prepare-folds requires pipeline base");
 if(!continuing)trace<<"step\tseconds\targuments\n";
 report<<"OUTPUT="<<root<<"\nWORKING_DIRECTORY="<<fs::current_path().string()<<"\n";
 if(setup)note("SETUP_OUTPUT="+root);
 if(setup&&(!targetDir.empty()||!baseDirs.empty())){
  check(files.empty(),"Use either directories or configs");
  check(baseDirs.size()<=3,"At most three bases are supported");
  if(op=="base")check(targetDir.empty()&&!baseDirs.empty(),"For --stage base supply one to three directories with --baseDir");
  else check(!targetDir.empty(),"Supply --targetDir or use --stage base");
  if(!targetDir.empty())files.push_back(discover(targetDir,"target",ldPath,snpFile,quick));
  for(size_t i=0;i<baseDirs.size();i++)files.push_back(discover(baseDirs[i],"base"+to_string(i+1),ldPath,snpFile,quick));
  if(files.size()==1&&models.empty()&&op!="base")op="single";
 }
 check(!files.empty(),"Supply one or more configurations.");
 const size_t baseCount=op=="base"?files.size():files.size()-1+saved.size();
 opts.resolve(op,!models.empty(),baseCount,bs,ts,directPort||op=="port");
 chain.independent=!opts.cross;
 rrCrossCorrs=opts.cross&&!jointFit;
 const bool prepareCS=jointFit&&models.empty()&&baseCount&&(!opts.base.empty()||bs==SS{"individual"});
 for(auto&file:files)report<<"CONFIG="<<file<<"\n";
 report<<"VERSION=" BRIDGE_VERSION "\nSTART_UNIX="<<time(nullptr)<<"\nCOMMAND=bridgePRS-2 "<<(checking?"tools":"pipeline");
 for(int i=0;i<n;i++)report<<" "<<quoted(i==0?requested:string(v[i]));
 report<<"\nSCORE_LD_KB="<<scoreWindow<<endl;
 report<<"RIDGE_SEARCH="<<ridgeSearch<<"\nSPLIT_ROOT="<<splitRoot<<"\nWORKFLOW="<<op<<"\nSTEP_REQUEST="<<step<<"\nPHENOTYPE="<<pheno<<"\nBINARY_REQUEST="<<(explicitBinary?binary:"auto")<<"\nFST="<<fst<<"\nSEED="<<seed<<"\nFOLDS="<<nf<<"\nCORES="<<cores<<endl;
 check(!files.empty()&&nf>0&&cores.find_first_not_of("0123456789")==string::npos&&seed.find_first_not_of("0123456789")==string::npos&&stoi(cores)>0&&num(fst)>=0&&num(fst)<1&&(binary=="0"||binary=="1"),"Check inputs and options");
 check(stoull(seed)<=numeric_limits<unsigned>::max(),"Seed exceeds unsigned 32-bit range");
 unsigned sd=stoul(seed);host::environment("BRIDGE_CPP_SEED",seed.c_str());

 bool base=op=="base",single=op=="single",reuse=!models.empty();
 check(targetConfig.empty()||base,"--target-config only applies to base");

 check(baseCount<=3&&(!reuse||files.size()==1)&&(base?!reuse:single?baseCount==0:baseCount>0),"Supply one target and up to three bases, or one to three configs for pipeline base.");
 check(!reform||!opts.cross,"--crossCorrs requires a target analysis.");
 if(reform){
  set<string> done;
  for(auto&file:files){
   Pop p(file,true);
   check(!p.ss.empty()&&done.insert(p.pop).second,"Missing GWAS or repeated population");
   readGWAS(p,p.pop,root+"/inputs/"+p.pop+"/chr");
  }
  note("NORMALIZED="+root+"/inputs");note("STATUS=SUCCESS");ui.done();return 0;
 }
 note("BASE_COUNT="+to_string(baseCount)+"  CHECK="+(quick?"sampled GWAS":"full GWAS"));
 resources();
 ui.title("Reading Population Data");
 if(jointFit){
  check(chain.thin>0 && chain.sweeps>chain.warmup && (chain.sweeps-chain.warmup)/chain.thin>=2,
        "Choose --iterations, --burn-in and --thin to retain at least two draws");
  chain.seed=sd;chain.workers=stoi(cores);
 }
 vector<Pop> savedJoint;
 vector<Choice> choices;
 if(jointFit){
  vector<Pop> raw;
  for(size_t j=1;j<files.size();++j)raw.emplace_back(files[j]);
  string prepared=prepareCS?(bs.front()=="auto"?inferBases(raw):bs.front()):"GWAS-only";
  if(reuse){
   const auto selected=saved.select(bs.front()=="individual"?"individual":"joint","none");
   savedJoint=jointInputs(files,selected);
   set<string> modes;
   for(auto&p:savedJoint){
    string mode=p.get("JOINT_INPUT_VERSION").empty()?availableBase(p):"GWAS-only";
    check(bs.front()=="auto"||bs.front()==mode||(bs.front()=="sumstats"&&mode=="GWAS-only"),
          "Requested base method does not match saved inputs for "+p.pop);
    modes.insert(mode);
   }
   prepared=modes.size()==1?*modes.begin():"mixed";
  }else jointInputs(files,{});
  choices.push_back({!baseCount?"none":prepared,"CS",{}});
 }else choices=plan(op,files,saved,bs,ts,nf,sd);
 const bool summaryBuild=!jointFit&&!reuse&&any_of(choices.begin(),choices.end(),[](const Choice&c){return c.base=="sumstats"||c.base=="mixed";});
 check(!preparePort||summaryBuild,"Use --prepare-port with raw base configs prepared with summary statistics.");
 check(!summaryBuild||targetConfig.empty(),"Summary bases are independent of the target. Omit --target-config.");
 check(!summaryBuild||!partial,"Summary base selection requires a complete pipeline base run. Omit --step.");
 if(summaryBuild&&extraFolds)note("Summary bases include fold priors by default.");
 const bool csAuto=jointFit&&(opts.target.empty()?opts.global!="sumstats":opts.target=="auto");
 report<<"BASE_SELECTION="<<(reuse?"saved":bs.front()=="auto"?"automatic":"explicit")<<"\nTARGET_SELECTION="<<(ts.front()=="auto"||csAuto?"automatic":"explicit")<<endl;
 for(const auto& c:choices)if(c.target=="port")
  check(!opts.cross&&opts.estimator.empty(),"Direct port applies frozen weights. Omit --estimator and --crossCorrs.");
 if(rrCrossCorrs)note("EFFECT_CORR=auto  Requires independent discovery studies and matched LD panels.");
 check(!allowQuantitative01||(explicitBinary&&binary=="0"),"--allow-01-quantitative 1 requires explicit --binary 0");
 preflight(choices,files,base,targetConfig,!checking&&choices.size()==1&&!continuing,explicitBinary,op=="summary",jointFit);
 recordProcedure(choices,files,savedJoint,base,reuse,jointFit,chain.independent,opts);
 if(setup&&!jointFit)estimate(choices,baseCount,nf,reuse,previous);
 if(continuing){
  check(files.size()==1&&marker==op+" "+files[0]+" "+targetConfig+" "+pheno+" "+binary+" "+bs[0]+" "+ts[0],"Use the same --config_files and output as the clump step");
  for(auto&file:files)normalized[file]=root+"/inputs/"+Pop(file,true).pop+"/chr";
  if(!targetConfig.empty())normalized[targetConfig]=root+"/inputs/"+Pop(targetConfig,true).pop+"/chr";
 }
 if(setup){
  const bool portOnly=all_of(choices.begin(),choices.end(),[](const Choice& c){return c.target=="port";});
  ostringstream cmd;
#ifdef _WIN32
  auto quote=[](string v){string s="'";for(char a:v){if(a==39)s+="'";s+=a;}return s+"'";};
  cmd<<"& ";
#else
  auto quote=[](string v){string s="'";for(char a:v)if(a==39)s+="'\\''";else s+=a;return s+"'";};
#endif
  cmd<<quote(executable.find_first_of("/\\")==string::npos?executable:fs::absolute(executable).lexically_normal().string())<<" pipeline "<<(base?"base":(single||reuse)?"target":"go")<<" --config_files";
  for(auto&f:files)cmd<<" "<<quote(f);
  if(reuse){cmd<<" --model";for(auto&m:models)cmd<<" "<<quote(m);}
  for(auto&[name,dir]:relocatedLD)cmd<<" --base-ld "<<quote(name+"="+dir);
  if(jointFit){
   cmd<<" --estimator cs --tuneData sumstats";
   if(!chain.independent)cmd<<" --crossCorrs";
   if(prepareCS)cmd<<" --baseTuneData "<<(bs.front()=="individual"?"indiv":bs.front());
   cmd
      <<" --seed "<<seed<<" --cores "<<cores<<" --binary "<<binary<<" --phenotype "<<quote(pheno)
      <<" --iterations "<<chain.sweeps<<" --burn-in "<<chain.warmup<<" --thin "<<chain.thin;

   if(!chain.bounded)cmd<<" --scale-prior capped";
  }else{
   cmd<<" --phenotype "<<quote(pheno)<<" --binary "<<binary<<" --cores "<<quote(cores)<<" --seed "<<quote(seed)<<" --folds "<<nf<<" --fst "<<quote(fst);
   if(allowQuantitative01)cmd<<" --allow-01-quantitative 1";
   cmd<<" --split-root "<<splitRoot<<" --score-ld-kb "<<scoreWindow;
   if(!base&&!portOnly&&!opts.estimator.empty())cmd<<" --estimator rr";
   if(opts.cross)cmd<<" --crossCorrs";
   cmd<<" --ridge-search "<<ridgeSearch;
   if(emptyFold!="skip")cmd<<" --empty-fold "<<emptyFold;
   if(!single&&!reuse&&!base&&!portOnly&&bs==ts){
    if(bs.front()!="auto")cmd<<" --tuneData "<<tuningList(bs);
   }else{
    if(!single&&!reuse&&bs.front()!="auto")cmd<<(base?" --tuneData ":" --baseTuneData ")<<tuningList(bs);
    if(portOnly)cmd<<" --port";
    else if(!base&&ts.front()!="auto")cmd<<(single||reuse?" --tuneData ":" --targetTuneData ")<<tuningList(ts);
   }
   if(!targetConfig.empty())cmd<<" --target-config "<<quote(targetConfig);
   if(preparePort)cmd<<" --prepare-port";
   if(extraFolds)cmd<<" --prepare-folds";
  }
  cmd<<" -o "<<quote(root+"/results");
  note("RUN_COMMAND="+cmd.str());
  ofstream next(root+"/run-command.txt");next<<cmd.str()<<endl;check(bool(next),"Cannot write command");
 }
 for(const auto& p:savedJoint)
  check(p.get("MODEL_EFFECT")==modelEffect,"GWAS scale mismatch with saved base "+p.pop);
 SS settings{"Chromosomes: "+(chromosomes().size()==22?string("1-22"):join([&]{SS c;for(int i:chromosomes())c.push_back(to_string(i));return c;}()))};
 if(!jointFit){
  bool usesTrait=any_of(choices.begin(),choices.end(),[](const Choice& c){return c.base=="individual"||c.target=="individual";});
  if(usesTrait||explicitBinary)settings.push_back("Phenotype: "+pheno+(binary=="1"?" (binary)":" (quantitative)"));
  if(any_of(choices.begin(),choices.end(),[](const Choice& c){return c.target=="sumstats";}))
    settings.push_back(to_string(nf)+" "+splitRoot+" splits");
 }
 ui.row("Input checks passed",settings);
 note("PREFLIGHT=PASS");
 if(checking){note("LOG="+root+"/logs/run.log");report<<"END_UNIX="<<time(nullptr)<<"\nSTATUS=SUCCESS"<<endl;ui.done();return 0;}
 if(jointFit){
  note(single?"METHOD=Single-population CS":"METHOD=BridgePRS-2 Joint");
  report<<"BASE_METHOD="<<choices.front().base<<"\nTARGET_METHOD="<<choices.front().target<<"\n";
  if(!reuse&&baseCount){
   if(prepareCS){
    // A separate process keeps base SNP eligibility independent of the joint intersection.
    const string dest=root+"/prepared";
    SS args{executable,"pipeline","base","--config_files"};
    args.insert(args.end(),files.begin()+1,files.end());
    args=args+SS{"--tuneData",bs.front()=="individual"?"indiv":bs.front(),"--seed",seed,
                 "--cores",cores,"--binary",binary,"--phenotype",pheno,"-o",dest};
    ui.task("Preparing reusable bases independently of CS");
    report<<"BASE_COMMAND="<<join(args,' ')<<endl;
    check(host::launch(args,root+"/logs/base-preparation.log"),"Independent base preparation failed. See "+dest+"/logs/run.log");
    created=BaseModels::load(dest+"/base-model.config");created.publish();ui.complete();
   }else{
    ui.stage("Prepare normalized discovery GWAS for CS");
    ui.task("Saving base inputs");
    for(size_t i=1;i<files.size();i++)saveJointBase(Pop(files[i]),created,baseCount>1);
    created.publish();ui.complete();
   }
  }
  if(baseCount)ui.field("CS inputs","Normalized discovery GWAS and LD.");
  vector<JointStudy> studies;
  auto add=[&](const Pop& p){
   studies.push_back({p.pop,p.ss,p.suffix,p.ld,p.ids,p.qc,num(p.N)});
  };
  const Pop target(files.front());
  add(target);
  if(!reuse&&baseCount){
   const auto published=BaseModels::load(root+"/base-model.config");
   for(auto&file:published.select("joint","none"))add(readJointBase(file));
  }
  for(const auto& p:savedJoint){ui.field("Saved base",p.pop+"    N = "+p.N);add(p);}
  sort(studies.begin()+1,studies.end(),[](const JointStudy& a,const JointStudy& b){return a.name<b.name;});
  note("METHOD=Joint  CORRELATION="+string(chain.independent?"zero":"estimate")+
       "  SCALE_PRIOR="+string(chain.bounded?"bounded":"capped")+
       "  ITERATIONS="+to_string(chain.sweeps)+"  BURN_IN="+to_string(chain.warmup)+
       "  THIN="+to_string(chain.thin)+"  SEED="+to_string(sd));
  if(single){
   ui.field("Input","Target GWAS and its LD reference only.");
   note("CS_SINGLE=Target GWAS and LD only");
  }else{
   ui.field("Input","Shared SNPs only. Use independent GWAS and matched LD panels.");
   note("Shared SNPs only. Use independent discovery samples and ancestry-matched LD panels.");
  }
  for(size_t i=0;i<studies.size();i++)note(string(i?"BASE=":"TARGET=")+studies[i].name+"  N="+fmt(studies[i].n));
  auto start=chrono::steady_clock::now();
  ui.stage(string(single?"Estimate single-population CS effects for ":"Estimate joint effects for ")+studies.front().name);
  ui.row("Sampler",{to_string(chain.sweeps)+" iterations",to_string(chain.warmup)+" burn-in","Thinning: "+to_string(chain.thin),string("Prior: ")+(chain.bounded?"bounded":"capped")});
  ui.task(single?"Fitting target effects":chain.independent?"Fitting with zero correlations":"Estimating effects and correlations per chromosome");
  fit_correlated(studies,chain,root);
  ui.complete();
  trace<<"CS\t"<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<"\tsee logs/run.log"<<endl;
  const string weights=root+"/"+target.pop+"/snp_weights_weighted_model.dat";
  note("WEIGHTS="+weights);
  note("DIAGNOSTICS="+root+"/chromosome_correlations.tsv");
  // As in sequential summary fits, evaluate the frozen weights only after fitting.
  if(!target.get("VALIDATION_FILE").empty()){
   report<<"VALIDATION_ROLE=EvaluationOnly"<<endl;
   validate(target,weights,"beta3",root+"/validation");
   const string scores=root+"/validation/scores.dat";
   if(repeat.empty())ui.field("Scores",scores);
   if(binary=="1")binaryReport(scores);
  }else report<<"VALIDATION_ROLE=Absent"<<endl;
  finishAnalysis(repeat,desktop,root+"/validation/scores.dat");
  return 0;
 }
 if(!base)report<<"TARGET="<<Pop(files.front(),true).pop<<endl;
 for(size_t j=base?0:1;j<files.size();j++)report<<"BASE="<<Pop(files[j],true).pop<<endl;
 set<string> logged;
 for(auto&c:choices)for(auto&d:c.models)if(logged.insert(d).second)report<<"BASE="<<Pop(d).pop<<endl;
 if(baseCount>1)note("MULTIPLE_BASE_POLICY=PerStudy");
 if(choices.size()>1){
  check(!partial,"Use one method per partial step");
  comparison(op,choices,n,v,files,saved);
  finishAnalysis(repeat,desktop,root+"/paired_scores.tsv",choices.size(),!base||desktop);
  return 0;
 }
 auto choice=choices.at(0);models=choice.models;
 bool port=choice.target=="port",summaryMode=choice.target=="sumstats";
 report<<"BASE_METHOD="<<choice.base<<"\nTARGET_METHOD="<<choice.target<<"\n";
 vector<Pop> ps;set<string> seen;
 for(auto&f:files){ps.emplace_back(f,port&&ps.empty());auto&p=ps.back();
  if(base||ps.size()>1){
   if(baseChoice(choice.base,p)=="individual")p.cfg["TUNING_MODE"]="individual";
   else if(p.get("TUNING_MODE","individual")=="individual")p.cfg["TUNING_MODE"]=p.get("TUNING_SUMSTATS_PREFIX").empty()?"pumas":"summary";
   check(set<string>{"individual","pumas","summary"}.count(p.get("TUNING_MODE")),
         "Invalid TUNING_MODE for "+p.pop+". Use individual, sumstats or summary with an independent tuning GWAS.");
   p.cfg["MODEL_SELECTION"]=bs[0]=="auto"?"automatic":"explicit";
   if(p.get("TUNING_MODE")=="pumas"&&!p.cfg.count("PUMAS_SEED"))p.cfg["PUMAS_SEED"]=seed;
  }
 }
 for(auto&file:models){ps.emplace_back(file);report<<"MODEL="<<file<<endl;file=modelDir(file);}
 for(auto&p:ps)check(seen.insert(p.pop).second,"Duplicate population "+p.pop);
 auto&t=ps[0];
 if(summaryMode)t.cfg.erase("PHENOTYPE_FILE");



 check(!(op=="prior"&&t.ss.empty()),"Prior requires target GWAS");
 check(port||!t.ss.empty(),"Missing SUMSTATS_PREFIX");
 report<<"VALIDATION_ROLE="<<(op=="summary"||base?"Unused":t.get("VALIDATION_FILE").empty()?"Absent":"EvaluationOnly")<<endl;
 if(!base){
  describe(t,"TARGET",port?"PortFrozen":(summaryMode?"SumstatsOnly":"Individual"));
  for(size_t j=1;j<ps.size();j++){
   auto&b=ps[j];
   const bool fixed=baseChoice(choice.base,b)=="individual"||(reuse?fixedSummary(b):method(b)=="IndependentSummary");
   b.cfg["MODEL_TARGET_PRIOR"]=fixed?"fixed":"paired";
   if(summaryMode){
    string route=!fixed?"FoldSpecific60Block":baseChoice(choice.base,b)=="individual"?"FixedIndividualAcrossTargetFolds":
      (reuse&&refitMode(b.get("MODEL_REFIT")))?"LegacyFixedU60":"FixedIndependentSummary";
    report<<"BASE_PRIOR="<<route<<" POP="<<b.pop<<endl;
    if(route=="LegacyFixedU60")note("Saved v2 base has only a full-data prior. Rebuild with pipeline base for paired summary tuning.");
   }
   if(reuse){
    b.ss=b.file("SOURCE");b.ld=b.get("MODEL_LD");b.ids=b.get("MODEL_IDS");b.qc=b.get("MODEL_QC");
    if(summaryMode&&!fixed)check(b.get("MODEL_SPLIT_ROOT","legacy")==splitRoot,"Saved model uses a different --split-root");
    if(summaryMode&&!fixed)check(b.get("MODEL_FOLDS")==to_string(nf)&&b.get("MODEL_SEED")==seed,"Use a summary base built with matching --folds and --seed");
   }else check(!b.ss.empty(),"Base GWAS missing");
   describe(b,"BASE",summaryMode&&!fixed?"SumstatsOnly":b.get("MODEL_METHOD",method(b)));
  }
 }
 if(!continuing){
  if(!port)for(size_t i=0;i<ps.size();i++){
   activatePopulation(ps[i]);
   plotData(ps[i],reuse&&i>0?models.at(i-1):"");
  }
 }
 if(base||!reuse)for(size_t j=base?0:1;j<ps.size();j++){
  Pop&src=ps[j];Pop b=src;
  activatePopulation(b);
  ui.stage("build-model / Fit base "+b.pop+" ("+(partial?step:baseChoice(choice.base,b)+" tuning")+")");
  if(base)describe(b,"BASE",method(b));
  if(method(b)=="SumstatsOnly"){
   note("BASE_FIT=Paired60AndFull  POP="+b.pop+"  FOLDS="+to_string(nf)+"  TRAIN=0.6  TUNE=0.4  TARGET_FILTER=No");
   ui.field("Summary target",b.pop+"  "+to_string(nf)+" paired 60/40 priors  Block variance");
   const int usable=buildFolds(src,nf,sd);
   src.cfg["MODEL_USABLE_FOLDS"]=to_string(usable);
   ui.field("Individual target",b.pop+"  5 x 60/40  Chromosome variance  Full GWAS refit");
   Fit full(b,true,root+"/build-model_"+b.pop,false);
   if(!refitStudy(full,sd,nf==5)){
    check(emptyFold=="skip"&&(!base||baseCount>1||usable),"No usable prior for "+b.pop+". No nonconstant base candidates across all five draws or no eligible full-data loci.");
    src.cfg["MODEL_NO_LOCI"]="1";
    src.cfg["MODEL_PORT"]="empty";
    ofstream marker(full.dir+"empty_prior.txt");marker<<"NO_LOCI\n";marker.close();
    check(bool(marker),"Cannot save empty base marker");
    note("WARNING No full refit for "+b.pop+". Retaining eligible fold priors and target support.");
   }else{
    src.cfg["MODEL_PORT"]=preparePort?buildPortable(full):(Table(full.dir+"weights.dat").rows.empty()?"empty":"prior");
   }
   saveModel(src,nf,sd,created,baseCount>1,false,false,"60chr");
   continue;
  }
  if(!targetConfig.empty())report<<"BASE_FILTER_TARGET="<<fs::absolute(targetConfig).string()<<endl;

  check(!preparePort||method(b)=="Individual","--prepare-port requires simulated summary tuning. Omit independent tuning summaries.");
  if(!targetConfig.empty()){Pop ref(targetConfig);check(!ref.ss.empty(),"Target filter needs a GWAS");if(binary=="0")restrictBase(b,ref);}
  Fit x(b,true,root+"/build-model_"+b.pop,false);
  check(step!="quantify","Use --step prior for a base");
  if(!partial||step=="clump"||step=="beta")x.train(step);
  const bool allowEmpty=!base&&!port&&!partial&&emptyFold=="skip";
  bool unavailable=allowEmpty&&!hasLoci(x.m1);
  if(!unavailable&&(!partial||step=="predict"))tuneBase(x,src,allowEmpty?&unavailable:nullptr);
  if(unavailable){
   src.cfg["MODEL_NO_LOCI"]="1";
   ofstream marker(x.dir+"empty_prior.txt");marker<<"NO_LOCI\n";marker.close();
   check(bool(marker),"Cannot save empty base marker");
   note("WARNING No eligible base model for "+b.pop+". Keeping target-only estimation.");
   saveModel(src,0,sd,created,baseCount>1);
   continue;
  }
  if(!partial||step=="prior"){
   x.precision();exportBase(x);
   int folds=0;
   if(base&&method(src)=="Individual"&&extraFolds){report<<"FOLD_BUILD_METHOD=SumstatsOnly"<<endl;buildFolds(src,nf,sd);folds=nf;}
   saveModel(src,folds,sd,created,baseCount>1,false,port&&method(src)=="Individual");
  }
 }
 if(summaryMode)check(!partial,"Summary single requires the complete fold workflow");
 if(base&&!partial){
  check(any_of(ps.begin(),ps.end(),[](const Pop&b){return b.get("MODEL_NO_LOCI")!="1"||b.get("MODEL_USABLE_FOLDS","0")!="0";}),
        "No usable prior in any base. Check GWAS effects, SNP eligibility and LD coverage.");
 }
 created.publish();
 if(!base&&!created.empty()){
  // Resolve the same output locations as a later pipeline target would.
  auto published=BaseModels::load(root+"/base-model.config");
  for(auto&file:published.select(choice.base,choice.target))models.push_back(modelDir(file));
 }
 if(!base){
  activatePopulation(t);
  if(summaryMode){
   finishSummary(ps,models,nf,sd);
   if(!optpath(t,"VALIDATION_FILE").empty()&&!optpath(t,"GENOTYPE_PREFIX").empty()&&op!="summary")
    validate(t,root+"/"+t.pop+"/snp_weights_weighted_model.dat",single?"beta1":"beta3",root+"/validation");
  }else if(single){
   check(step!="prior","Use --step quantify for single");
   ui.stage("prs-single / Fit target "+t.pop+(partial?" ("+step+")":""));
   Fit x(t,false,root+"/prs-single_"+t.pop,false);
   if(!partial||step=="clump"||step=="beta")x.train(step);
   if(!partial||step=="predict")x.predict();
   if(!partial||step=="quantify")x.quantify();
  }else{
   if(port){
    auto&b=ps[1];Fit x(b,true,models.at(0)+"/build-model_"+b.pop,false,false);
    ui.stage("Transfer "+b.pop+" weights to "+t.pop);
    portFrozen(t,x);
   }else standardTarget(ps,models);
  }
 }
 if(binary=="1"&&!base&&(!partial||step=="quantify")){
  string path;
  if(port)path=root+"/prs-port_"+t.pop+"-"+ps[1].pop+"/scores.dat";
  else if(summaryMode)path=root+"/validation/scores.dat";
  else if(single)path=root+"/prs-single_"+t.pop+"/quantify/"+t.pop+"_quantify_preds.dat";
  else{
   string tag=t.pop;for(size_t j=1;j<ps.size();j++)tag+="-"+ps[j].pop;
   path=root+"/prs-combined_"+tag+"/"+t.pop+"_weighted_combined_preds.dat";
  }
  if(fs::is_regular_file(path))binaryReport(path);
  else report<<"BINARY_EVALUATION=Unavailable"<<endl;
 }
 ui.complete();
 string scores;
 if(!base&&!partial){
  string tag=t.pop;for(size_t j=1;j<ps.size();j++)tag+="-"+ps[j].pop;
  const string combined=root+"/prs-combined_"+tag+"/"+t.pop+"_weighted_combined";
  const string quant=root+"/prs-single_"+t.pop+"/quantify/"+t.pop+"_quantify";
  scores=port?root+"/prs-port_"+tag+"/scores.dat":summaryMode?root+"/validation/scores.dat":(single?quant:combined)+"_preds.dat";
  string weights=summaryMode?root+"/"+t.pop+"/snp_weights_weighted_model.dat":(single?quant:combined)+"_snp_weights.dat";
  if(fs::is_regular_file(weights))ui.field("SNP weights",weights);
  if(fs::is_regular_file(scores)){
   if(repeat.empty())ui.field("Scores",scores);
   else if(!summaryMode)ui.field("Validation","N = "+to_string(Table(scores).rows.size()));
   if(binary=="0"&&!summaryMode&&!port){
    ifstream stats((single?quant:combined)+"_var_explained.txt");
    string result;
    while(getline(stats,result)){
     auto values=split(result,',');
     if(values.size()>=3&&values[0]=="Weighted"){
      char* end=nullptr;double v=strtod(values[2].c_str(),&end);
      ui.field("Adjusted R2",end!=values[2].c_str()?ui.number(v):values[2]);
     }
    }
   }
  }
  else ui.field("Results folder",root);
 }
 if(step=="clump")ofstream(root+"/logs/stage")<<op<<" "<<files[0]<<" "<<targetConfig<<" "<<pheno<<" "<<binary<<" "<<bs[0]<<" "<<ts[0]<<"\n";
 // A CLI base build only prepares inputs, including the tutorial's first stage.
 finishAnalysis(repeat,desktop,scores,1,!partial&&(!base||desktop));
 return 0;
}catch(exception&e){
 if(report.is_open())report<<"STATUS=FAILED\nERROR="<<e.what()<<endl;
 if(ui.file.is_open())ui.fail(e.what());else cerr<<"pipeline: "<<e.what()<<endl;
 if(n>0&&!report.is_open()){
  string usage=cli_help::stageUsage(v[0]);
  if(!usage.empty())cerr<<usage<<"\nFor examples, type "<<cli_help::prefix<<"pipeline "<<v[0]<<" --help\n";
 }
 return 1;
}

int pipeline_main(int n,char**v){
 return pipeline(n,v,{});
}

int guiPipeline(int n,char**v,gui::Result& result){
 return pipeline(n,v,{},&result);
}

int tutorialTarget(vector<string>& command,const string& repeat){
 // The tutorial has already displayed and confirmed the complete pipeline command.
 vector<char*> argv;
 for(size_t i=1;i<command.size();++i)argv.push_back(command[i].data());
 const int argc=static_cast<int>(argv.size());
 argv.push_back(nullptr);
 return pipeline(argc,argv.data(),repeat);
}
